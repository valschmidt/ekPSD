#!/usr/bin/env python3
"""
Extract complex (I/Q) samples from a Simrad EK80 .raw file for each channel
and compute / plot a Welch power spectral density (PSD), e.g. to measure
self-noise and ambient noise with the echosounder in passive mode.

Requirements:
    pip install echopype scipy numpy matplotlib

Usage:
    ek80-psd file.raw --skip-pulse
    ek80-psd file.raw --skip-pulse --show-filter --out psd.png
    ek80-psd file.raw --nperseg 512 --min-sample 500 --max-sample 20000
    ek80-psd file.raw --units relative

Output
------
For each channel the script prints the settings stored in the file (channel
mode, pulse type, power, pulse duration, frequency band, sample rate) and
three noise summary values, then plots one axis per channel, stacked
vertically. The left axis is dB re 1 W/Hz; the right axis is the same PSD in
dB re 1 uPa^2/Hz using the nominal receive sensitivity described below.

Frequency axis
--------------
The EK80 WBT does not mix the signal down by the centre frequency. It
band-pass filters the real 1.5 MHz ADC signal into a complex signal and then
decimates it (filter coefficients and decimation factors are stored in the
FIL1 datagrams). Decimation aliases the band down by a multiple of the
output sample rate fs, so the "baseband" spectrum is not centred on fc. Each
Welch bin is mapped back to absolute frequency by choosing its alias in the
window [fc - fs/2, fc + fs/2), where fc is the midpoint of the transmit
band. --show-filter overlays the combined WBT x PC filter response, which
should match the shape of a noise spectrum.

Transmit pulse
--------------
Each ping starts with a burst ~100 dB above the noise (the transmit pulse in
active mode; a start-of-ping transient is also present in passive mode). It
dominates a PSD of the whole record, so use --skip-pulse to detect where it
ends and exclude it, or set --min-sample yourself.

Received electric power (dB re 1 W/Hz)
---------------------------------------
Following Andersen et al. (2021), "Quantitative processing of broadband data
as implemented in a scientific splitbeam echosounder", arXiv:2104.07248,
Eq. 23, the total received power from all N_u sectors into a matched load is

    P = N_u * |y_mean|^2 / (2*sqrt(2))^2 * (|z_rx + z_td| / z_rx)^2 / z_td

where y_mean is the complex sample averaged over sectors. z_rx (transceiver
impedance) is read from the file; z_td (transducer impedance) is not stored
and defaults to 75 ohm (--z-transducer). The same factor is applied to the
Welch PSD of y_mean, giving W/Hz; integrating the PSD over frequency gives
the time-domain power. With --beam-combine each, every sector is treated as
its own receiver (N_u = 1); with "sum" the factor is adjusted accordingly.
--units relative skips all scaling and plots sample units^2/Hz.

Acoustic level (dB re 1 uPa^2/Hz) - nominal, not calibrated
-----------------------------------------------------------
The file holds no receive sensitivity. A nominal one is derived from the
transducer gain g0 at the nominal frequency f_n (Gain in the Transducer XML,
for the bin nearest the pulse duration), consistent with the power budget
used for TS (Andersen et al. Eq. 18): a matched-load receiver has an
effective area A = g * lambda^2 / (4*pi), so a plane wave of mean-square
pressure p^2 delivers P = p^2 / (rho*c) * A. Hence

    p^2 [Pa^2/Hz] = P [W/Hz] * 4*pi*rho*c / (g * lambda^2)

Assuming the gain scales as g(f) = g0 * (f/f_n)^2 (fixed aperture; the same
scaling echopype uses for beamwidth), g * lambda^2 = g0 * (c/f_n)^2 is
constant across the band, so the conversion is a single offset per channel,
printed for each channel. c is the sound speed at the transducer from the
file (--sound-speed overrides) and rho defaults to 1026 kg/m^3 (--rho).
Caveats: g0 is a nominal or calibrated value at f_n only; real sensitivity
varies across a broadband transducer's band by several dB; and the level is
the equivalent on-axis plane-wave pressure, the usual convention for
"equivalent ambient noise". Use a measured receive sensitivity curve for
absolute noise levels.

Noise summary values
--------------------
These follow the definitions on the EK80 Diagnostics > Noise page (EK80
Reference Manual 395234), computed here over the transmit band in the file:
  * Mean noise level: mean of the PSD over the band.
  * Estimated noise floor: mean of the quietest 10% of PSD bins in the band.
  * CW band noise: mean PSD within the bandwidth of a 512 us pulse around the
    nominal frequency. The manual does not give that bandwidth; this script
    uses 1/512 us = 1.95 kHz (--cw-noise-bandwidth).
Means are taken in linear power, then converted to dB. The EK80 computes its
PSD with a calibrated sensitivity and reports dB re 1 uPa/sqrt(Hz), which is
numerically the same as dB re 1 uPa^2/Hz, so expect these values to differ
from the EK80 display by the error in the nominal sensitivity.

Other notes
-----------
  * Split-beam transducers return one complex sample per sector (usually 4).
    By default the sectors are averaged coherently ("mean"); --beam-combine
    each computes the PSD per sector and averages the results.
  * Channel mode (Active/Passive) comes from ChannelMode in the Parameter XML
    datagram: 0 = active, 1 = passive (Kongsberg EK80 interface spec).
"""

import argparse
import sys

import numpy as np
import matplotlib.pyplot as plt
from scipy import signal
import echopype as ep


# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #
def iter_beam_groups(echodata):
    """Yield every Sonar/Beam_groupN dataset in the file.

    EK80 files that mix CW and FM channels (or different sample counts) are
    split by echopype into several beam groups, so loop over all of them.
    """
    n = 1
    while True:
        try:
            ds = echodata[f"Sonar/Beam_group{n}"]
        except (KeyError, ValueError):
            break
        # Newer echopype returns None for a missing group instead of raising
        if ds is None:
            break
        yield ds
        n += 1


def get_complex(ds):
    """Return complex samples DataArray from a beam-group dataset."""
    if "backscatter_i" not in ds:
        raise ValueError(
            "No imaginary part (backscatter_i) found - file does not contain "
            "complex samples (power/angle-only data?)."
        )
    return ds["backscatter_r"] + 1j * ds["backscatter_i"]


def scalar_per_channel(ds, name, ch):
    """First finite value of a per-channel (possibly per-ping) variable."""
    if name not in ds:
        return None
    vals = np.asarray(ds[name].sel(channel=ch).values, dtype=float).ravel()
    vals = vals[np.isfinite(vals)]
    return float(vals[0]) if vals.size else None


def channel_values(ds, name, ch):
    """All finite values of a per-channel (possibly per-ping) variable."""
    if name not in ds:
        return np.array([])
    vals = np.asarray(ds[name].sel(channel=ch).values, dtype=float).ravel()
    return vals[np.isfinite(vals)]


def report_channel(ds, ch):
    """Print the frequency settings recorded in the file for a channel."""
    def khz(v):
        return f"{v/1e3:.3f} kHz"

    def span(vals):
        if vals.size == 0:
            return "n/a"
        lo, hi = vals.min(), vals.max()
        return khz(lo) if lo == hi else f"{khz(lo)} .. {khz(hi)} (varies by ping)"

    f_start = channel_values(ds, "transmit_frequency_start", ch)
    f_stop = channel_values(ds, "transmit_frequency_stop", ch)
    f_nom = channel_values(ds, "frequency_nominal", ch)
    dt = channel_values(ds, "sample_interval", ch)
    dt = dt[dt > 0]

    print(f"  {ch}:")
    print(f"    min frequency    : {span(f_start)}")
    print(f"    max frequency    : {span(f_stop)}")
    print(f"    sample rate      : {span(1.0 / dt)}")
    print(f"    centre frequency : {span(f_nom)} (nominal)")
    print(f"    settings         : {settings_summary(ds, ch)}")


CHANNEL_MODES = {0: "Active", 1: "Passive"}  # EK80 ChannelMode (Kongsberg spec)


def channel_strings(ds, name, ch):
    """Unique non-empty string values of a per-channel variable."""
    if name not in ds:
        return []
    vals = np.asarray(ds[name].sel(channel=ch).values).astype(str).ravel()
    return sorted(set(v for v in vals if v not in ("", "nan")))


def settings_summary(ds, ch):
    """One-line summary of the transmit settings for a plot title."""
    def fmt(vals, unit, scale=1.0, digits=0):
        if vals.size == 0:
            return "n/a"
        lo, hi = vals.min() / scale, vals.max() / scale
        return (f"{lo:.{digits}f} {unit}" if lo == hi
                else f"{lo:.{digits}f}-{hi:.{digits}f} {unit}")

    modes = sorted(set(int(m) for m in channel_values(ds, "channel_mode", ch)))
    mode = "/".join(CHANNEL_MODES.get(m, f"mode {m}") for m in modes) or "n/a"
    tx = "/".join(channel_strings(ds, "transmit_type", ch)) or "n/a"

    parts = [mode, tx,
             f"power {fmt(channel_values(ds, 'transmit_power', ch), 'W')}"]
    if tx == "CW":
        dur = channel_values(ds, "transmit_duration_nominal", ch)
        parts.append(f"pulse {fmt(dur, 'ms', 1e-3, 3)}")
    f0 = channel_values(ds, "transmit_frequency_start", ch)
    f1 = channel_values(ds, "transmit_frequency_stop", ch)
    if f0.size and f1.size:
        parts.append(f"band {f0.min()/1e3:g}-{f1.max()/1e3:g} kHz")
    return ", ".join(parts)


def nominal_gain_db(vend, ds, ch):
    """Transducer gain (dB) for the pulse-duration bin nearest the pulse."""
    if vend is None or "gain_correction" not in vend:
        return None
    gains = np.asarray(vend["gain_correction"].sel(channel=ch).values, float)
    if "pulse_length" in vend:
        lengths = np.asarray(vend["pulse_length"].sel(channel=ch).values, float)
        tau = scalar_per_channel(ds, "transmit_duration_nominal", ch)
        ok = np.isfinite(gains) & np.isfinite(lengths)
        if tau is not None and ok.any():
            return float(gains[ok][np.argmin(np.abs(lengths[ok] - tau))])
    gains = gains[np.isfinite(gains)]
    return float(gains[0]) if gains.size else None


def sound_speed(ed):
    """Sound speed at the transducer (m/s) from the Environment group."""
    env = ed["Environment"]
    for name in ("transducer_sound_speed", "sound_speed_indicative"):
        if env is not None and name in env:
            vals = np.asarray(env[name].values, float).ravel()
            vals = vals[np.isfinite(vals)]
            if vals.size:
                return float(vals[0])
    return 1500.0


def upa_offset_db(gain_db, f_nominal, c, rho):
    """dB to add to dB re 1 W/Hz to get dB re 1 uPa^2/Hz (nominal).

    p^2 = P * 4 pi rho c / (g lambda^2), with g lambda^2 = g0 (c/f_n)^2.
    """
    g_lambda2 = 10 ** (gain_db / 10) * (c / f_nominal) ** 2
    return 10 * np.log10(4 * np.pi * rho * c / g_lambda2) + 120  # Pa^2->uPa^2


def noise_summary(freq, psd, f_lo, f_hi, f_nominal, cw_bandwidth):
    """EK80-style noise values (linear means) over [f_lo, f_hi].

    Returns dict of name -> linear PSD value (NaN if the band is empty).
    """
    band = psd[(freq >= f_lo) & (freq <= f_hi)]
    out = {"Mean noise level": np.nan, "Estimated noise floor": np.nan,
           "CW band noise": np.nan}
    if band.size:
        out["Mean noise level"] = band.mean()
        quiet = np.sort(band)[:max(1, int(round(0.1 * band.size)))]
        out["Estimated noise floor"] = quiet.mean()
    if f_nominal:
        cw = psd[np.abs(freq - f_nominal) <= cw_bandwidth / 2]
        if cw.size:
            out["CW band noise"] = cw.mean()
    return out


def centre_frequency(ds, ch):
    """Transmit centre frequency (Hz) for a channel."""
    f0 = scalar_per_channel(ds, "transmit_frequency_start", ch)
    f1 = scalar_per_channel(ds, "transmit_frequency_stop", ch)
    if f0 is not None and f1 is not None:
        return 0.5 * (f0 + f1)
    return scalar_per_channel(ds, "frequency_nominal", ch)


def absolute_frequency(f_bb, fc, fs):
    """Map baseband frequencies to the alias in [fc - fs/2, fc + fs/2)."""
    return fc - fs / 2 + np.mod(f_bb - fc + fs / 2, fs)


def pulse_end_sample(cplx, threshold_db=10.0, smooth=16):
    """Index of the first sample after the transmit pulse.

    Uses power averaged over pings (and sectors), smoothed, and returns the
    first sample after the peak where it falls within threshold_db of the
    median (noise) level.
    """
    p = np.abs(cplx) ** 2
    p = p.reshape(-1, p.shape[-1])
    # Drop trailing NaN padding (samples no ping has)
    p = p[:, np.any(np.isfinite(p), axis=0)]
    p = np.nanmean(p, axis=0)
    p = np.convolve(p, np.ones(smooth) / smooth, mode="same")
    floor = np.median(p)
    peak = int(np.argmax(p))
    below = np.where(p[peak:] < floor * 10 ** (threshold_db / 10))[0]
    return peak + int(below[0]) + smooth if below.size else 0


def filter_response(vend, ch, f_abs):
    """Combined |H|^2 of the WBT and PC filters at absolute frequencies.

    The WBT filter runs at the receiver rate and the PC filter at that rate
    divided by the WBT decimation. freqz is periodic in the sample rate, so
    evaluating at absolute frequency accounts for the decimation aliasing.
    Returns None if the file does not hold the coefficients.
    """
    needed = ["receiver_sampling_frequency", "WBT_decimation",
              "WBT_filter_r", "WBT_filter_i", "PC_filter_r", "PC_filter_i"]
    if vend is None or any(k not in vend for k in needed):
        return None
    fs_rx = scalar_per_channel(vend, "receiver_sampling_frequency", ch)
    d1 = scalar_per_channel(vend, "WBT_decimation", ch)
    if not fs_rx or not d1:
        return None

    H = np.ones_like(f_abs)
    for stage, fs_stage in (("WBT", fs_rx), ("PC", fs_rx / d1)):
        h = (vend[f"{stage}_filter_r"].sel(channel=ch).values
             + 1j * vend[f"{stage}_filter_i"].sel(channel=ch).values)
        h = h[np.isfinite(h)]
        _, resp = signal.freqz(h, worN=f_abs, fs=fs_stage)
        H = H * np.abs(resp) ** 2
    return H


# --------------------------------------------------------------------------- #
# PSD
# --------------------------------------------------------------------------- #
def welch_complex(x, fs, nperseg, noverlap, window):
    """Two-sided Welch PSD of a complex 1-D sequence, fft-shifted."""
    nps = min(nperseg, len(x))
    nov = min(noverlap, nps - 1) if noverlap is not None else nps // 2
    f, p = signal.welch(
        x,
        fs=fs,
        window=window,
        nperseg=nps,
        noverlap=nov,
        return_onesided=False,
        detrend="constant",
        scaling="density",
    )
    return np.fft.fftshift(f), np.fft.fftshift(p)


def watts_scale(z_rx, z_td, n_sectors, beam_combine):
    """Factor converting PSD of combined samples to W/Hz (matched load)."""
    k = (abs(z_rx + z_td) / z_rx) ** 2 / z_td / (2 * np.sqrt(2)) ** 2
    if beam_combine == "mean":
        return n_sectors * k
    if beam_combine == "sum":
        return k / n_sectors  # sum = n_sectors * mean
    return k  # each: one sector per receiver


def channel_psd(cplx, fs, nperseg, noverlap, window,
                min_sample, max_sample, beam_combine):
    """
    cplx: complex ndarray, shape (ping, sample) or (ping, beam, sample)
    Returns (freq, mean_psd) averaged over pings (and sectors if 'each').
    """
    psds, freq = [], None
    for ping in cplx:
        # Normalise to shape (n_signals, n_samples)
        ping = np.atleast_2d(ping)
        ping = ping[:, min_sample:max_sample]

        # Drop NaN padding (pings can have different lengths)
        valid = np.all(np.isfinite(ping), axis=0)
        ping = ping[:, valid]
        if ping.shape[1] < 8:
            continue

        if beam_combine == "mean":
            sigs = [ping.mean(axis=0)]
        elif beam_combine == "sum":
            sigs = [ping.sum(axis=0)]
        else:  # each
            sigs = list(ping)

        for s in sigs:
            freq, p = welch_complex(s, fs, nperseg, noverlap, window)
            if psds and p.shape != psds[0].shape:
                continue  # skip pings that ended up with a different nperseg
            psds.append(p)

    if not psds:
        return None, None
    return freq, np.mean(psds, axis=0)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rawfile", help="Simrad EK80 .raw file")
    ap.add_argument("--nperseg", type=int, default=256,
                    help="Welch segment length in samples (default 256)")
    ap.add_argument("--noverlap", type=int, default=None,
                    help="Welch overlap in samples (default nperseg/2)")
    ap.add_argument("--window", default="hann", help="Window (default hann)")
    ap.add_argument("--min-sample", type=int, default=0,
                    help="First range sample to include (default 0)")
    ap.add_argument("--max-sample", type=int, default=None,
                    help="Last range sample (exclusive) to include (default all)")
    ap.add_argument("--beam-combine", choices=["mean", "sum", "each"],
                    default="mean", help="How to combine transducer sectors")
    ap.add_argument("--units", choices=["watts", "relative"], default="watts",
                    help="PSD units: dB re 1 W/Hz (default) or relative "
                         "sample units^2/Hz")
    ap.add_argument("--z-transducer", type=float, default=75.0,
                    help="Transducer impedance in ohm for W/Hz (default 75)")
    ap.add_argument("--sound-speed", type=float, default=None,
                    help="Sound speed (m/s) for uPa conversion (default: "
                         "transducer sound speed in file)")
    ap.add_argument("--rho", type=float, default=1026.0,
                    help="Water density (kg/m^3) for uPa conversion "
                         "(default 1026)")
    ap.add_argument("--cw-noise-bandwidth", type=float, default=1 / 512e-6,
                    help="Bandwidth (Hz) for 'CW band noise' (default "
                         "1/512 us = 1953 Hz)")
    ap.add_argument("--skip-pulse", action="store_true",
                    help="Exclude the transmit pulse (auto-detected) from the PSD")
    ap.add_argument("--show-filter", action="store_true",
                    help="Overlay the WBT x PC filter response stored in the file")
    ap.add_argument("--out", default=None, help="Save figure to this file")
    ap.add_argument("--no-show", action="store_true", help="Do not open a window")
    args = ap.parse_args()

    print(f"Reading {args.rawfile} ...")
    ed = ep.open_raw(args.rawfile, sonar_model="EK80")

    vend = ed["Vendor_specific"]
    c = args.sound_speed or sound_speed(ed)
    results = {}  # channel name -> dict of plot inputs

    for ds in iter_beam_groups(ed):
        try:
            cplx_da = get_complex(ds)
        except ValueError as e:
            print(f"  skipping group: {e}")
            continue

        for ch in ds["channel"].values:
            report_channel(ds, ch)
            da = cplx_da.sel(channel=ch)

            # Force dims to (ping_time, [beam], range_sample)
            order = ["ping_time"]
            if "beam" in da.dims:
                order.append("beam")
            order.append("range_sample")
            da = da.transpose(*order)

            dt = scalar_per_channel(ds, "sample_interval", ch)
            if dt is None or dt <= 0:
                print(f"  {ch}: no sample_interval, skipping")
                continue
            fs = 1.0 / dt
            fc = centre_frequency(ds, ch) or 0.0

            print(f"    alias window fc (sweep midpoint) = {fc/1e3:.1f} kHz, "
                  f"data shape (ping, beam, sample) = {da.shape}")

            cplx = da.values
            min_sample = args.min_sample
            if args.skip_pulse:
                end = pulse_end_sample(cplx)
                print(f"    transmit pulse ends at sample {end} "
                      f"({end / fs * 1e3:.2f} ms); excluded")
                min_sample = max(min_sample, end)

            freq, psd = channel_psd(
                cplx, fs, args.nperseg, args.noverlap, args.window,
                min_sample, args.max_sample, args.beam_combine,
            )
            if freq is None:
                print(f"  {ch}: not enough valid samples, skipping")
                continue

            if args.units == "watts":
                z_rx = scalar_per_channel(vend, "impedance_transceiver", ch)
                if not z_rx:
                    sys.exit(f"{ch}: no transceiver impedance in file; "
                             "use --units relative")
                n_sectors = cplx.shape[1] if cplx.ndim == 3 else 1
                psd = psd * watts_scale(z_rx, args.z_transducer, n_sectors,
                                        args.beam_combine)
                print(f"    z_rx = {z_rx:.0f} ohm, z_td = {args.z_transducer:.0f} "
                      f"ohm, sectors = {n_sectors}")

            # Baseband -> absolute frequency, sorted for plotting
            freq = absolute_frequency(freq, fc, fs)
            order = np.argsort(freq)
            freq, psd = freq[order], psd[order]

            H = filter_response(vend, ch, freq) if args.show_filter else None
            if args.show_filter and H is None:
                print(f"    no filter coefficients for {ch}")

            # Nominal acoustic conversion (W/Hz -> uPa^2/Hz)
            offset = None
            f_nom = scalar_per_channel(ds, "frequency_nominal", ch)
            gain = nominal_gain_db(vend, ds, ch)
            if args.units == "watts" and gain is not None and f_nom:
                offset = upa_offset_db(gain, f_nom, c, args.rho)
                print(f"    nominal sensitivity: gain {gain:.1f} dB at "
                      f"{f_nom/1e3:g} kHz, c = {c:.1f} m/s, rho = {args.rho:g}"
                      f" -> dB re 1 uPa^2/Hz = dB re 1 W/Hz + {offset:.1f} dB")

            # EK80-style noise values over the transmit band
            f_lo = channel_values(ds, "transmit_frequency_start", ch)
            f_hi = channel_values(ds, "transmit_frequency_stop", ch)
            stats = {}
            if f_lo.size and f_hi.size:
                stats = noise_summary(freq, psd, f_lo.min(), f_hi.max(), f_nom,
                                      args.cw_noise_bandwidth)
            unit = "dB re 1 W/Hz" if args.units == "watts" else "dB re 1 unit^2/Hz"
            for name, val in stats.items():
                line = f"    {name:22s}: {10*np.log10(val):7.1f} {unit}"
                if offset is not None:
                    line += f"  = {10*np.log10(val) + offset:6.1f} dB re 1 uPa^2/Hz"
                print(line)

            results[str(ch)] = dict(freq=freq, psd=psd, fs=fs, H=H,
                                    settings=settings_summary(ds, ch),
                                    offset=offset, stats=stats)

    if not results:
        sys.exit("No complex data could be processed.")

    # ------------------------------------------------------------------ plot
    # One axis per channel, stacked vertically
    n = len(results)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.5 * n), squeeze=False)
    axes = axes[:, 0]
    for ax, (ch, r) in zip(axes, results.items()):
        freq, psd, H, offset = r["freq"], r["psd"], r["H"], r["offset"]
        psd_db = 10 * np.log10(psd + np.finfo(float).tiny)
        ax.plot(freq / 1e3, psd_db, lw=1, label="PSD")
        if H is not None:
            # Scale the filter to the PSD's median level within its -3 dB band
            H_db = 10 * np.log10(H / H.max() + np.finfo(float).tiny)
            ref = np.median(psd_db[H_db > -3])
            ax.plot(freq / 1e3, H_db + ref, "k--", lw=1,
                    label="WBT x PC filter |H|$^2$ (scaled)")
            ax.set_ylim(psd_db.min() - 5, psd_db.max() + 5)
            ax.legend(fontsize=8)
        ax.set_title(f"{ch}  (fs = {r['fs']/1e3:.2f} kHz)\n{r['settings']}",
                     fontsize=10)
        if offset is not None:
            sec = ax.secondary_yaxis(
                "right", functions=(lambda y, o=offset: y + o,
                                    lambda y, o=offset: y - o))
            sec.set_ylabel("dB re 1 $\\mu$Pa$^2$/Hz\n(nominal sensitivity)")
        if r["stats"]:
            lines = []
            for name, val in r["stats"].items():
                v = 10 * np.log10(val)
                txt = f"{name}: {v:.1f}"
                if offset is not None:
                    txt += f" ({v + offset:.1f} $\\mu$Pa$^2$/Hz)"
                lines.append(txt)
            ax.text(0.01, 0.03, "\n".join(lines), transform=ax.transAxes,
                    fontsize=7, va="bottom", ha="left",
                    bbox=dict(boxstyle="round", fc="white", alpha=0.8, lw=0.5))
        ax.set_ylabel("PSD (dB re 1 W/Hz)" if args.units == "watts"
                      else "PSD (dB re 1 unit$^2$/Hz,\nuncalibrated)")
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel("Frequency (kHz)")
    fig.suptitle(f"Welch PSD of EK80 complex samples\n{args.rawfile}")
    fig.tight_layout()

    if args.out:
        fig.savefig(args.out, dpi=150)
        print(f"Saved {args.out}")
    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
