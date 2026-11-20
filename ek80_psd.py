#!/usr/bin/env python3
"""
Compute and plot the Welch power spectral density (PSD) of the complex
samples in a Simrad EK80 .raw file, one plot per channel. The script is
intended for measuring self-noise and ambient noise, typically with the
echosounder in passive mode.

By default, the PSD is given in dB re 1 uPa/sqrt(Hz), converted with a
receive sensitivity derived from the transducer gain, and the script prints
the three noise summary values of the EK80 Noise page (Mean noise level,
Estimated noise floor and CW band noise). README.md describes the method
in full: the frequency axis, the exclusion of the transmit pulse, the
conversion to received power and to acoustic level, the summary values,
and the conventions applied by --ek80-display.

Requirements:
    pip install echopype scipy numpy matplotlib

Usage:
    ek80-psd file.raw
    ek80-psd file.raw --show-filter --out psd.png
    ek80-psd file.raw --keep-pulse
    ek80-psd file.raw --ek80-display
    ek80-psd file.raw --nperseg 512 --min-sample 500 --max-sample 20000
    ek80-psd file.raw --units watts

References (copies in docs/; equation numbers refer to the published
version of [A24]):
    [A24]  Andersen et al. (2024), Methods in Ecology and Evolution 15(2),
           317-328. doi:10.1111/2041-210X.14261
    [LK16] Lunde and Korneliussen (2016), J. Mar. Sci. Eng. 4(3), 43.
           doi:10.3390/jmse4030043
    [KM]   Kongsberg, Simrad EK80 Reference Manual, 395234/M.
    [KI]   Kongsberg, Simrad EK80 Interface Specifications, 463229/F.

Copyright (c) 2026, Val E. Schmidt and the University of New Hampshire.
BSD 3-Clause License; see LICENSE.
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
    """Yield each Sonar/Beam_groupN dataset in the file, in order.

    echopype can split an EK80 file into several beam groups, for example
    when channels differ in pulse type, so the function yields every group
    until the next one is missing.
    """
    n = 1
    while True:
        try:
            ds = echodata[f"Sonar/Beam_group{n}"]
        except (KeyError, ValueError):
            break
        # echopype 0.11 returns None for a missing group instead of raising
        # KeyError, so both cases end the loop.
        if ds is None:
            break
        yield ds
        n += 1


def get_complex(ds):
    """Return the complex samples of a beam group as one DataArray.

    Raises ValueError if the group has no imaginary part, which means the
    file holds power and angle samples rather than complex samples.
    """
    if "backscatter_i" not in ds:
        raise ValueError(
            "No imaginary part (backscatter_i) found - file does not contain "
            "complex samples (power/angle-only data?)."
        )
    return ds["backscatter_r"] + 1j * ds["backscatter_i"]


def retrieve_scalar_per_channel_by_name(ds, name, ch):
    """Return the first finite value of a variable for one channel.

    The variable may also have a ping dimension. Returns None if the
    variable is missing or has no finite values for the channel.
    """
    if name not in ds:
        return None
    vals = np.asarray(ds[name].sel(channel=ch).values, dtype=float).ravel()
    vals = vals[np.isfinite(vals)]
    return float(vals[0]) if vals.size else None


def channel_values(ds, name, ch):
    """Return all finite values of a variable for one channel as a 1-D array.

    The array is empty if the variable is missing.
    """
    if name not in ds:
        return np.array([])
    vals = np.asarray(ds[name].sel(channel=ch).values, dtype=float).ravel()
    return vals[np.isfinite(vals)]


def report_channel(ds, ch):
    """Print the frequency, sample-rate and transmit settings of a channel.

    Each value is printed as a single number if it is constant over the
    pings, or as a range if it varies.
    """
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


# Number of points in a noise spectrum of the EK80 Noise page, spread over
# one sample-rate width (see "Matching the EK80 Noise page" in README.md).
EK80_POINTS = 1000

# Meaning of the ChannelMode attribute, as defined on the Initial Parameter
# XML datagram page of the EK80 interface specification [KI].
CHANNEL_MODES = {0: "Active", 1: "Passive"}


def channel_strings(ds, name, ch):
    """Return the sorted unique non-empty string values of a channel variable."""
    if name not in ds:
        return []
    vals = np.asarray(ds[name].sel(channel=ch).values).astype(str).ravel()
    return sorted(set(v for v in vals if v not in ("", "nan")))


def settings_summary(ds, ch):
    """Return a one-line summary of a channel's transmit settings.

    The summary contains the channel mode, pulse type, transmit power, the
    pulse duration (for CW pulses only) and the transmit frequency band. It
    is used in the console report and in each plot title. In passive mode,
    the power is the configured value; nothing is transmitted.
    """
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
    """Return the nominal transducer gain in dB for a channel.

    The gain table comes from the Transducer configuration XML, which echopype
    stores as "gain_correction" with one entry per pulse duration. The entry
    whose pulse duration is nearest to the recorded pulse duration is used.
    Returns None if the file has no gain table.
    """
    if vend is None or "gain_correction" not in vend:
        return None
    gains = np.asarray(vend["gain_correction"].sel(channel=ch).values, float)
    if "pulse_length" in vend:
        lengths = np.asarray(vend["pulse_length"].sel(channel=ch).values, float)
        tau = retrieve_scalar_per_channel_by_name(
            ds, "transmit_duration_nominal", ch)
        ok = np.isfinite(gains) & np.isfinite(lengths)
        if tau is not None and ok.any():
            return float(gains[ok][np.argmin(np.abs(lengths[ok] - tau))])
    gains = gains[np.isfinite(gains)]
    return float(gains[0]) if gains.size else None


def sound_speed(ed):
    """Return the sound speed at the transducer in m/s.

    The value is read from the Environment group, preferring the transducer
    sound speed over the indicative sound speed. If neither is present, the
    function returns 1500 m/s.
    """
    env = ed["Environment"]
    for name in ("transducer_sound_speed", "sound_speed_indicative"):
        if env is not None and name in env:
            vals = np.asarray(env[name].values, float).ravel()
            vals = vals[np.isfinite(vals)]
            if vals.size:
                return float(vals[0])
    return 1500.0


def calibration_table(vend, ch):
    """Return the broadband calibration table of a channel, if the file has one.

    The table comes from the FrequencyPar elements of the Transducer
    configuration XML, which echopype stores as "gain" and
    "impedance_transducer" with dimensions (cal_channel_id, cal_frequency).
    Returns (frequency in Hz, gain in dB, transducer impedance in ohm),
    sorted by frequency, or None if the channel has no table.
    """
    if vend is None or "gain" not in vend or "cal_channel_id" not in vend.dims:
        return None
    ids = [str(i) for i in vend["cal_channel_id"].values]
    if str(ch) not in ids:
        return None
    sel = vend.isel(cal_channel_id=ids.index(str(ch)))
    f = np.asarray(sel["cal_frequency"].values, dtype=float)
    g = np.asarray(sel["gain"].values, dtype=float)
    z = (np.asarray(sel["impedance_transducer"].values, dtype=float)
         if "impedance_transducer" in sel else np.full_like(f, np.nan))
    ok = np.isfinite(f) & np.isfinite(g)
    if not ok.any():
        return None
    order = np.argsort(f[ok])
    return f[ok][order], g[ok][order], z[ok][order]


def upa_offset_db_calibrated(freq, cal, c, rho):
    """Return the offset in dB from dB re 1 W/Hz to dB re 1 uPa/sqrt(Hz) at freq.

    The conversion is p_a^2 = P * 4*pi*rho*c / (g(f) * lambda(f)^2), with
    the gain g(f) interpolated from the calibration table `cal` and
    lambda(f) = c/f. Outside the table, the gain at its nearest end is used.
    README.md explains the derivation.
    """
    f_cal, g_cal_db, _ = cal
    g = 10 ** (np.interp(freq, f_cal, g_cal_db) / 10)
    lam = c / freq
    # The final +120 dB converts Pa^2 to uPa^2.
    return 10 * np.log10(4 * np.pi * rho * c / (g * lam ** 2)) + 120


def upa_offset_db(gain_db, f_nominal, c, rho):
    """Return the offset in dB from dB re 1 W/Hz to dB re 1 uPa/sqrt(Hz).

    The conversion is p_a^2 = P * 4*pi*rho*c / (g * lambda^2), where
    g * lambda^2 = g0 * (c/f_n)^2 under the assumption g(f) = g0 * (f/f_n)^2.
    README.md explains the derivation and its limitations.
    """
    g_lambda2 = 10 ** (gain_db / 10) * (c / f_nominal) ** 2
    # The final +120 dB converts Pa^2 to uPa^2.
    return 10 * np.log10(4 * np.pi * rho * c / g_lambda2) + 120


def noise_summary(freq, psd, f_lo, f_hi, f_nominal, cw_bandwidth,
                  mean_over_all=False):
    """Return the three noise summary values as linear PSD values.

    "Mean noise level" and "Estimated noise floor" are computed over the
    frequency band [f_lo, f_hi]; with mean_over_all, "Mean noise level" is
    instead the mean over all frequencies, as on the EK80 Noise page. "CW band noise" is computed over a band of
    width cw_bandwidth centred on f_nominal. All means are linear. A value is
    NaN if its band contains no frequency bins. README.md explains
    how these values relate to those defined in [KM].
    """
    # Mean over the band, mean of its quietest 10% of bins, and mean over
    # the CW band around the nominal frequency.
    band = psd[(freq >= f_lo) & (freq <= f_hi)]
    out = {"Mean noise level": np.nan, "Estimated noise floor": np.nan,
           "CW band noise": np.nan}
    if band.size:
        out["Mean noise level"] = psd.mean() if mean_over_all else band.mean()
        quiet = np.sort(band)[:max(1, int(round(0.1 * band.size)))]
        out["Estimated noise floor"] = quiet.mean()
    if f_nominal:
        cw = psd[np.abs(freq - f_nominal) <= cw_bandwidth / 2]
        if cw.size:
            out["CW band noise"] = cw.mean()
    return out


def summary_band(ds, ch):
    """Return the band (f_lo, f_hi) in Hz for the noise summary values.

    For an LFM pulse, the band is the transmit band recorded in the file.
    If the band is narrower than 1/tau, as it is for a CW pulse, whose start
    and stop frequencies are equal, the band is the nominal bandwidth of the
    transmitted pulse, centred on the transmit frequency and extending
    1/(2*tau) on each side. Returns None if the file lacks the frequencies
    or the pulse duration needed.
    """
    f_lo = channel_values(ds, "transmit_frequency_start", ch)
    f_hi = channel_values(ds, "transmit_frequency_stop", ch)
    if not (f_lo.size and f_hi.size):
        return None
    f_lo, f_hi = f_lo.min(), f_hi.max()
    tau = retrieve_scalar_per_channel_by_name(
        ds, "transmit_duration_nominal", ch)
    if tau and f_hi - f_lo < 1.0 / tau:
        f_c = 0.5 * (f_lo + f_hi)
        return f_c - 0.5 / tau, f_c + 0.5 / tau
    return f_lo, f_hi


def centre_frequency(ds, ch):
    """Return the centre frequency of a channel's transmit band in Hz.

    The centre is the midpoint of the transmit start and stop frequencies.
    If those are missing, the nominal frequency is returned instead.
    """
    f0 = retrieve_scalar_per_channel_by_name(
        ds, "transmit_frequency_start", ch)
    f1 = retrieve_scalar_per_channel_by_name(ds, "transmit_frequency_stop", ch)
    if f0 is not None and f1 is not None:
        return 0.5 * (f0 + f1)
    return retrieve_scalar_per_channel_by_name(ds, "frequency_nominal", ch)


def absolute_frequency(f_bb, fc, fs):
    """Map frequencies of the decimated signal to absolute frequencies.

    Each frequency is replaced by its alias, f + k*fs for integer k, that
    lies in the window [fc - fs/2, fc + fs/2). This undoes the aliasing
    introduced by decimation, provided the receiver band lies within that
    window.
    """
    return fc - fs / 2 + np.mod(f_bb - fc + fs / 2, fs)


def pulse_end_sample(cplx, threshold_db=10.0, smooth=16):
    """Return the index of the first sample after the start-of-ping burst.

    The power is averaged over pings and sectors and smoothed with a moving
    average of `smooth` samples. The function finds the sample of peak power
    and then the first later sample at which the smoothed power is less than
    threshold_db above the median power, which is taken as the noise level.
    It returns that index plus `smooth` samples as a margin, or 0 if the
    power never falls below the threshold.
    """
    # Average the power over pings and sectors, giving one value per sample.
    p = np.abs(cplx) ** 2
    p = p.reshape(-1, p.shape[-1])
    # Drop the trailing samples that are NaN padding in every ping, so that
    # they do not pull the median towards zero.
    p = p[:, np.any(np.isfinite(p), axis=0)]
    p = np.nanmean(p, axis=0)
    # Smooth the power, take the median as the noise level, and find the
    # first sample after the peak that is within threshold_db of it.
    p = np.convolve(p, np.ones(smooth) / smooth, mode="same")
    floor = np.median(p)
    peak = int(np.argmax(p))
    below = np.where(p[peak:] < floor * 10 ** (threshold_db / 10))[0]
    return peak + int(below[0]) + smooth if below.size else 0


def filter_response(vend, ch, f_abs):
    """Return the combined power response |H|^2 of the two filter stages.

    The response is evaluated at the absolute frequencies f_abs. The first
    (WBT) filter operates at the receiver sample rate, and the second (PC)
    filter operates at that rate divided by the first decimation factor, as
    in Eq. 1 of [A24]. The frequency response of a discrete-time filter is
    periodic in its sample rate, so evaluating it at an absolute frequency
    gives the response that the aliased signal component experiences.
    Returns None if the file does not contain the coefficients.
    """
    needed = ["receiver_sampling_frequency", "WBT_decimation",
              "WBT_filter_r", "WBT_filter_i", "PC_filter_r", "PC_filter_i"]
    if vend is None or any(k not in vend for k in needed):
        return None
    fs_rx = retrieve_scalar_per_channel_by_name(
        vend, "receiver_sampling_frequency", ch)
    d1 = retrieve_scalar_per_channel_by_name(vend, "WBT_decimation", ch)
    if not fs_rx or not d1:
        return None

    # Multiply the power responses of the two stages, each evaluated at its
    # own sample rate.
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
    """Return the two-sided Welch PSD of a complex 1-D sequence.

    The frequencies and PSD are reordered so that frequency increases from
    -fs/2 to fs/2. The PSD is a density in units^2/Hz, so its integral over
    frequency equals the mean of |x|^2.
    """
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
    """Return the factor that converts the PSD to W/Hz into a matched load.

    For "mean", the factor is N_u * (1/(2*sqrt(2)))^2 *
    (|z_rx + z_td| / z_rx)^2 / z_td, from Eq. 13 of [A24]. For "sum", it is
    divided by N_u^2, because the sum of the sectors is N_u times their mean.
    For "each", every sector is treated as a separate receiver with N_u = 1.
    """
    k = (abs(z_rx + z_td) / z_rx) ** 2 / z_td / (2 * np.sqrt(2)) ** 2
    if beam_combine == "mean":
        return n_sectors * k
    if beam_combine == "sum":
        return k / n_sectors
    return k


def channel_psd(cplx, fs, nperseg, noverlap, window,
                min_sample, max_sample, beam_combine):
    """Return the Welch PSD of one channel, averaged over pings.

    cplx is a complex array of shape (ping, sample) or (ping, sector,
    sample). Only samples from min_sample to max_sample (exclusive) are
    used. The sectors are combined according to beam_combine; with "each",
    the per-sector PSDs are also averaged. Returns (freq, psd), or
    (None, None) if no ping has enough valid samples.
    """
    psds, freq = [], None
    for ping in cplx:
        # Give every ping the shape (sector, sample), with one row if the
        # data have no sector dimension.
        ping = np.atleast_2d(ping)
        ping = ping[:, min_sample:max_sample]

        # Drop NaN padding; pings can have different numbers of samples.
        valid = np.all(np.isfinite(ping), axis=0)
        ping = ping[:, valid]
        if ping.shape[1] < 8:
            continue

        # Combine the sectors as requested.
        if beam_combine == "mean":
            sigs = [ping.mean(axis=0)]
        elif beam_combine == "sum":
            sigs = [ping.sum(axis=0)]
        else:
            # beam_combine == "each": treat every sector as its own signal.
            sigs = list(ping)

        for s in sigs:
            freq, p = welch_complex(s, fs, nperseg, noverlap, window)
            if psds and p.shape != psds[0].shape:
                # Skip a ping whose segment length was shortened because
                # it had fewer than nperseg samples.
                continue
            psds.append(p)

    # Average the PSDs over pings (and sectors, for "each").
    if not psds:
        return None, None
    return freq, np.mean(psds, axis=0)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rawfile", help="The Simrad EK80 .raw file to read.")
    ap.add_argument("--nperseg", type=int, default=None,
                    help="The Welch segment length in samples (default 256, "
                         "or 1000 with --ek80-display).")
    ap.add_argument("--noverlap", type=int, default=None,
                    help="The Welch segment overlap in samples (default "
                         "nperseg/2).")
    ap.add_argument("--window", default="hann",
                    help="The Welch window, as named by scipy.signal "
                         "(default hann).")
    ap.add_argument("--min-sample", type=int, default=0,
                    help="The first range sample to include (default 0).")
    ap.add_argument("--max-sample", type=int, default=None,
                    help="The range sample after the last one to include "
                         "(default: all samples).")
    ap.add_argument("--beam-combine", choices=["mean", "sum", "each"],
                    default=None,
                    help="How the transducer sectors are combined: the "
                         "complex mean (default), the complex sum, or a "
                         "separate PSD for each sector, averaged (default "
                         "with --ek80-display).")
    ap.add_argument("--units", choices=["upa", "watts", "relative"],
                    default="upa",
                    help="The units of the PSD and the noise values: dB re "
                         "1 uPa/sqrt(Hz) with the receive sensitivity "
                         "derived from the transducer gain, as reported by "
                         "the EK80 software "
                         "(default); dB re 1 W/Hz into a matched load; or "
                         "dB re 1 sample unit^2/Hz.")
    ap.add_argument("--z-transducer", type=float, default=None,
                    help="A constant transducer impedance in ohm for W/Hz "
                         "(default: the impedance in the channel's "
                         "calibration table, or 75 ohm, the echopype "
                         "default, if there is no table).")
    ap.add_argument("--sound-speed", type=float, default=None,
                    help="The sound speed in m/s used for the uPa "
                         "conversion (default: the transducer sound speed "
                         "recorded in the file).")
    ap.add_argument("--rho", type=float, default=1026.0,
                    help="The water density in kg/m^3 used for the uPa "
                         "conversion (default 1026).")
    ap.add_argument("--cw-noise-bandwidth", type=float, default=1 / 512e-6,
                    help="The bandwidth in Hz used for 'CW band noise' "
                         "(default 1/(512 us) = 1953 Hz).")
    ap.add_argument("--ek80-display", action="store_true",
                    help="Report the PSD and the noise values with the "
                         "conventions of the EK80 Noise page: power per "
                         "spectral point (the per-hertz level plus "
                         "10*log10(fs/1000)), 1000-sample Welch segments, the "
                         "mean of the sector power spectra, the nominal gain, "
                         "and the Mean noise level over the whole spectrum.")
    ap.add_argument("--keep-pulse", action="store_true",
                    help="Include the burst at the start of each ping in the "
                         "PSD. By default it is detected and excluded.")
    # --skip-pulse was the option before burst exclusion became the default.
    # It is still accepted so that existing commands keep working, but it
    # has no effect and is hidden from the help text.
    ap.add_argument("--skip-pulse", action="store_true",
                    help=argparse.SUPPRESS)
    ap.add_argument("--show-filter", action="store_true",
                    help="Overlay the combined response of the two receiver "
                         "filter stages stored in the file.")
    ap.add_argument("--out", default=None,
                    help="Save the figure to this file.")
    ap.add_argument("--no-show", action="store_true",
                    help="Do not open a plot window.")
    args = ap.parse_args()
    if args.nperseg is None:
        args.nperseg = EK80_POINTS if args.ek80_display else 256
    if args.beam_combine is None:
        args.beam_combine = "each" if args.ek80_display else "mean"

    # Step 1: Read the .raw file with echopype. The Vendor_specific group
    # holds the filter coefficients, impedances and gains used below.
    print(f"Reading {args.rawfile} ...")
    ed = ep.open_raw(args.rawfile, sonar_model="EK80")

    vend = ed["Vendor_specific"]
    c = args.sound_speed or sound_speed(ed)
    # Maps each channel name to the values needed for its plot.
    results = {}

    # Step 2: Process each beam group and take its complex samples.
    for ds in iter_beam_groups(ed):
        try:
            cplx_da = get_complex(ds)
        except ValueError as e:
            print(f"  skipping group: {e}")
            continue

        for ch in ds["channel"].values:
            # Step 3: Print the channel's settings and select its samples.
            report_channel(ds, ch)
            da = cplx_da.sel(channel=ch)

            # Order the dimensions as (ping_time, beam, range_sample), or
            # (ping_time, range_sample) if there is no beam dimension.
            order = ["ping_time"]
            if "beam" in da.dims:
                order.append("beam")
            order.append("range_sample")
            da = da.transpose(*order)

            # Step 4: Find the sample rate of the decimated signal and the
            # centre of the window used to undo the decimation aliasing.
            dt = retrieve_scalar_per_channel_by_name(ds, "sample_interval", ch)
            if dt is None or dt <= 0:
                print(f"  {ch}: no sample_interval, skipping")
                continue
            fs = 1.0 / dt
            fc = centre_frequency(ds, ch) or 0.0

            print(f"    alias window fc (sweep midpoint) = {fc/1e3:.1f} kHz, "
                  f"data shape (ping, beam, sample) = {da.shape}")

            # Step 5: Exclude the start-of-ping burst, unless --keep-pulse
            # is given, so that the PSD contains only noise.
            cplx = da.values
            # echopype pads every channel to the largest number of sectors
            # in the file, so a 3-sector transducer recorded alongside a
            # 4-sector one has a sector that is NaN in every ping. Drop such
            # sectors, which would otherwise exclude every sample from the
            # PSD and be counted in the number of sectors.
            if cplx.ndim == 3:
                present = np.isfinite(cplx).any(axis=(0, 2))
                if not present.all():
                    print(f"    dropping {int((~present).sum())} sector(s) "
                          f"with no data (echopype padding)")
                    cplx = cplx[:, present, :]
            min_sample = args.min_sample
            if not args.keep_pulse:
                end = pulse_end_sample(cplx)
                print(f"    start-of-ping burst ends at sample {end} "
                      f"({end / fs * 1e3:.2f} ms); earlier samples excluded")
                min_sample = max(min_sample, end)

            # Step 6: Combine the sectors (Eq. 8 of [A24] by default) and
            # compute the Welch PSD of each ping, averaged over pings, in
            # sample units^2/Hz.
            freq, psd = channel_psd(
                cplx, fs, args.nperseg, args.noverlap, args.window,
                min_sample, args.max_sample, args.beam_combine,
            )
            if freq is None:
                print(f"  {ch}: not enough valid samples, skipping")
                continue

            # Step 7: Map the frequencies of the decimated signal to
            # absolute frequency (Eqs. 1-2 of [A24]) and sort them in
            # increasing order.
            freq = absolute_frequency(freq, fc, fs)
            order = np.argsort(freq)
            freq, psd = freq[order], psd[order]

            # Step 8: Optionally compute the response of the receiver's two
            # filter stages for the overlay.
            H = filter_response(vend, ch, freq) if args.show_filter else None
            if args.show_filter and H is None:
                print(f"    no filter coefficients for {ch}")

            # Step 9: Look up the nominal frequency and the channel's
            # broadband calibration table, if the file has one.
            unit = args.units
            f_nom = retrieve_scalar_per_channel_by_name(
                ds, "frequency_nominal", ch)
            cal = calibration_table(vend, ch)

            # Step 10: Scale the PSD to W/Hz into a matched load (Eq. 13 of
            # [A24]). The transducer impedance comes from --z-transducer,
            # the calibration table or the 75 ohm default, in that order.
            psd_w = None
            if unit in ("upa", "watts"):
                z_rx = retrieve_scalar_per_channel_by_name(
                    vend, "impedance_transceiver", ch)
                if not z_rx:
                    sys.exit(f"{ch}: no transceiver impedance in file; "
                             "use --units relative")
                if args.z_transducer is not None:
                    z_td, z_source = args.z_transducer, "--z-transducer"
                elif cal is not None and np.isfinite(cal[2]).all():
                    z_td = np.interp(freq, cal[0], cal[2])
                    z_source = "calibration table"
                else:
                    z_td, z_source = 75.0, "echopype default"
                n_sectors = cplx.shape[1] if cplx.ndim == 3 else 1
                psd_w = psd * watts_scale(z_rx, z_td, n_sectors,
                                          args.beam_combine)
                z_text = (f"{np.min(z_td):.0f}-{np.max(z_td):.0f}"
                          if np.ndim(z_td) and np.ptp(z_td) > 0
                          else f"{np.mean(z_td):.0f}")
                print(f"    z_rx = {z_rx:.0f} ohm, z_td = {z_text} ohm "
                      f"({z_source}), sectors = {n_sectors}")

            # Step 11: Compute the conversion from dB re 1 W/Hz to
            # dB re 1 uPa/sqrt(Hz) (see README.md), using the
            # calibrated gain g(f) if available and the nominal gain
            # otherwise. It is an array over frequency for a calibrated
            # gain, or a single value for the nominal gain.
            offset, gain_source = None, None
            # The EK80 Noise page uses the nominal gain even when a
            # calibration table is present (see "Matching the EK80 Noise
            # page" in README.md), so --ek80-display does the same.
            if psd_w is not None and cal is not None and not args.ek80_display:
                offset = upa_offset_db_calibrated(freq, cal, c, args.rho)
                gain_source = "calibrated gain"
                print(f"    calibrated gain: {cal[0].size} points, "
                      f"{cal[0][0]/1e3:g}-{cal[0][-1]/1e3:g} kHz, "
                      f"{cal[1].min():.2f}-{cal[1].max():.2f} dB; c = {c:.1f} "
                      f"m/s, rho = {args.rho:g} -> dB re 1 uPa/sqrt(Hz) = "
                      f"dB re 1 W/Hz + {offset.min():.1f} to "
                      f"{offset.max():.1f} dB")
            elif psd_w is not None:
                gain = nominal_gain_db(vend, ds, ch)
                if gain is not None and f_nom:
                    offset = upa_offset_db(gain, f_nom, c, args.rho)
                    gain_source = "nominal gain"
                    print(f"    nominal gain: {gain:.1f} dB at {f_nom/1e3:g} "
                          f"kHz; c = {c:.1f} m/s, rho = {args.rho:g} -> "
                          f"dB re 1 uPa/sqrt(Hz) = dB re 1 W/Hz "
                          f"+ {offset:.1f} dB")
            if unit == "upa" and offset is None:
                print("    no transducer gain in file; reporting dB re 1 W/Hz")
                unit = "watts"
            # Step 12: Convert the PSD to mean-square pressure per hertz,
            # whose level is in dB re 1 uPa/sqrt(Hz).
            psd_upa = None if offset is None else psd_w * 10 ** (offset / 10)

            # With --ek80-display, convert every PSD from power per hertz to
            # power per spectral point, by multiplying by the point spacing
            # Delta_f = fs/1000, as the EK80 Noise page reports it.
            if args.ek80_display:
                delta_f = fs / EK80_POINTS
                psd = psd * delta_f
                psd_w = None if psd_w is None else psd_w * delta_f
                psd_upa = None if psd_upa is None else psd_upa * delta_f
                print(f"    EK80 display: power per spectral point, "
                      f"+10*log10(fs/1000) = +{10*np.log10(delta_f):.2f} dB "
                      f"(point spacing {delta_f:.2f} Hz)")

            # Step 13: Compute the three noise summary values in each unit
            # and print them in the selected unit. For CW
            # pulses the band is the nominal bandwidth of the pulse (see
            # summary_band). The means are taken in linear power in each
            # unit, because a conversion that varies with frequency cannot
            # be applied to the means afterwards.
            band = summary_band(ds, ch)
            stats = {}
            if band is not None:
                print(f"    summary band         : {band[0]/1e3:.3f}-"
                      f"{band[1]/1e3:.3f} kHz")
                for key, spec in (("upa", psd_upa), ("watts", psd_w),
                                  ("relative", psd)):
                    if spec is not None:
                        stats[key] = noise_summary(
                            freq, spec, band[0], band[1], f_nom,
                            args.cw_noise_bandwidth,
                            mean_over_all=args.ek80_display)
            if args.ek80_display:
                names = {"upa": "dB re 1 uPa (per spectral point)",
                         "watts": "dB re 1 W (per spectral point)",
                         "relative": "dB re 1 unit (per spectral point)"}
            else:
                names = {"upa": "dB re 1 uPa/sqrt(Hz)", "watts": "dB re 1 W/Hz",
                         "relative": "dB re 1 unit^2/Hz"}
            other = {"upa": "watts", "watts": "upa"}.get(unit)
            for name in stats.get(unit, {}):
                v = 10 * np.log10(stats[unit][name])
                line = f"{v:7.1f} {names[unit]}"
                if other in stats:
                    v2 = 10 * np.log10(stats[other][name])
                    line += f"  ({v2:.1f} {names[other]})"
                print(f"    {name:22s}: {line}")

            # Step 14: Keep the PSD in the selected unit for plotting.
            shown = {"upa": psd_upa, "watts": psd_w, "relative": psd}[unit]
            results[str(ch)] = dict(freq=freq, psd=shown, fs=fs, H=H,
                                    settings=settings_summary(ds, ch),
                                    offset=offset, gain_source=gain_source,
                                    stats=stats.get(unit, {}), unit=unit,
                                    delta_f=(fs / EK80_POINTS
                                             if args.ek80_display else None))

    if not results:
        sys.exit("No complex data could be processed.")

    # ------------------------------------------------------------------ plot
    # Step 15: Plot one axis per channel, stacked vertically, with the
    # optional filter overlay, a second axis where the conversion is a
    # single offset, and the three noise values in a box.
    n = len(results)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.5 * n), squeeze=False)
    axes = axes[:, 0]
    for ax, (ch, r) in zip(axes, results.items()):
        freq, psd, H, offset = r["freq"], r["psd"], r["H"], r["offset"]
        psd_db = 10 * np.log10(psd + np.finfo(float).tiny)
        # A second y axis can only show the other unit when the conversion
        # is a single offset (nominal gain), not when it varies with
        # frequency (calibrated gain).
        constant = offset is not None and np.ndim(offset) == 0
        ax.plot(freq / 1e3, psd_db, lw=1, label="PSD")
        if H is not None:
            # Shift the filter response so that it equals the median PSD
            # level over the band where the response is within 3 dB of its
            # maximum.
            H_db = 10 * np.log10(H / H.max() + np.finfo(float).tiny)
            ref = np.median(psd_db[H_db > -3])
            ax.plot(freq / 1e3, H_db + ref, "k--", lw=1,
                    label="WBT x PC filter |H|$^2$ (scaled)")
            ax.set_ylim(psd_db.min() - 5, psd_db.max() + 5)
            ax.legend(fontsize=8)
        ax.set_title(f"{ch}  (fs = {r['fs']/1e3:.2f} kHz)\n{r['settings']}",
                     fontsize=10)
        upa_label = "dB re 1 $\\mu$Pa/$\\sqrt{\\mathrm{Hz}}$"
        w_label = "dB re 1 W/Hz"
        quantity = "PSD"
        if r["delta_f"]:
            # EK80 Noise page convention: power per spectral point, with the
            # points Delta_f = fs/1000 apart.
            quantity = f"Power per spectral point, $\\Delta f$ = {r['delta_f']:.4g} Hz"
            upa_label = "dB re 1 $\\mu$Pa"
            w_label = "dB re 1 W"
        if r["unit"] == "upa":
            ax.set_ylabel(f"{quantity}\n({upa_label}, {r['gain_source']})")
            if constant:
                # The right axis shows the same PSD in dB re 1 W/Hz.
                sec = ax.secondary_yaxis(
                    "right", functions=(lambda y, o=offset: y - o,
                                        lambda y, o=offset: y + o))
                sec.set_ylabel(w_label)
        elif r["unit"] == "watts":
            ax.set_ylabel(f"{quantity}\n({w_label})")
            if constant:
                # The right axis shows the same PSD in dB re 1 uPa/sqrt(Hz).
                sec = ax.secondary_yaxis(
                    "right", functions=(lambda y, o=offset: y + o,
                                        lambda y, o=offset: y - o))
                sec.set_ylabel(f"{upa_label}\n({r['gain_source']})")
        else:
            ax.set_ylabel("PSD (dB re 1 unit$^2$/Hz,\nuncalibrated)")
        if r["stats"]:
            lines = []
            for name, val in r["stats"].items():
                lines.append(f"{name}: {10 * np.log10(val):.1f}")
            ax.text(0.01, 0.03, "\n".join(lines), transform=ax.transAxes,
                    fontsize=7, va="bottom", ha="left",
                    bbox=dict(boxstyle="round", fc="white", alpha=0.8, lw=0.5))
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel("Frequency (kHz)")
    title = ("Power spectrum of EK80 complex samples, EK80 Noise page convention"
             if args.ek80_display else "Welch PSD of EK80 complex samples")
    fig.suptitle(f"{title}\n{args.rawfile}")
    fig.tight_layout()

    # Step 16: Save the figure and show it.
    if args.out:
        fig.savefig(args.out, dpi=150)
        print(f"Saved {args.out}")
    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
