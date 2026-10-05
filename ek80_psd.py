#!/usr/bin/env python3
"""
Compute and plot the Welch power spectral density (PSD) of the complex
samples in a Simrad EK80 .raw file, one plot per channel. The script is
intended for measuring self-noise and ambient noise, typically with the
echosounder in passive mode.

Requirements:
    pip install echopype scipy numpy matplotlib

Usage:
    ek80-psd file.raw
    ek80-psd file.raw --show-filter --out psd.png
    ek80-psd file.raw --ne-time 21:02:32
    ek80-psd file.raw --keep-pulse
    ek80-psd file.raw --nperseg 512 --min-sample 500 --max-sample 20000
    ek80-psd file.raw --units relative

References
----------
[A21] Andersen, L. N., Chu, D., Heimvoll, H., Korneliussen, R., Macaulay,
      G. J., and Ona, E. (2021). "Quantitative processing of broadband data
      as implemented in a scientific splitbeam echosounder."
      arXiv:2104.07248.
[KM]  Kongsberg. Simrad EK80 Reference Manual, 395234/M, Diagnostics dialog
      box, Noise page.
[KI]  Kongsberg. EK80 interface specification, raw file datagrams.
      https://www.kongsbergdiscovery.online/ek80/interface_en/default.html

Output
------
For each channel, the script prints the settings stored in the file
(channel mode, pulse type, transmit power, pulse duration for CW pulses,
frequency band and sample rate) followed by three noise summary values. It
then plots one axis per channel, stacked vertically. The left axis shows the
PSD in dB re 1 W/Hz. The right axis shows the same PSD in dB re 1 uPa^2/Hz,
converted with the nominal receive sensitivity described below.

Frequency axis
--------------
[A21] describes the receiver processing as a sequence of stages, each of
which applies a complex band-pass filter and then decimates (Eq. 1), giving
a final sample rate equal to the receiver sample rate divided by the
product of the decimation factors (Eq. 2). The chain contains no mixing
stage. The filter coefficients and decimation factors are recorded in the
FIL1 datagrams [KI]; echopype stores them as the WBT (first-stage) and PC
(second-stage) filters. Because each decimation aliases the band down by a
multiple of the output sample rate fs, the spectrum of the recorded
samples is generally not centred on the transmit centre frequency. This
script maps each Welch frequency bin back to absolute frequency by choosing
the alias that lies in the window [fc - fs/2, fc + fs/2), where fc is the
midpoint of the transmit band recorded in the file. The option
--show-filter overlays the combined response of the two filter stages,
computed from the stored coefficients; a PSD of noise should follow this
shape.

Transmit pulse
--------------
In active mode, each ping begins with the transmit pulse, which can be
roughly 100 dB above the noise. In the passive-mode example file examined
during development, a burst of similar duration was also present at the
start of every ping; its origin has not been established. Either burst
dominates a PSD of the whole record. By default, the script therefore finds
where the burst ends in each channel and excludes the earlier samples from
the PSD and the noise summary values. The option --keep-pulse includes them
instead. The option --min-sample sets a later first sample if needed; the
later of the two is used. The EK80 Noise Estimate always excludes the
burst.

Received electric power (dB re 1 W/Hz)
---------------------------------------
[A21] defines the received power into a matched receiver load, summed over
all N_u transducer sectors, as (Eq. 12)

    p = N_u * (|y| / (2*sqrt(2)))^2 * (|z_rx + z_td| / z_rx)^2 / z_td

where y is the complex sample averaged over the sectors (Eq. 6), z_rx is
the transceiver impedance and z_td is the transducer impedance. In [A21],
y is the pulse-compressed signal. This script does not pulse-compress;
it applies the same scale factor to the Welch PSD of the uncompressed
sector-mean samples. The result is the PSD, in W/Hz, of the electric power
delivered to a matched load within the receiver's filter bandwidth.
Integrating it over frequency recovers the time-domain mean of p computed
from the uncompressed samples. z_rx is read from the file. z_td is not
stored in the files examined, so it defaults to 75 ohm, the default used
by echopype; set it with --z-transducer. With --beam-combine sum, the
factor is divided by N_u^2 relative to "mean", because the sum is N_u times
the mean. With --beam-combine each, every sector is treated as a separate
receiver with N_u = 1. The option --units relative skips the scaling and
plots the PSD in sample units^2/Hz.

Acoustic level (dB re 1 uPa^2/Hz): nominal, not calibrated
-----------------------------------------------------------
The file does not contain a receive sensitivity, so this script derives a
nominal one from the transducer gain g0 at the nominal frequency f_n. The
gain is taken from the Transducer configuration XML (echopype variable
"gain_correction"), using the pulse-duration entry nearest to the
recorded pulse duration. The derivation is this script's own and is not
given in [A21]. The single-target power budget in [A21] (Eq. 18) contains
the product p_tx * lambda^2 * g^2 / (16*pi^2). That product equals the
intensity incident on the target, p_tx * g / (4*pi*r^2), multiplied by an
effective receiving area A = g * lambda^2 / (4*pi). A plane wave with
mean-square pressure p_a^2 therefore delivers a received power
P = A * p_a^2 / (rho * c), which gives

    p_a^2 [Pa^2/Hz] = P [W/Hz] * 4*pi*rho*c / (g * lambda^2)

The script further assumes that the gain scales as g(f) = g0 * (f/f_n)^2,
as it would for a transducer of fixed effective area. Under that
assumption, g * lambda^2 = g0 * (c/f_n)^2 is constant across the band, and
the conversion reduces to a single offset in dB for each channel; the
script prints this offset. The sound speed c is the transducer sound speed
recorded in the file (override with --sound-speed), and the water density
rho defaults to 1026 kg/m^3 (--rho). This conversion has three
limitations. First, g0 is a nominal or calibrated value at f_n only.
Second, the real sensitivity of a broadband transducer varies across its
band, typically by several dB, and need not follow the (f/f_n)^2 law.
Third, the result is the on-axis plane-wave pressure that would produce the
measured power; for a noise field arriving from many directions, the true
pressure level differs because the beam pattern weights each direction. A
measured receive sensitivity curve is required for absolute noise levels.

EK80 Noise Estimate (dB re 1 W)
-------------------------------
The script also computes a value intended to reproduce the single "Noise
Estimate" that the EK80 software displays, in dB rel 1 W. [KM] does not
give its formula; the method below was found by comparing candidate
calculations with values read from the EK80 software for several passive
files (see analysis/README.md). For each ping, the script:
  1. Averages the complex samples over the sectors (Eq. 6 of [A21]). For
     LFM pings, each sector is first pulse-compressed with the filtered
     transmit replica, normalised by the squared l2-norm of the replica
     (Eqs. 3-5); this uses echopype's implementation. CW pings are not
     pulse-compressed.
  2. Converts each sample to received power into a matched load with
     Eq. 12, using the same impedances as for the PSD.
  3. Averages the power linearly over all samples after the start-of-ping
     burst plus two replica lengths, so that the compression does not
     spread the burst into the samples used.
The displayed value is then the mean, in dB, of the per-ping values over
the most recent pings, up to 200, which is the default calculation
interval of the EK80 software. By default the pings up to the end of the
file are used; --ne-time selects the pings up to a given time, so that the
result can be compared with the value shown at that point in a playback.
For CW, this method reproduced the two EK80 values available to within
0.1 dB. For LFM, it agreed with six EK80 values to within 1.7 dB but not
exactly; the remaining difference is not explained. The data available
also cannot establish whether the EK80 averages the per-ping values in
watts or in dB.

Noise summary values
--------------------
The three values are modelled on the quantities that [KM] lists for LFM
pulses, but they are computed here from the Welch PSD:
  * Mean noise level is the mean of the PSD over the band.
  * Estimated noise floor is the mean of the quietest 10% of the PSD bins in
    the band.
For an LFM pulse, the band is the transmit band recorded in the file. For
a CW pulse, the recorded start and stop frequencies are equal, so the band
is instead the nominal bandwidth of the transmitted pulse, from
f - 1/(2*tau) to f + 1/(2*tau), where f is the transmit frequency and tau
is the pulse duration.
  * CW band noise is the mean of the PSD within a band centred on the
    nominal frequency. [KM] defines this band as the bandwidth of a 512 us
    pulse but does not give its width; this script uses 1/(512 us), or
    1953 Hz, which can be changed with --cw-noise-bandwidth.
All means are taken in linear power and then converted to dB. These values
are not the same quantities that the EK80 software displays. [KM] states
that the Noise page shows a Welch PSD in dB re 1 uPa/sqrt(Hz). However,
the EK80 software used to view the example file displayed a spectrum and a
single "Noise Estimate" in dB rel 1 W. The analysis in analysis/README.md
reproduces that spectrum from the pulse-compressed signal using Eqs. 20-23
of [A21].

Other notes
-----------
  * Split-beam transducers record one complex sample per sector, usually
    four. By default (--beam-combine mean), the complex samples are averaged
    over sectors before the PSD is computed, as in Eq. 6 of [A21]. With
    --beam-combine each, a PSD is computed for each sector and the PSDs are
    averaged.
  * The channel mode is read from the ChannelMode attribute in the
    Parameter XML datagram. [KI] defines it on the Initial Parameter XML
    datagram page: 0 indicates active mode and 1 indicates passive mode.
"""

import argparse
import sys

import numpy as np
import matplotlib.pyplot as plt
from scipy import signal
import echopype as ep
import echopype.calibrate.ek80_complex as ek80_complex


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


def scalar_per_channel(ds, name, ch):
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
        tau = scalar_per_channel(ds, "transmit_duration_nominal", ch)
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


def upa_offset_db(gain_db, f_nominal, c, rho):
    """Return the offset in dB from dB re 1 W/Hz to dB re 1 uPa^2/Hz.

    The conversion is p_a^2 = P * 4*pi*rho*c / (g * lambda^2), where
    g * lambda^2 = g0 * (c/f_n)^2 under the assumption g(f) = g0 * (f/f_n)^2.
    The module docstring explains the derivation and its limitations.
    """
    g_lambda2 = 10 ** (gain_db / 10) * (c / f_nominal) ** 2
    # The final +120 dB converts Pa^2 to uPa^2.
    return 10 * np.log10(4 * np.pi * rho * c / g_lambda2) + 120


def noise_summary(freq, psd, f_lo, f_hi, f_nominal, cw_bandwidth):
    """Return the three noise summary values as linear PSD values.

    "Mean noise level" and "Estimated noise floor" are computed over the
    frequency band [f_lo, f_hi]. "CW band noise" is computed over a band of
    width cw_bandwidth centred on f_nominal. All means are linear. A value is
    NaN if its band contains no frequency bins. The module docstring explains
    how these values relate to those defined in [KM].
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
    tau = scalar_per_channel(ds, "transmit_duration_nominal", ch)
    if tau and f_hi - f_lo < 1.0 / tau:
        f_c = 0.5 * (f_lo + f_hi)
        return f_c - 0.5 / tau, f_c + 0.5 / tau
    return f_lo, f_hi


def is_cw_group(ds):
    """Return True if every ping in a beam group is a CW ping."""
    types = channel_strings_all(ds, "transmit_type")
    return bool(types) and types <= {"CW"}


def channel_strings_all(ds, name):
    """Return the set of non-empty string values of a variable, all channels."""
    if name not in ds:
        return set()
    vals = np.asarray(ds[name].values).astype(str).ravel()
    return set(v for v in vals if v not in ("", "nan"))


def compress_group(ds, vend):
    """Return the pulse-compressed samples of a beam group and the replicas.

    Each sector is correlated with the filtered and decimated transmit
    replica and normalised by the squared l2-norm of the replica (Eqs. 3-5
    of [A21]), using echopype's implementation. Returns (pc, replicas),
    where pc has the same dimensions as the complex samples and replicas
    maps each channel to its replica. CW groups are not compressed, so pc is
    None for them, but their replicas are still returned.
    """
    coeff = ek80_complex.get_filter_coeff(vend)
    mode = "CW" if is_cw_group(ds) else "BB"
    replicas, _ = ek80_complex.get_transmit_signal(
        ds, coeff, mode, vend["receiver_sampling_frequency"])
    if mode == "CW":
        return None, replicas
    pc = (ek80_complex.compress_pulse(backscatter=get_complex(ds),
                                      chirp=replicas)
          / ek80_complex.get_norm_fac(chirp=replicas))
    return pc, replicas


def ek80_noise_estimate(ds, ch, samples, replica, z_rx, z_td,
                        until=None, max_pings=200):
    """Return the EK80-style Noise Estimate of one channel in dB re 1 W.

    samples is a DataArray with dimensions (ping_time, beam, range_sample)
    holding the pulse-compressed samples for LFM, or the recorded samples
    for CW. For each ping, the samples are averaged over the sectors
    (Eq. 6 of [A21]) and converted to received power into a matched load
    (Eq. 12), and the power is averaged linearly over all samples after the
    start-of-ping burst plus two replica lengths. The result is the mean, in
    dB, of the per-ping values of the last max_pings pings at or before
    `until` (a numpy datetime64, or None for the end of the file). Returns
    (value_db, n_pings), or (None, 0) if no ping has valid samples.
    """
    x = samples.sel(channel=ch).transpose("ping_time", "beam", "range_sample")
    n_u = x.sizes["beam"]
    k = n_u * (abs(z_rx + z_td) / z_rx) ** 2 / z_td / (2 * np.sqrt(2)) ** 2
    raw = get_complex(ds).sel(channel=ch).transpose(
        "ping_time", "beam", "range_sample").values
    first = pulse_end_sample(raw) + 2 * len(replica)
    y = x.mean(dim="beam").values[:, first:]

    per_ping = []
    for t, row in zip(x.ping_time.values, y):
        if until is not None and t > until:
            break
        p = k * np.abs(row) ** 2
        # Samples are NaN where a ping is shorter than the longest one, and
        # every sample is NaN at the ping times of other channels that share
        # this beam group; exact zeros also occur in padding.
        p = p[np.isfinite(p) & (p > 0)]
        if p.size:
            per_ping.append(10 * np.log10(p.mean()))
    if not per_ping:
        return None, 0
    recent = per_ping[-max_pings:]
    return float(np.mean(recent)), len(recent)


def parse_ne_time(text, first_ping):
    """Convert --ne-time to numpy datetime64.

    The text may be a full ISO 8601 date and time, or a time of day such as
    21:02:32, which is taken to be on the date of the first ping.
    """
    if text is None:
        return None
    if "T" in text or "-" in text:
        return np.datetime64(text)
    day = str(np.datetime64(first_ping, "D"))
    return np.datetime64(f"{day}T{text}")


def centre_frequency(ds, ch):
    """Return the centre frequency of a channel's transmit band in Hz.

    The centre is the midpoint of the transmit start and stop frequencies.
    If those are missing, the nominal frequency is returned instead.
    """
    f0 = scalar_per_channel(ds, "transmit_frequency_start", ch)
    f1 = scalar_per_channel(ds, "transmit_frequency_stop", ch)
    if f0 is not None and f1 is not None:
        return 0.5 * (f0 + f1)
    return scalar_per_channel(ds, "frequency_nominal", ch)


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
    p = np.abs(cplx) ** 2
    p = p.reshape(-1, p.shape[-1])
    # Drop the trailing samples that are NaN padding in every ping, so that
    # they do not pull the median towards zero.
    p = p[:, np.any(np.isfinite(p), axis=0)]
    p = np.nanmean(p, axis=0)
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
    in Eq. 1 of [A21]. The frequency response of a discrete-time filter is
    periodic in its sample rate, so evaluating it at an absolute frequency
    gives the response that the aliased signal component experiences.
    Returns None if the file does not contain the coefficients.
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
    (|z_rx + z_td| / z_rx)^2 / z_td, from Eq. 12 of [A21]. For "sum", it is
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
    ap.add_argument("--nperseg", type=int, default=256,
                    help="The Welch segment length in samples (default 256).")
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
                    default="mean",
                    help="How the transducer sectors are combined: the "
                         "complex mean (default), the complex sum, or a "
                         "separate PSD for each sector.")
    ap.add_argument("--units", choices=["watts", "relative"], default="watts",
                    help="The PSD units: dB re 1 W/Hz into a matched load "
                         "(default), or dB re 1 sample unit^2/Hz.")
    ap.add_argument("--z-transducer", type=float, default=75.0,
                    help="The transducer impedance in ohm used for W/Hz "
                         "(default 75, the echopype default).")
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
    ap.add_argument("--ne-time", default=None,
                    help="Compute the EK80 Noise Estimate from the pings up "
                         "to this time, given as HH:MM:SS on the date of the "
                         "file or as a full ISO 8601 time (default: the end "
                         "of the file).")
    ap.add_argument("--ne-pings", type=int, default=200,
                    help="The number of most recent pings averaged for the "
                         "EK80 Noise Estimate (default 200, the EK80 default "
                         "calculation interval).")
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

    print(f"Reading {args.rawfile} ...")
    ed = ep.open_raw(args.rawfile, sonar_model="EK80")

    vend = ed["Vendor_specific"]
    c = args.sound_speed or sound_speed(ed)
    # Maps each channel name to the values needed for its plot.
    results = {}

    for ds in iter_beam_groups(ed):
        try:
            cplx_da = get_complex(ds)
        except ValueError as e:
            print(f"  skipping group: {e}")
            continue
        # Pulse-compress LFM groups once, for the EK80 Noise Estimate.
        pc, replicas = compress_group(ds, vend)
        ne_samples = cplx_da if pc is None else pc
        until = parse_ne_time(args.ne_time, ds["ping_time"].values[0])

        for ch in ds["channel"].values:
            report_channel(ds, ch)
            da = cplx_da.sel(channel=ch)

            # Order the dimensions as (ping_time, beam, range_sample), or
            # (ping_time, range_sample) if there is no beam dimension.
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
            if not args.keep_pulse:
                end = pulse_end_sample(cplx)
                print(f"    start-of-ping burst ends at sample {end} "
                      f"({end / fs * 1e3:.2f} ms); earlier samples excluded")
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

            # Map the frequencies of the decimated signal to absolute
            # frequency and sort them in increasing order for plotting.
            freq = absolute_frequency(freq, fc, fs)
            order = np.argsort(freq)
            freq, psd = freq[order], psd[order]

            H = filter_response(vend, ch, freq) if args.show_filter else None
            if args.show_filter and H is None:
                print(f"    no filter coefficients for {ch}")

            # Compute the nominal offset from dB re 1 W/Hz to
            # dB re 1 uPa^2/Hz (see the module docstring).
            offset = None
            f_nom = scalar_per_channel(ds, "frequency_nominal", ch)
            gain = nominal_gain_db(vend, ds, ch)
            if args.units == "watts" and gain is not None and f_nom:
                offset = upa_offset_db(gain, f_nom, c, args.rho)
                print(f"    nominal sensitivity: gain {gain:.1f} dB at "
                      f"{f_nom/1e3:g} kHz, c = {c:.1f} m/s, rho = {args.rho:g}"
                      f" -> dB re 1 uPa^2/Hz = dB re 1 W/Hz + {offset:.1f} dB")

            # Compute the EK80 Noise Estimate (see the module docstring).
            ne = None
            z_rx = scalar_per_channel(vend, "impedance_transceiver", ch)
            if z_rx:
                ne, n_ne = ek80_noise_estimate(
                    ds, ch, ne_samples, replicas[ch], z_rx, args.z_transducer,
                    until=until, max_pings=args.ne_pings)
                if ne is not None:
                    method = ("uncompressed" if pc is None
                              else "pulse-compressed")
                    when = f" up to {args.ne_time}" if args.ne_time else ""
                    print(f"    EK80 Noise Estimate   : {ne:7.1f} dB re 1 W "
                          f"({method}, mean of {n_ne} pings{when})")

            # Compute the three noise summary values. For CW pulses the
            # band is the nominal bandwidth of the pulse (see summary_band).
            band = summary_band(ds, ch)
            stats = {}
            if band is not None:
                print(f"    summary band         : {band[0]/1e3:.3f}-"
                      f"{band[1]/1e3:.3f} kHz")
                stats = noise_summary(freq, psd, band[0], band[1], f_nom,
                                      args.cw_noise_bandwidth)
            unit = "dB re 1 W/Hz" if args.units == "watts" else "dB re 1 unit^2/Hz"
            for name, val in stats.items():
                line = f"    {name:22s}: {10*np.log10(val):7.1f} {unit}"
                if offset is not None:
                    line += f"  = {10*np.log10(val) + offset:6.1f} dB re 1 uPa^2/Hz"
                print(line)

            results[str(ch)] = dict(freq=freq, psd=psd, fs=fs, H=H,
                                    settings=settings_summary(ds, ch),
                                    offset=offset, stats=stats, ne=ne)

    if not results:
        sys.exit("No complex data could be processed.")

    # ------------------------------------------------------------------ plot
    # Plot one axis per channel, stacked vertically.
    n = len(results)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.5 * n), squeeze=False)
    axes = axes[:, 0]
    for ax, (ch, r) in zip(axes, results.items()):
        freq, psd, H, offset = r["freq"], r["psd"], r["H"], r["offset"]
        psd_db = 10 * np.log10(psd + np.finfo(float).tiny)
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
        if offset is not None:
            sec = ax.secondary_yaxis(
                "right", functions=(lambda y, o=offset: y + o,
                                    lambda y, o=offset: y - o))
            sec.set_ylabel("dB re 1 $\\mu$Pa$^2$/Hz\n(nominal sensitivity)")
        if r["stats"] or r["ne"] is not None:
            lines = []
            if r["ne"] is not None:
                lines.append(f"EK80 Noise Estimate: {r['ne']:.1f} dB re 1 W")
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
