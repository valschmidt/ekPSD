#!/usr/bin/env python3
"""
Compute and plot the Welch power spectral density (PSD) of the complex
samples in a Simrad EK80 .raw file, one plot per channel. The script is
intended for measuring self-noise and ambient noise, typically with the
echosounder in passive mode.

By default, the PSD is given in dB re 1 uPa/sqrt(Hz), converted with a
receive sensitivity derived from the transducer gain, and the script prints
the three noise summary values of the EK80 Diagnostics -> Noise tab (Mean
noise level, Estimated noise floor and CW band noise). README.md describes
the method in full: the frequency axis, the exclusion of the transmit pulse,
the conversion to received power and to acoustic level, the summary values,
and the conventions applied by --ek80-display.

Requirements:
    pip install echopype scipy numpy matplotlib

Usage:
    ekPSD file.raw
    ekPSD file.raw --show-filter --out psd.png
    ekPSD file.raw --keep-pulse
    ekPSD file.raw --ek80-display
    ekPSD file.raw --nperseg 512 --min-sample 500 --max-sample 20000
    ekPSD file.raw --units watts
    ekPSD file.raw --n-windows 500 --csv psd.csv

References (copies of [A24], [LK16], [KM] and [KI] are in docs/; equation
numbers refer to the published version of [A24]):
    [A24]  Andersen et al. (2024), Methods in Ecology and Evolution 15(2),
           317-328. doi:10.1111/2041-210X.14261
    [LK16] Lunde and Korneliussen (2016), J. Mar. Sci. Eng. 4(3), 43.
           doi:10.3390/jmse4030043
    [W67]  Welch (1967), IEEE Trans. Audio Electroacoust. 15(2), 70-73.
           doi:10.1109/TAU.1967.1161901
    [PW93] Percival and Walden (1993), Spectral Analysis for Physical
           Applications, Cambridge University Press.
    [KM]   Kongsberg, Simrad EK80 Reference Manual, 395234/M.
    [KI]   Kongsberg, Simrad EK80 Interface Specifications, 463229/F.

Copyright (c) 2026, Val E. Schmidt and the University of New Hampshire.
BSD 3-Clause License; see LICENSE.
"""

import argparse
import csv
import sys

import numpy as np
import matplotlib.pyplot as plt
from scipy import signal
from scipy.stats import chi2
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
    # Without an imaginary part the file holds power and angle samples, from
    # which no spectrum can be computed.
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
    # A variable that is not in the file gives None.
    if name not in ds:
        return None
    vals = np.asarray(ds[name].sel(channel=ch).values, dtype=float).ravel()
    vals = vals[np.isfinite(vals)]
    return float(vals[0]) if vals.size else None


def channel_values(ds, name, ch):
    """Return all finite values of a variable for one channel as a 1-D array.

    The array is empty if the variable is missing.
    """
    # A variable that is not in the file gives an empty array.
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
        # Nothing recorded: say so rather than fail.
        if vals.size == 0:
            return "n/a"
        lo, hi = vals.min(), vals.max()
        return khz(lo) if lo == hi else f"{khz(lo)} .. {khz(hi)} (varies by ping)"

    f_start = channel_values(ds, "transmit_frequency_start", ch)
    f_stop = channel_values(ds, "transmit_frequency_stop", ch)
    f_nom = channel_values(ds, "frequency_nominal", ch)
    dt = channel_values(ds, "sample_interval", ch)
    dt = dt[dt > 0]

    print()  # a blank line between the blocks of different channels
    print(f"  {ch}:")
    print(f"    min frequency    : {span(f_start)}")
    print(f"    max frequency    : {span(f_stop)}")
    print(f"    sample rate      : {span(1.0 / dt)}")
    print(f"    centre frequency : {span(f_nom)} (nominal)")
    print(f"    settings         : {settings_summary(ds, ch)}")


# Number of points in a noise spectrum of the EK80 Diagnostics -> Noise tab,
# spread over one sample-rate width (see "Matching the EK80 Diagnostics -> Noise
# tab" in README.md).
EK80_POINTS = 1000

# Meaning of the ChannelMode attribute, as defined on the Initial Parameter
# XML datagram page of the EK80 interface specification [KI].
CHANNEL_MODES = {0: "Active", 1: "Passive"}


def channel_strings(ds, name, ch):
    """Return the sorted unique non-empty string values of a channel variable."""
    # A variable that is not in the file gives an empty list.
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
        # Nothing recorded: say so rather than fail.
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
    # The pulse duration is shown for CW pulses, where it sets the bandwidth;
    # for LFM pulses the band below says more.
    if tx == "CW":
        dur = channel_values(ds, "transmit_duration_nominal", ch)
        parts.append(f"pulse {fmt(dur, 'ms', 1e-3, 3)}")
    f0 = channel_values(ds, "transmit_frequency_start", ch)
    f1 = channel_values(ds, "transmit_frequency_stop", ch)
    # Show the transmit band if the file records it.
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
    # No gain table in the file: no nominal gain.
    if vend is None or "gain_correction" not in vend:
        return None
    gains = np.asarray(vend["gain_correction"].sel(channel=ch).values, float)
    # The table has one gain per pulse duration. If the durations are recorded,
    # pick the gain for the one nearest the duration used.
    if "pulse_length" in vend:
        lengths = np.asarray(vend["pulse_length"].sel(channel=ch).values, float)
        tau = retrieve_scalar_per_channel_by_name(
            ds, "transmit_duration_nominal", ch)
        ok = np.isfinite(gains) & np.isfinite(lengths)
        # Only if the pulse duration used is known and the table has valid
        # entries; otherwise fall back to the first valid gain below.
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
        # Use this variable if the file has an Environment group containing it,
        if env is not None and name in env:
            vals = np.asarray(env[name].values, float).ravel()
            vals = vals[np.isfinite(vals)]
            # and if it has a finite value; otherwise try the next variable.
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
    # Without the broadband calibration variables, no channel has a table.
    if vend is None or "gain" not in vend or "cal_channel_id" not in vend.dims:
        return None
    ids = [str(i) for i in vend["cal_channel_id"].values]
    # The file has calibration tables, but not for this channel.
    if str(ch) not in ids:
        return None
    sel = vend.isel(cal_channel_id=ids.index(str(ch)))
    f = np.asarray(sel["cal_frequency"].values, dtype=float)
    g = np.asarray(sel["gain"].values, dtype=float)
    z = (np.asarray(sel["impedance_transducer"].values, dtype=float)
         if "impedance_transducer" in sel else np.full_like(f, np.nan))
    ok = np.isfinite(f) & np.isfinite(g)
    # The table holds no valid frequency-gain pairs.
    if not ok.any():
        return None
    order = np.argsort(f[ok])
    return f[ok][order], g[ok][order], z[ok][order]


def receive_sensitivity_calibrated(freq, cal, c, rho):
    """Return the receive sensitivity M(f) in W/uPa^2 at the frequencies freq.

    M is the electric power the transducer delivers into a matched load per
    unit mean-square pressure of an incident plane wave, so that
    P = M * p_a^2 and p_a^2 = P / M. It is derived from the gain as
    M(f) = g(f) * lambda(f)^2 / (4*pi*rho*c), with lambda(f) = c/f and the
    gain g(f) interpolated from the calibration table `cal`; outside the
    table, the gain at its nearest end is used. See "Acoustic level" in the
    walkthrough (docs/ekPSD_walkthrough.pdf) and in README.md.
    """
    f_cal, g_cal_db, _ = cal
    g = 10 ** (np.interp(freq, f_cal, g_cal_db) / 10)
    lam = c / freq
    # The factor 1e-12 converts W/Pa^2 to W/uPa^2 (1 Pa^2 = 1e12 uPa^2).
    return g * lam ** 2 / (4 * np.pi * rho * c) * 1e-12


def receive_sensitivity(gain_db, f_nominal, c, rho):
    """Return the receive sensitivity M in W/uPa^2 from the nominal gain.

    As receive_sensitivity_calibrated, with g(f) = g0 * (f/f_n)^2, the
    assumption of a transducer of fixed effective area. Then
    g * lambda^2 = g0 * (c/f_n)^2 at every frequency, so M is a single
    value. See "Acoustic level" in the walkthrough and in README.md, which
    also explains the limitations of this assumption.
    """
    g_lambda2 = 10 ** (gain_db / 10) * (c / f_nominal) ** 2
    # The factor 1e-12 converts W/Pa^2 to W/uPa^2 (1 Pa^2 = 1e12 uPa^2).
    return g_lambda2 / (4 * np.pi * rho * c) * 1e-12


def noise_summary(freq, psd, f_lo, f_hi, f_nominal, cw_bandwidth,
                  mean_over_all=False):
    """Return the three noise summary values as linear PSD values.

    "Mean noise level" and "Estimated noise floor" are computed over the
    frequency band [f_lo, f_hi]; with mean_over_all, "Mean noise level" is
    instead the mean over all frequencies, as on the EK80
    Diagnostics -> Noise tab. "CW band noise" is computed over a band of
    width cw_bandwidth centred on f_nominal. All means are linear. A value
    is NaN if its band contains no frequency bins. README.md explains how
    these values relate to those defined in [KM].
    """
    # Mean over the band, mean of its quietest 10% of bins, and mean over
    # the CW band around the nominal frequency.
    band = psd[(freq >= f_lo) & (freq <= f_hi)]
    out = {"Mean noise level": np.nan, "Estimated noise floor": np.nan,
           "CW band noise": np.nan}
    # Only if the summary band contains at least one frequency bin; otherwise
    # these two values stay NaN.
    if band.size:
        out["Mean noise level"] = psd.mean() if mean_over_all else band.mean()
        quiet = np.sort(band)[:max(1, int(round(0.1 * band.size)))]
        out["Estimated noise floor"] = quiet.mean()
    # CW band noise needs the nominal frequency, which some files lack,
    if f_nominal:
        cw = psd[np.abs(freq - f_nominal) <= cw_bandwidth / 2]
        # and at least one bin within the CW band around it.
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
    # Without the transmit band there is no summary band.
    if not (f_lo.size and f_hi.size):
        return None
    f_lo, f_hi = f_lo.min(), f_hi.max()
    tau = retrieve_scalar_per_channel_by_name(
        ds, "transmit_duration_nominal", ch)
    # A transmit band narrower than 1/tau (always so for CW, whose start and
    # stop frequencies are equal) is narrower than the pulse's own bandwidth:
    # use the nominal pulse bandwidth 1/tau, centred on the band, instead.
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
    # Use the midpoint of the transmit band if it is recorded; otherwise the
    # nominal frequency.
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
    # The file does not store the filter coefficients and rates: no response.
    if vend is None or any(name not in vend for name in needed):
        return None
    fs_rx = retrieve_scalar_per_channel_by_name(
        vend, "receiver_sampling_frequency", ch)
    d1 = retrieve_scalar_per_channel_by_name(vend, "WBT_decimation", ch)
    # The coefficients are there, but this channel's receiver sample rate or
    # decimation factor is missing or zero.
    if not fs_rx or not d1:
        return None

    # Multiply the power responses of the two stages, each evaluated at its
    # own sample rate.
    H_squared = np.ones_like(f_abs)
    for stage, fs_stage in (("WBT", fs_rx), ("PC", fs_rx / d1)):
        # The stage's complex FIR coefficients h, and its frequency
        # response at the absolute frequencies.
        h = (vend[f"{stage}_filter_r"].sel(channel=ch).values
             + 1j * vend[f"{stage}_filter_i"].sel(channel=ch).values)
        h = h[np.isfinite(h)]
        _, stage_response = signal.freqz(h, worN=f_abs, fs=fs_stage)
        H_squared = H_squared * np.abs(stage_response) ** 2
    return H_squared


# --------------------------------------------------------------------------- #
# PSD
# --------------------------------------------------------------------------- #
def segment_periodograms(x, fs, nperseg, noverlap, window):
    """Return the periodogram of each Welch segment of a complex 1-D sequence.

    Returns (freq, P), where P has one row per segment. The frequencies and
    periodograms are reordered so that frequency increases from -fs/2 to
    fs/2. Each row is a density in units^2/Hz, and the mean of the rows is
    the Welch PSD, whose integral over frequency equals the mean of |x|^2.
    """
    # The segment length: nperseg, or the whole signal if it is shorter.
    nps = min(nperseg, len(x))
    # The overlap: the requested one if given (at most one sample less than
    # the segment), otherwise half a segment.
    nov = min(noverlap, nps - 1) if noverlap is not None else nps // 2
    # scipy's spectrogram does the work of Welch's method without the final
    # mean: it cuts x into segments of nps samples that overlap by nov,
    # removes each segment's mean (detrend="constant"), multiplies it by the
    # window, and returns |FFT|^2 / (fs * sum(w^2)) for every segment: the
    # periodogram, a density in units^2/Hz. return_onesided=False keeps
    # both positive and negative frequencies, because x is complex.
    f, _, p = signal.spectrogram(
        x,
        fs=fs,
        window=window,
        nperseg=nps,
        noverlap=nov,
        return_onesided=False,
        detrend="constant",
        scaling="density",
        mode="psd",
    )
    # spectrogram returns the frequencies in FFT order (0 .. fs/2, then
    # -fs/2 .. 0) and an array of shape (frequency, segment). fftshift puts
    # the frequencies in increasing order, and .T gives one row per segment.
    return np.fft.fftshift(f), np.fft.fftshift(p, axes=0).T


def overlap_correlation(window, nperseg, noverlap, n_lags):
    """Return the correlation of the periodograms of overlapping segments.

    Element m - 1 is rho(m)^2, where rho(m) = sum(w[n] w[n + m*step]) /
    sum(w[n]^2) and step = nperseg - noverlap, for m = 1 .. n_lags. For
    Gaussian noise whose spectrum is smooth over the window's bandwidth,
    rho(m)^2 is the correlation between the periodograms of segments m
    steps apart ([W67]; [PW93], section 6.17).
    """
    w = signal.get_window(window, nperseg)
    step = nperseg - noverlap
    rho2 = []
    for m in range(1, n_lags + 1):
        shift = m * step
        # Segments m steps apart no longer overlap once the shift reaches
        # the segment length; their correlation is zero from there on.
        if shift >= nperseg:
            break
        rho2.append((np.sum(w[:nperseg - shift] * w[shift:]) / np.sum(w ** 2)) ** 2)
    return np.array(rho2)


def equivalent_dof(segments_per_signal, rho2):
    """Return the equivalent degrees of freedom of a mean of periodograms.

    segments_per_signal gives the number of segments taken from each
    independent signal (one per ping, or one per ping and sector with
    "each"); segments of different signals are assumed independent, and
    those of the same signal are correlated by their overlap as given by
    rho2 (see overlap_correlation). For complex circular Gaussian noise every
    periodogram bin has 2 degrees of freedom, so K independent segments give
    2K. With overlap, the variance of the mean grows by the factor
    sum_g [K_g + 2 sum_m (K_g - m) rho(m)^2] / K, and the degrees of freedom
    shrink accordingly.
    """
    # nu = 2 K^2 / sum_g [K_g + 2 sum_m (K_g - m) rho(m)^2], with K_g the
    # segments of signal g and K their total (README.md, "Averaging and
    # confidence interval"; Section 10 of the walkthrough).
    K = sum(segments_per_signal)
    denominator = 0.0
    for K_g in segments_per_signal:
        # The lags m = 1 .. K_g - 1, as far as rho2 is known (it is zero
        # beyond the lags at which segments overlap).
        m = np.arange(1, min(K_g, rho2.size + 1))
        denominator += K_g + 2 * np.sum((K_g - m) * rho2[:m.size])
    return 2 * K ** 2 / denominator


def confidence_factors(dof, confidence):
    """Return the factors that give the confidence interval of a mean PSD.

    The estimate S of a PSD with dof equivalent degrees of freedom is
    distributed as S_true * chi2(dof) / dof, so the interval
    [dof*S / chi2_{dof}(1 - a/2), dof*S / chi2_{dof}(a/2)], with
    a = 1 - confidence, contains S_true with the given probability. Returns
    the (lower, upper) factors that multiply S. They do not depend on
    frequency or on any scaling of S, so in dB the interval is a constant
    offset from the PSD.
    """
    a = 1.0 - confidence
    return (dof / chi2.ppf(1 - a / 2, dof),
            dof / chi2.ppf(a / 2, dof))


def watts_scale(z_rx, z_td, n_sectors, beam_combine):
    """Return the factor that converts the PSD to W/Hz into a matched load.

    For "mean", the factor is N_u * (1/(2*sqrt(2)))^2 *
    (|z_rx + z_td| / z_rx)^2 / z_td, from Eq. 13 of [A24]. For "sum", it is
    divided by N_u^2, because the sum of the sectors is N_u times their mean.
    For "each", every sector is treated as a separate receiver with N_u = 1.
    """
    # The factor for a single receiver (N_u = 1) in Eq. 13 of [A24].
    matched_load_factor = ((abs(z_rx + z_td) / z_rx) ** 2 / z_td
                           / (2 * np.sqrt(2)) ** 2)
    # The complex mean of N_u sectors: Eq. 13 of [A24] as it stands.
    if beam_combine == "mean":
        return n_sectors * matched_load_factor
    # The complex sum is N_u times the mean, so its power is N_u^2 times.
    if beam_combine == "sum":
        return matched_load_factor / n_sectors
    # "each": the PSD is the mean of the sectors' PSDs, each a receiver.
    return matched_load_factor


def channel_psd(cplx, fs, nperseg, noverlap, window,
                min_sample, max_sample, beam_combine, n_windows=None):
    """Return the Welch PSD of one channel, averaged over pings.

    cplx is a complex array of shape (ping, sample) or (ping, sector,
    sample). Only samples from min_sample to max_sample (exclusive) are
    used. The sectors are combined according to beam_combine; with "each",
    every sector is a separate signal. The PSD is the mean of the
    periodograms of all Welch segments of all signals, taken in ping order;
    if n_windows is given, only the first n_windows segments are used.

    In outline: each ping's time series (a "signal") is cut into
    overlapping segments, and segment_periodograms returns one periodogram
    per segment, like the columns of a spectrogram. The periodograms of all
    signals are summed bin by bin into psd_sum, and at the end the sum is
    divided by the total number of segments, n. That is, every segment has
    the same weight, whichever ping it came from.

    Pings with fewer than nperseg valid samples are skipped, so every
    spectrum has the same nperseg frequency bins.

    Returns (freq, psd, n, dof): the number of segments averaged and the
    equivalent degrees of freedom of the mean (see equivalent_dof). Returns
    (None, None, 0, 0) if no ping has at least nperseg valid samples.
    """
    psd_sum = None           # sum of all periodograms, bin by bin
    freq = None              # their frequencies, from -fs/2 to fs/2
    # The number of segments taken from each signal (each ping, or each
    # ping and sector with "each"), in order. Their sum is the number of
    # segments averaged; the individual counts are needed only for the
    # degrees of freedom, because overlapping segments of the same signal
    # are correlated while those of different signals are not.
    segments_per_signal = []
    # The overlap between segments: --noverlap if given (at most one sample
    # less than a segment), otherwise half a segment.
    seg_ovl = (min(noverlap, nperseg - 1) if noverlap is not None
               else nperseg // 2)

    for ping in cplx:
        # Give every ping the shape (sector, sample), with one row if the
        # data have no sector dimension.
        ping = np.atleast_2d(ping)
        ping = ping[:, min_sample:max_sample]

        # Drop NaN padding; pings can have different numbers of samples.
        valid = np.all(np.isfinite(ping), axis=0)
        ping = ping[:, valid]
        # If the ping is shorter than one segment, skip it. (scipy would
        # shorten the segment to fit, giving a spectrum with fewer
        # frequency bins that could not be added to the others.)
        if ping.shape[1] < nperseg:
            continue

        # Combine the sectors as requested, giving a list of the signals
        # whose spectra are computed: one, or one per sector for "each".
        if beam_combine == "mean":
            # The complex mean of the sectors (Eq. 8 of [A24]).
            signals = [ping.mean(axis=0)]
        elif beam_combine == "sum":
            # The complex sum: N_u times the mean.
            signals = [ping.sum(axis=0)]
        else:
            # beam_combine == "each": treat every sector as its own signal.
            signals = list(ping)

        for time_series in signals:
            # The periodograms of this signal's segments: an array with one
            # row per segment and one column per frequency bin (nperseg of
            # them). They are densities in linear units (sample units^2/Hz).
            seg_freq, periodograms = segment_periodograms(
                time_series, fs, nperseg, noverlap, window)

            # If this is the first signal used, set up the sum.
            if psd_sum is None:
                freq, psd_sum = seg_freq, np.zeros(periodograms.shape[1])

            # If a number of windows was requested, keep only as many of
            # this signal's segments as are still needed to reach it.
            if n_windows is not None:
                periodograms = periodograms[
                    :n_windows - sum(segments_per_signal)]

            # Add the periodograms to the sum, bin by bin, and count them.
            psd_sum += periodograms.sum(axis=0)
            segments_per_signal.append(periodograms.shape[0])

            # If the requested number of windows has been reached, stop
            # taking segments from the remaining sectors of this ping ...
            if n_windows is not None and sum(segments_per_signal) >= n_windows:
                break
        # ... and from the remaining pings.
        if (n_windows is not None and segments_per_signal
                and sum(segments_per_signal) >= n_windows):
            break

    # The PSD is the sum divided by the total number of segments, n, from all
    # pings (and sectors, for "each"). It is still in linear units; levels
    # in dB are computed only for printing and plotting.
    n = sum(segments_per_signal)
    # If no ping had at least one segment's worth of valid samples, there
    # is no PSD.
    if n == 0:
        return None, None, 0, 0
    rho2 = overlap_correlation(window, nperseg, seg_ovl,
                               max(segments_per_signal) - 1)
    return freq, psd_sum / n, n, equivalent_dof(segments_per_signal, rho2)


def write_csv(path, results, args):
    """Write the plotted values of every channel to a CSV file.

    There is one row per channel and frequency, with the frequency in Hz,
    the PSD and its lower and upper confidence limits in dB in the plotted
    unit, and, if --show-filter was given, the filter response as plotted
    (shifted to the PSD level). The remaining columns repeat, on every row,
    the unit and the averaging parameters, so that each row stands alone.
    """
    fields = ["channel", "frequency_hz", "psd_db", "ci_lower_db",
              "ci_upper_db", "filter_response_scaled_db", "unit",
              "n_windows", "dof", "confidence", "nperseg", "noverlap",
              "window", "beam_combine"]
    noverlap = args.noverlap if args.noverlap is not None else args.nperseg // 2
    with open(path, "w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(fields)
        for ch, result in results.items():
            filter_db = result["filter_db_scaled"]
            for i, frequency in enumerate(result["freq"]):
                writer.writerow([
                    ch, f"{frequency:.3f}", f"{result['psd_db'][i]:.3f}",
                    f"{result['ci_lo_db'][i]:.3f}",
                    f"{result['ci_hi_db'][i]:.3f}",
                    "" if filter_db is None else f"{filter_db[i]:.3f}",
                    result["unit_name"], result["n_win"],
                    f"{result['dof']:.2f}",
                    args.confidence, args.nperseg, noverlap, args.window,
                    args.beam_combine])


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def build_parser():
    """Return the command-line parser of ekPSD."""
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rawfile", help="The Simrad EK80 .raw file to read.")
    ap.add_argument("--nperseg", type=int, default=None,
                    help="The Welch segment length in samples (default "
                         "1000, the number of points in the EK80 software's "
                         "noise spectrum, so that the frequency resolution "
                         "is the same, fs/1000).")
    ap.add_argument("--noverlap", type=int, default=None,
                    help="The Welch segment overlap in samples (default "
                         "nperseg/2).")
    ap.add_argument("--window", default="hann",
                    help="The Welch window, as named by scipy.signal "
                         "(default hann).")
    ap.add_argument("--n-windows", type=int, default=None,
                    help="The number of Welch segments (windows) to average, "
                         "taken in ping order from the start of the file "
                         "(default: every segment in the file). Use the same "
                         "value, with the same --nperseg, --noverlap and "
                         "--window, to compare files with equal statistical "
                         "confidence.")
    ap.add_argument("--confidence", type=float, default=0.95,
                    help="The confidence level of the interval shaded around "
                         "the PSD (default 0.95).")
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
                         "conventions of the EK80 Diagnostics -> Noise "
                         "tab: power per spectral point (the per-hertz "
                         "level plus "
                         "10*log10(fs/1000)), the "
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
    ap.add_argument("--csv", default=None,
                    help="Write the plotted values (frequency, PSD, "
                         "confidence limits and, with --show-filter, the "
                         "scaled filter response) of every channel to this "
                         "CSV file.")
    ap.add_argument("--no-show", action="store_true",
                    help="Do not open a plot window.")
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    # Check what argparse cannot: --n-windows must be at least one window,
    if args.n_windows is not None and args.n_windows < 1:
        ap.error("--n-windows must be at least 1")
    # and the confidence level a probability strictly between 0 and 1.
    if not 0 < args.confidence < 1:
        ap.error("--confidence must be between 0 and 1")
    # Default segment length: 1000 samples, the number of points in the EK80
    # software's noise spectrum, so that the frequency resolution is the same.
    if args.nperseg is None:
        args.nperseg = EK80_POINTS
    # Default sector combination: the complex mean (Eq. 8 of [A24]), or, with
    # --ek80-display, the mean of the sectors' spectra, as the EK80 software
    # does.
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
            # Split-beam channels have a beam (sector) dimension; others do
            # not.
            if "beam" in da.dims:
                order.append("beam")
            order.append("range_sample")
            da = da.transpose(*order)

            # Step 4: Find the sample rate of the decimated signal and the
            # centre of the window used to undo the decimation aliasing.
            dt = retrieve_scalar_per_channel_by_name(ds, "sample_interval", ch)
            # Without a valid sample interval the sample rate, and so the
            # frequency axis, is unknown: skip the channel.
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
                # Only if at least one sector is empty in every ping.
                if not present.all():
                    print(f"    dropping {int((~present).sum())} sector(s) "
                          f"with no data (echopype padding)")
                    cplx = cplx[:, present, :]
            min_sample = args.min_sample
            # Unless --keep-pulse is given, find where the burst at the start
            # of each ping ends, and start after it (or at --min-sample, if
            # later).
            if not args.keep_pulse:
                end = pulse_end_sample(cplx)
                print(f"    start-of-ping burst ends at sample {end} "
                      f"({end / fs * 1e3:.2f} ms); earlier samples excluded")
                min_sample = max(min_sample, end)

            # Step 6: Combine the sectors (Eq. 8 of [A24] by default) and
            # average the periodograms of the Welch segments of every ping,
            # or of the first --n-windows of them, in sample units^2/Hz.
            freq, psd, n_win, dof = channel_psd(
                cplx, fs, args.nperseg, args.noverlap, args.window,
                min_sample, args.max_sample, args.beam_combine,
                args.n_windows,
            )
            # channel_psd found no ping with enough valid samples: skip the
            # channel.
            if freq is None:
                print(f"    no ping has {args.nperseg} valid samples (one "
                      f"segment) after sample {min_sample}; skipping "
                      f"{ch}")
                continue
            # The file has fewer segments than --n-windows asked for. All of
            # them were used, but the result is not at the requested N: warn.
            if args.n_windows is not None and n_win < args.n_windows:
                print(f"    WARNING: only {n_win} Welch segments available, "
                      f"fewer than --n-windows {args.n_windows}; using all")
            # The (lower, upper) factors that multiply the PSD to give its
            # confidence limits.
            ci_factors = confidence_factors(dof, args.confidence)
            print(f"    Welch segments averaged: N = {n_win}, equivalent "
                  f"degrees of freedom = {dof:.1f}, {100*args.confidence:g}% "
                  f"confidence interval = "
                  f"{10*np.log10(ci_factors[0]):+.2f} / "
                  f"{10*np.log10(ci_factors[1]):+.2f} dB")

            # Step 7: Map the frequencies of the decimated signal to
            # absolute frequency (Eqs. 1-2 of [A24]) and sort them in
            # increasing order.
            freq = absolute_frequency(freq, fc, fs)
            order = np.argsort(freq)
            freq, psd = freq[order], psd[order]

            # Step 8: Optionally compute the response of the receiver's two
            # filter stages for the overlay.
            # H_squared is |H(f)|^2, the combined power response of the two
            # filter stages (Section 6 of the walkthrough).
            H_squared = (filter_response(vend, ch, freq) if args.show_filter
                         else None)
            # --show-filter was given, but the file has no filter coefficients.
            if args.show_filter and H_squared is None:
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
            # Physical units need the conversion to W/Hz; --units relative
            # skips it.
            if unit in ("upa", "watts"):
                z_rx = retrieve_scalar_per_channel_by_name(
                    vend, "impedance_transceiver", ch)
                # The conversion needs the transceiver impedance; without it
                # only relative units are possible.
                if not z_rx:
                    sys.exit(f"{ch}: no transceiver impedance in file; "
                             "use --units relative")
                # The transducer impedance: --z-transducer if given; otherwise
                # the calibration table's, interpolated to every frequency, if
                # the table has impedances; otherwise echopype's 75 ohm
                # default.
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

            # Step 11: Derive the receive sensitivity M of the transducer, in
            # W/uPa^2: the power it delivers into a matched load per unit
            # mean-square pressure, so that P = M * p_a^2 (see "Acoustic
            # level" in the walkthrough, docs/ekPSD_walkthrough.pdf, and in
            # README.md). M comes from the calibrated gain g(f) if available
            # and from the nominal gain otherwise. It is an array over
            # frequency for a calibrated gain, or a single value for the
            # nominal gain. It stays None if it can't be derived.
            M, gain_source = None, None
            # The EK80 Diagnostics -> Noise tab uses the nominal gain even
            # when a calibration table is present (see "Matching the EK80
            # Diagnostics -> Noise tab" in README.md), so --ek80-display
            # does the same.
            if psd_w is not None and cal is not None and not args.ek80_display:
                M = receive_sensitivity_calibrated(freq, cal, c, args.rho)
                gain_source = "calibrated gain"
                M_db = 10 * np.log10(M)
                print(f"    calibrated gain: {cal[0].size} points, "
                      f"{cal[0][0]/1e3:g}-{cal[0][-1]/1e3:g} kHz, "
                      f"{cal[1].min():.2f}-{cal[1].max():.2f} dB; c = {c:.1f} "
                      f"m/s, rho = {args.rho:g} -> receive sensitivity "
                      f"M = {M_db.min():.1f} to {M_db.max():.1f} "
                      f"dB re 1 W/uPa^2, so dB re 1 uPa/sqrt(Hz) = "
                      f"dB re 1 W/Hz + {-M_db.max():.1f} to "
                      f"{-M_db.min():.1f} dB")
            # Otherwise, if the PSD is in W/Hz, use the nominal gain, scaled
            # with frequency as (f/f_n)^2,
            elif psd_w is not None:
                gain = nominal_gain_db(vend, ds, ch)
                # provided the file records the nominal gain and nominal
                # frequency.
                if gain is not None and f_nom:
                    M = receive_sensitivity(gain, f_nom, c, args.rho)
                    gain_source = "nominal gain"
                    M_db = 10 * np.log10(M)
                    print(f"    nominal gain: {gain:.1f} dB at {f_nom/1e3:g} "
                          f"kHz; c = {c:.1f} m/s, rho = {args.rho:g} -> "
                          f"receive sensitivity M = {M_db:.1f} dB re "
                          f"1 W/uPa^2, so dB re 1 uPa/sqrt(Hz) = "
                          f"dB re 1 W/Hz + {-M_db:.1f} dB")
            # uPa was asked for, but no gain was found: fall back to W/Hz and
            # say so.
            if unit == "upa" and M is None:
                print("    no transducer gain in file; reporting dB re 1 W/Hz")
                unit = "watts"
            # Step 12: Convert the PSD from W/Hz to mean-square pressure per
            # hertz, p_a^2 = P / M, in uPa^2/Hz; its level is in
            # dB re 1 uPa/sqrt(Hz).
            psd_upa = None if M is None else psd_w / M

            # With --ek80-display, convert every PSD from power per hertz to
            # power per spectral point, by multiplying by the point spacing
            # Delta_f = fs/1000, as the EK80 Diagnostics -> Noise tab
            # reports it.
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
            # Only if the file records the transmit band (see summary_band).
            if band is not None:
                print(f"    summary band         : {band[0]/1e3:.3f}-"
                      f"{band[1]/1e3:.3f} kHz")
                for key, spec in (("upa", psd_upa), ("watts", psd_w),
                                  ("relative", psd)):
                    # For each unit that could be computed (W/Hz and uPa need
                    # the impedances, and uPa the gain as well).
                    if spec is not None:
                        stats[key] = noise_summary(
                            freq, spec, band[0], band[1], f_nom,
                            args.cw_noise_bandwidth,
                            mean_over_all=args.ek80_display)
            # Unit labels: per spectral point with --ek80-display, per hertz
            # otherwise.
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
                # Also give the value in the other physical unit, in
                # parentheses, if it was computed.
                if other in stats:
                    v2 = 10 * np.log10(stats[other][name])
                    line += f"  ({v2:.1f} {names[other]})"
                print(f"    {name:22s}: {line}")

            # Step 14: Keep the PSD in the selected unit for plotting.
            shown = {"upa": psd_upa, "watts": psd_w, "relative": psd}[unit]
            results[str(ch)] = dict(freq=freq, psd=shown, fs=fs,
                                    H_squared=H_squared,
                                    settings=settings_summary(ds, ch),
                                    M=M, gain_source=gain_source,
                                    stats=stats.get(unit, {}), unit=unit,
                                    delta_f=(fs / EK80_POINTS
                                             if args.ek80_display else None),
                                    n_win=n_win, dof=dof,
                                    ci_factors=ci_factors,
                                    unit_name=names[unit])

    # No channel could be processed (no complex samples, or no valid data):
    # there is nothing to plot.
    if not results:
        sys.exit("No complex data could be processed.")

    # ------------------------------------------------------------------ plot
    # Step 15: Plot one axis per channel, stacked vertically, with the
    # optional filter overlay, a second axis in the other unit where the
    # receive sensitivity is a single value, and the three noise values in a
    # box.
    n = len(results)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.5 * n), squeeze=False)
    axes = axes[:, 0]
    for ax, (ch, result) in zip(axes, results.items()):
        freq, psd, H_squared, M = (result["freq"], result["psd"],
                                   result["H_squared"], result["M"])
        psd_db = 10 * np.log10(psd + np.finfo(float).tiny)
        # A second y axis can only show the other unit when the receive
        # sensitivity M is a single value (nominal gain), not when it
        # varies with frequency (calibrated gain). Then a level in
        # dB re 1 uPa/sqrt(Hz) is the level in dB re 1 W/Hz plus
        # upa_minus_w_db = -10*log10(M), at every frequency.
        single_M = M is not None and np.ndim(M) == 0
        upa_minus_w_db = -10 * np.log10(M) if single_M else None
        # The confidence interval is a constant offset in dB (see
        # confidence_factors).
        ci_lo_db = psd_db + 10 * np.log10(result["ci_factors"][0])
        ci_hi_db = psd_db + 10 * np.log10(result["ci_factors"][1])
        line, = ax.plot(freq / 1e3, psd_db, lw=1, label="PSD")
        ax.fill_between(freq / 1e3, ci_lo_db, ci_hi_db, color=line.get_color(),
                        alpha=0.25, lw=0,
                        label=f"{100*args.confidence:g}% confidence interval "
                              f"($\\nu$ = {result['dof']:.0f})")
        filter_db_scaled = None
        # With --show-filter, if the file has the coefficients, overlay the
        # filter response.
        if H_squared is not None:
            # Shift the filter response so that it equals the median PSD
            # level over the band where the response is within 3 dB of its
            # maximum.
            filter_db = 10 * np.log10(H_squared / H_squared.max()
                                      + np.finfo(float).tiny)
            median_psd_db = np.median(psd_db[filter_db > -3])
            filter_db_scaled = filter_db + median_psd_db
            ax.plot(freq / 1e3, filter_db_scaled, "k--", lw=1,
                    label="WBT x PC filter |H|$^2$ (scaled)")
            ax.set_ylim(ci_lo_db.min() - 5, ci_hi_db.max() + 5)
        ax.legend(fontsize=8)
        ax.set_title(f"{ch}  (fs = {result['fs']/1e3:.2f} kHz, "
                     f"N = {result['n_win']})"
                     f"\n{result['settings']}", fontsize=10)
        result.update(psd_db=psd_db, ci_lo_db=ci_lo_db, ci_hi_db=ci_hi_db,
                 filter_db_scaled=filter_db_scaled)
        upa_label = "dB re 1 $\\mu$Pa/$\\sqrt{\\mathrm{Hz}}$"
        w_label = "dB re 1 W/Hz"
        quantity = "PSD"
        # With --ek80-display the levels are per spectral point; label them so.
        if result["delta_f"]:
            # EK80 Diagnostics -> Noise tab convention: power per spectral
            # point, with the points Delta_f = fs/1000 apart.
            quantity = (f"Power per spectral point, $\\Delta f$ = "
                        f"{result['delta_f']:.4g} Hz")
            upa_label = "dB re 1 $\\mu$Pa"
            w_label = "dB re 1 W"
        # Label the left axis in the plotted unit, and add a right axis in the
        # other physical unit if the receive sensitivity is a single value.
        if result["unit"] == "upa":
            ax.set_ylabel(f"{quantity}\n"
                          f"({upa_label}, {result['gain_source']})")
            # Only for the nominal gain, a single value of M.
            if single_M:
                # The right axis shows the same PSD in dB re 1 W/Hz.
                sec = ax.secondary_yaxis(
                    "right", functions=(lambda y, d=upa_minus_w_db: y - d,
                                        lambda y, d=upa_minus_w_db: y + d))
                sec.set_ylabel(w_label)
        # W/Hz on the left; uPa/sqrt(Hz) on the right if M is a single value.
        elif result["unit"] == "watts":
            ax.set_ylabel(f"{quantity}\n({w_label})")
            # Only for the nominal gain, a single value of M.
            if single_M:
                # The right axis shows the same PSD in dB re 1 uPa/sqrt(Hz).
                sec = ax.secondary_yaxis(
                    "right", functions=(lambda y, d=upa_minus_w_db: y + d,
                                        lambda y, d=upa_minus_w_db: y - d))
                sec.set_ylabel(f"{upa_label}\n({result['gain_source']})")
        else:
            ax.set_ylabel("PSD (dB re 1 unit$^2$/Hz,\nuncalibrated)")
        # Show the three noise summary values in a box, if they were computed.
        if result["stats"]:
            lines = []
            for name, val in result["stats"].items():
                lines.append(f"{name}: {10 * np.log10(val):.1f}")
            ax.text(0.01, 0.03, "\n".join(lines), transform=ax.transAxes,
                    fontsize=7, va="bottom", ha="left",
                    bbox=dict(boxstyle="round", fc="white", alpha=0.8, lw=0.5))
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel("Frequency (kHz)")
    title = ("Power spectrum of EK80 complex samples, EK80 "
             "Diagnostics -> Noise tab convention"
             if args.ek80_display else "Welch PSD of EK80 complex samples")
    n_all = sorted(set(result["n_win"] for result in results.values()))
    # Put N in the figure title if it is the same for every channel.
    if len(n_all) == 1:
        title += f" (N = {n_all[0]})"
    fig.suptitle(f"{title}\n{args.rawfile}")
    fig.tight_layout()

    # Step 16: Write the plotted values to a CSV file, one row per channel
    # and frequency, so that the plot can be reproduced elsewhere.
    if args.csv or args.out:
        print()  # separate the last channel's block from the "Saved" lines
    # Write the CSV file if --csv was given.
    if args.csv:
        write_csv(args.csv, results, args)
        print(f"Saved {args.csv}")

    # Step 17: Save the figure and show it.
    # Save the figure if --out was given,
    if args.out:
        fig.savefig(args.out, dpi=150)
        print(f"Saved {args.out}")
    # and open the plot window unless --no-show was given.
    if not args.no_show:
        plt.show()


# Run main() when the file is run as a script (the ekPSD command calls main()
# directly).
if __name__ == "__main__":
    main()
