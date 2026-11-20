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
    ek80-psd file.raw --keep-pulse
    ek80-psd file.raw --ek80-display
    ek80-psd file.raw --nperseg 512 --min-sample 500 --max-sample 20000
    ek80-psd file.raw --units watts

References
----------
Copies of these documents are in the docs/ directory. Equation numbers
refer to the published version of [A24], which differ from those of its
arXiv preprint (arXiv:2104.07248).

[A24]  Andersen, L. N., Chu, D., Handegard, N. O., Heimvoll, H.,
       Korneliussen, R., Macaulay, G. J., Ona, E., Patel, R., and
       Pedersen, G. (2024). "Quantitative processing of broadband data as
       implemented in a scientific split-beam echosounder." Methods in
       Ecology and Evolution 15(2), 317-328. doi:10.1111/2041-210X.14261
[LK16] Lunde, P., and Korneliussen, R. J. (2016). "Power-budget equations
       and calibration factors for fish abundance estimation using
       scientific echo sounder and sonar systems." Journal of Marine
       Science and Engineering 4(3), 43. doi:10.3390/jmse4030043
[KM]   Kongsberg. Simrad EK80 Reference Manual, 395234/M, Diagnostics
       dialog box, Noise page.
       https://www.kongsbergdiscovery.online/ek80/ref/ek80_ref_en_us.pdf
[KI]   Kongsberg. Simrad EK80 Interface Specifications, 463229/F, raw file
       datagrams.
       https://www.kongsbergdiscovery.online/ek80/interface_en/default.html

Output
------
For each channel, the script prints the settings stored in the file
(channel mode, pulse type, transmit power, pulse duration for CW pulses,
frequency band and sample rate) followed by the three noise values that the
Noise page of the EK80 software reports (see "Noise summary values"). It
then plots one axis per channel, stacked vertically. By default, the PSD
and the noise values are given in dB re 1 uPa/sqrt(Hz), the unit used by
the EK80 software [KM], converted with the receive sensitivity derived
from the transducer gain as described below, and the values in
dB re 1 W/Hz are printed alongside. When the conversion is a single offset
(nominal gain), a right-hand axis shows the PSD in dB re 1 W/Hz; when it
varies with frequency (calibrated gain), there is no second axis. With
--units watts, the PSD is plotted in dB re 1 W/Hz, and with --units
relative it is plotted in sample units^2/Hz.

Frequency axis
--------------
[A24] describes the receiver processing as a sequence of stages, each of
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
later of the two is used. This also matches [KM], which states that the
EK80 software estimates noise from the range after the transmit pulse.

Received electric power (dB re 1 W/Hz)
---------------------------------------
[A24] defines the received power into a matched receiver load, summed over
all N_u transducer sectors, as (Eq. 13)

    p = N_u * (|y| / (2*sqrt(2)))^2 * (|z_rx + z_td| / z_rx)^2 / z_td

where y is the complex sample averaged over the sectors (Eq. 8), z_rx is
the transceiver impedance and z_td is the transducer impedance. In [A24],
y is the pulse-compressed signal. This script does not pulse-compress;
it applies the same scale factor to the Welch PSD of the uncompressed
sector-mean samples. The result is the PSD, in W/Hz, of the electric power
delivered to a matched load within the receiver's filter bandwidth.
Integrating it over frequency recovers the time-domain mean of p computed
from the uncompressed samples. z_rx is read from the file. If the file
contains a broadband calibration table for the channel (see below), z_td is
taken from that table at each frequency; otherwise it is 75 ohm, the
default used by echopype. --z-transducer sets a constant z_td that
overrides both. With --beam-combine sum, the
factor is divided by N_u^2 relative to "mean", because the sum is N_u times
the mean. With --beam-combine each, every sector is treated as a separate
receiver with N_u = 1.

Acoustic level (dB re 1 uPa/sqrt(Hz))
-------------------------------------
This script writes levels with the traditional references: dB re
1 uPa/sqrt(Hz) for a spectral density and dB re 1 uPa for a power per
spectral point. The quantity computed is the mean-square pressure (per hertz,
or per point), and 10*log10(p^2 / p_ref^2) = 20*log10(p / p_ref), so these
levels are numerically equal to the same levels written with the mean-square
references dB re 1 uPa^2/Hz and dB re 1 uPa^2. [KM] states that the
EK80 software compensates its PSD for the transducer receive sensitivity.
The file does not contain a receive sensitivity, so this script derives
one from the transducer gain. The derivation is this script's own and is
not given in [A24]. [LK16] (Eqs. 3-4) defines the axial transducer gain as
g0 = eta * D0, the product of the electroacoustic efficiency and the axial
directivity factor. The single-target power budget in [A24] (Eq. 19) contains
the product p_tx * lambda^2 * g^2 / (16*pi^2). That product equals the
intensity incident on the target, p_tx * g / (4*pi*r^2), multiplied by an
effective receiving area A = g * lambda^2 / (4*pi). A plane wave with
mean-square pressure p_a^2 therefore delivers a received power
P = A * p_a^2 / (rho * c), which gives

    p_a^2 [Pa^2/Hz] = P [W/Hz] * 4*pi*rho*c / (g * lambda^2)

and multiplying by 10^12 converts Pa^2 to uPa^2.

The gain g comes from one of two sources:
  * Calibrated gain. If the Transducer configuration XML contains a
    broadband calibration for the channel (FrequencyPar elements, which
    echopype stores as "gain" and "impedance_transducer" against
    "cal_frequency"), the script interpolates the gain g(f) at each
    frequency and uses lambda(f) = c/f. The conversion then varies across
    the band. Outside the calibrated band, the gain at the nearest end of
    the table is used.
  * Nominal gain. Otherwise, the script uses the gain g0 at the nominal
    frequency f_n (echopype variable "gain_correction", taking the
    pulse-duration entry nearest to the recorded pulse duration) and
    assumes that the gain scales as g(f) = g0 * (f/f_n)^2, as it would for
    a transducer of fixed effective area. Under that assumption,
    g * lambda^2 = g0 * (c/f_n)^2 is constant across the band, and the
    conversion reduces to a single offset in dB, which the script prints.
The script prints which source it used for each channel. The sound speed c
is the transducer sound speed recorded in the file (override with
--sound-speed), and the water density rho defaults to 1026 kg/m^3 (--rho).
The result is the on-axis plane-wave pressure that would produce the
measured power. For a noise field arriving from many directions, the true
pressure level differs because the beam pattern weights each direction.

The levels from this script are per hertz. The Noise page of the current
EK80 software reports levels that are per frequency bin, even though it
labels them dB re 1 uPa/sqrt(Hz); see "Matching the EK80 Noise page"
below.

Noise summary values
--------------------
[KM] describes the Noise page of the EK80 software, which must be in
passive mode to show it. For LFM pulses, the page plots the spectrum of the
received noise, estimated with Welch's method from the echogram range after
the transmit pulse, compensated for the transducer receive sensitivity and
bandwidth, and reported in dB re 1 uPa/sqrt(Hz). [KM] summarises the
spectrum with three values, which this script computes from its own Welch
PSD as follows by default:
  * Mean noise level: [KM] defines it as "the average value of all data
    points in the noise plot". The script averages the PSD over the band
    described below. (With --ek80-display it averages over the whole
    spectrum instead; see "Matching the EK80 Noise page".)
  * Estimated noise floor: [KM] defines it as "a mean level calculated from
    the quietest 10% of samples in the noise plot". The script averages the
    quietest 10% of the PSD bins in the band.
  * CW band noise: [KM] defines it as "the mean noise within the bandwidth
    of a 512 us pulse around the transducer's nominal frequency". [KM] does
    not give that bandwidth; the script uses 1/(512 us), or 1953 Hz, which
    can be changed with --cw-noise-bandwidth. The comparison described in
    "Matching the EK80 Noise page" confirmed this bandwidth.
For an LFM pulse, the band is the transmit band recorded in the file. For a
CW pulse, the recorded start and stop frequencies are equal, so the band is
the nominal bandwidth of the transmitted pulse, from f - 1/(2*tau) to
f + 1/(2*tau), where f is the transmit frequency and tau is the pulse
duration. [KM] states that in CW mode the software reports a single noise
value at the operating frequency; the script reports all three values for
CW pulses, and they are close to each other because the bands are narrow.

The script takes all means in linear power and then converts them to dB.
[KM] does not say whether the software averages the plotted values in dB
or in linear power. Averaging in dB gives a lower value wherever the PSD
varies across the band, for example around tones; the size of the
difference depends on the spectrum. [KM] also states that the software
averages the spectrum over a calculation interval set by the user (200
pings in the installation examined during development); the script
averages over all pings in the file. The 2024 version of the EK80
software, which was used to view the example files, instead displays a
"Noise Estimate" and a noise spectrum in dB rel 1 W; this script does not
reproduce those displays.

Matching the EK80 Noise page (--ek80-display)
---------------------------------------------
The noise spectra of the current EK80 software were obtained exactly through
its REST noise-spectrum subscription [KI] (NoiseDatagram in the software's
sounder.proto) for seven pings of each channel of a passive-mode file, and
compared with this script for the same pings and the same 10 to 160 m range
window (analysis/ek80_rest_noise.py and analysis/compare_rest.py). The
comparison showed the following:
  * Each spectrum has 1000 points spread evenly over one sample-rate width,
    centred on the transmit band, the same alias window that this script
    uses. The points are therefore Delta_f = fs/1000 apart, which is the bin
    spacing of a 1000-point FFT. Delta_f is neither the bandwidth of a point
    (with a Hann window, each FFT point responds to an equivalent noise
    bandwidth of 1.5 * Delta_f) nor the total bandwidth (fs).
  * The levels are power per spectral point, not power per hertz: they
    equal this script's per-hertz levels L_Hz plus 10*log10(Delta_f),

        L_EK80 = L_Hz + 10*log10(fs / 1000),

    which is a power spectrum whose points add up to the total mean power
    (the normalisation |X_k|^2 / N^2 of an unwindowed N-point FFT). The
    software nevertheless labels them dB re 1 uPa/sqrt(Hz). This correction
    reproduced the ES70-18CD spectrum, which uses the nominal gain, to
    within 0.1 dB, with no tilt across the band. For the ES200-7C, which uses a calibration table, a
    residual of +1.45 dB (software minus script) remained, rising by about
    1.6 dB across the band.
  * Mean noise level is the linear mean over all 1000 points, including the
    points outside the transmit band. Estimated noise floor is the mean of
    the quietest 10% of the points within the transmit band. CW band noise is
    the linear mean over +-976.6 Hz, that is 1/(512 us), around the nominal
    frequency. Computed in these ways from the software's own spectrum, all
    three reproduced the values that the software reported to within 0.1 dB.
  * The software combines the four sectors by averaging their power
    spectra, not by averaging their complex samples. With the complex mean
    of Eq. 8 of [A24], the ES70-18CD differed by up to 6 dB between 66 and
    73 kHz, where the noise was partly correlated between sectors; with the
    mean of the sector power spectra (--beam-combine each), the difference
    was the same across the whole band (+0.8 dB, spread 1.4 dB). For noise
    that is uncorrelated between sectors, the two methods give the same
    level.
  * The software converts to pressure with the nominal gain, scaled as
    (f/f_n)^2, even for a channel that has a calibration table. For the
    ES200-7C, using the calibration table left a difference that varied by
    0.9 dB across the band, following the shape of the calibrated gain;
    using the nominal gain made it constant to within 0.3 dB.
  * The software computes each spectrum from a single ping.
With all of these conventions applied, the software's levels were higher
than the script's by a constant +2.7 dB for the ES200-7C and +0.8 dB for
the ES70-18CD. The cause of these remaining differences has not been
found.
The option --ek80-display applies these conventions: it uses Welch segments
of 1000 samples (unless --nperseg is given), so that the frequency
resolution is fs/1000; it averages the power spectra of the sectors (unless
--beam-combine is given); it uses the nominal gain even when a calibration
table is present; it reports the spectrum and the noise values as power per
spectral point, L_Hz + 10*log10(fs/1000), in dB re 1 uPa (or dB re 1 W);
and it takes the Mean noise level over the whole spectrum. It still
averages over all pings in the file rather than showing a single ping.
These levels are not spectral densities and depend on the sample rate, so
they are useful only for comparison with the EK80 software.

Other notes
-----------
  * Split-beam transducers record one complex sample per sector, usually
    four. By default (--beam-combine mean), the complex samples are averaged
    over sectors before the PSD is computed, as in Eq. 8 of [A24]. With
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
# one sample-rate width (see "Matching the EK80 Noise page").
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
    The module docstring explains the derivation.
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
    The module docstring explains the derivation and its limitations.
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
    NaN if its band contains no frequency bins. The module docstring explains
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
            # dB re 1 uPa/sqrt(Hz) (see the module docstring), using the
            # calibrated gain g(f) if available and the nominal gain
            # otherwise. It is an array over frequency for a calibrated
            # gain, or a single value for the nominal gain.
            offset, gain_source = None, None
            # The EK80 Noise page uses the nominal gain even when a
            # calibration table is present (see "Matching the EK80 Noise
            # page"), so --ek80-display does the same.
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
