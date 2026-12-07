# ekPSD

Tools for measuring self-noise and ambient noise with a Simrad EK80
echosounder, typically operated in passive mode.

* **`ekPSD`** computes and plots the Welch power spectral density (PSD)
  of the complex samples in an EK80 `.raw` file, one plot per channel. It
  reports the PSD in dB re 1 µPa/√Hz and reproduces the three summary values
  on the Diagnostics → Noise tab of the EK80 software.
* **`ekScan`** scans a directory tree of `.raw` files and reports which
  files contain passive-mode pings, and the range to which each channel was
  recorded.

![Welch PSD of an ES200-7C and an ES70-18CD recorded in passive mode, in dB re 1 µPa/√Hz, with the combined receiver filter response overlaid](docs/images/psd_example.png)

*Output of `ekPSD data/DRIX08-D20260930-T145130-excerpt.raw --show-filter` for
an ES200-7C (160–260 kHz) and an ES70-18CD (55–90 kHz), both recorded in
passive mode with LFM pulses. The dashed line is the combined response of
the two receiver filter stages stored in the file, and the shaded band, too
narrow to see at this scale, is the 95% confidence interval. The right-hand
axis gives the same PSD in dB re 1 W/Hz.*

For a step-by-step illustration of how `ekPSD` computes these plots,
with a figure at each step, the equations from the references, and an
example for every option, see the walkthrough
[docs/ekPSD_walkthrough.pdf](docs/ekPSD_walkthrough.pdf).

## Installation

### Windows

In PowerShell, run

```powershell
irm https://raw.githubusercontent.com/valschmidt/ekPSD/main/install.ps1 | iex
```

This runs [install.ps1](install.ps1), which installs
[uv](https://docs.astral.sh/uv/) (a Python package manager) if you don't have
it, and uses it to install `ekPSD` and `ekScan` with their own copy of
Python and of the packages they need. Everything is installed for your user
account only, so you don't need administrator rights, and it doesn't touch any
other Python on the computer. Then, in a **new** PowerShell window, type
`ekPSD --help`, or `ekPSD C:\path\to\file.raw`.

**Updating:** run the same `irm ... | iex` command again.

**Uninstalling:** run

```powershell
irm https://raw.githubusercontent.com/valschmidt/ekPSD/main/uninstall.ps1 | iex
```

[uninstall.ps1](uninstall.ps1) removes `ekPSD` and `ekScan` and the
packages installed for them (it runs `uv tool uninstall ekPSD`). It keeps
uv, and the copy of Python that uv installed, because other programs may use
them. To remove those too, run it with `-All`:

```powershell
& ([scriptblock]::Create((irm https://raw.githubusercontent.com/valschmidt/ekPSD/main/uninstall.ps1))) -All
```

With `-All` it also removes uv, every copy of Python that uv installed, and
uv's download cache, and takes uv's folder (`%USERPROFILE%\.local\bin`) off
the PATH when it is empty. It does this only if no other program is
installed with uv (`uv tool list`), and only if uv was installed by
`install.ps1`; otherwise it leaves uv alone and says why. Any Python
environments you made yourself with uv's copies of Python will stop working.

**Testing changes to the installer:** from a copy of the repository, run

```powershell
powershell -ExecutionPolicy Bypass -File .\install.ps1 -Source .
powershell -ExecutionPolicy Bypass -File .\uninstall.ps1
```

`-Source` takes a folder holding the code, or a URL of a zip archive of it.

### Linux, macOS, or an existing Python environment

```sh
pip install -e .
```

This installs the `ekPSD` and `ekScan` commands, together with
echopype, NumPy, SciPy and Matplotlib. `pip uninstall ekPSD` removes them.

## Examples

```sh
# Plot the PSD of each channel in dB re 1 uPa/sqrt(Hz) and print the noise summary values.
ekPSD file.raw

# Overlay the receiver filter response and save the figure to psd.png.
ekPSD file.raw --show-filter --out psd.png

# Include the burst at the start of each ping, which is excluded by default.
ekPSD file.raw --keep-pulse

# Report the spectrum and noise values with the conventions of the EK80
# Diagnostics → Noise tab.
ekPSD file.raw --ek80-display

# Use 512-sample Welch segments and only range samples 500 to 19999.
ekPSD file.raw --nperseg 512 --min-sample 500 --max-sample 20000

# Plot the PSD in dB re 1 W/Hz into a matched load instead of acoustic units.
ekPSD file.raw --units watts

# Average exactly 500 Welch segments, for comparison with other files at the
# same N, and write the plotted values to psd.csv.
ekPSD file.raw --n-windows 500 --csv psd.csv

# Shade a 99% confidence interval around the PSD instead of the default 95%.
ekPSD file.raw --confidence 0.99

# List the .raw files under /path/to/data that contain passive-mode pings.
ekScan /path/to/data

# List every .raw file under /path/to/data, passive or not.
ekScan /path/to/data --all

# Also write one row per file and channel to scan.csv.
ekScan /path/to/data --csv scan.csv

# List only files with a passive channel recorded to at least 300 m.
ekScan /path/to/data --min-range 300
```

## Usage

The full output of `--help` for each command follows.

### `ekPSD`

```text
usage: ekPSD [-h] [--nperseg NPERSEG] [--noverlap NOVERLAP] [--window WINDOW]
             [--n-windows N_WINDOWS] [--confidence CONFIDENCE]
             [--min-sample MIN_SAMPLE] [--max-sample MAX_SAMPLE]
             [--beam-combine {mean,sum,each}] [--units {upa,watts,relative}]
             [--z-transducer Z_TRANSDUCER] [--sound-speed SOUND_SPEED]
             [--rho RHO] [--cw-noise-bandwidth CW_NOISE_BANDWIDTH]
             [--ek80-display] [--keep-pulse] [--show-filter] [--out OUT]
             [--csv CSV] [--no-show]
             rawfile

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

positional arguments:
  rawfile               The Simrad EK80 .raw file to read.

options:
  -h, --help            show this help message and exit
  --nperseg NPERSEG     The Welch segment length in samples (default 1000, the
                        number of points in the EK80 software's noise
                        spectrum, so that the frequency resolution is the
                        same, fs/1000).
  --noverlap NOVERLAP   The Welch segment overlap in samples (default
                        nperseg/2).
  --window WINDOW       The Welch window, as named by scipy.signal (default
                        hann).
  --n-windows N_WINDOWS
                        The number of Welch segments (windows) to average,
                        taken in ping order from the start of the file
                        (default: every segment in the file). Use the same
                        value, with the same --nperseg, --noverlap and
                        --window, to compare files with equal statistical
                        confidence.
  --confidence CONFIDENCE
                        The confidence level of the interval shaded around the
                        PSD (default 0.95).
  --min-sample MIN_SAMPLE
                        The first range sample to include (default 0).
  --max-sample MAX_SAMPLE
                        The range sample after the last one to include
                        (default: all samples).
  --beam-combine {mean,sum,each}
                        How the transducer sectors are combined: the complex
                        mean (default), the complex sum, or a separate PSD for
                        each sector, averaged (default with --ek80-display).
  --units {upa,watts,relative}
                        The units of the PSD and the noise values: dB re 1
                        uPa/sqrt(Hz) with the receive sensitivity derived from
                        the transducer gain, as reported by the EK80 software
                        (default); dB re 1 W/Hz into a matched load; or dB re
                        1 sample unit^2/Hz.
  --z-transducer Z_TRANSDUCER
                        A constant transducer impedance in ohm for W/Hz
                        (default: the impedance in the channel's calibration
                        table, or 75 ohm, the echopype default, if there is no
                        table).
  --sound-speed SOUND_SPEED
                        The sound speed in m/s used for the uPa conversion
                        (default: the transducer sound speed recorded in the
                        file).
  --rho RHO             The water density in kg/m^3 used for the uPa
                        conversion (default 1026).
  --cw-noise-bandwidth CW_NOISE_BANDWIDTH
                        The bandwidth in Hz used for 'CW band noise' (default
                        1/(512 us) = 1953 Hz).
  --ek80-display        Report the PSD and the noise values with the
                        conventions of the EK80 Diagnostics -> Noise tab:
                        power per spectral point (the per-hertz level plus
                        10*log10(fs/1000)), the mean of the sector power
                        spectra, the nominal gain, and the Mean noise level
                        over the whole spectrum.
  --keep-pulse          Include the burst at the start of each ping in the
                        PSD. By default it is detected and excluded.
  --show-filter         Overlay the combined response of the two receiver
                        filter stages stored in the file.
  --out OUT             Save the figure to this file.
  --csv CSV             Write the plotted values (frequency, PSD, confidence
                        limits and, with --show-filter, the scaled filter
                        response) of every channel to this CSV file.
  --no-show             Do not open a plot window.
```

### `ekScan`

```text
usage: ekScan [-h] [--all] [--min-range MIN_RANGE] [--csv CSV] directory

Scan a directory tree of Simrad EK80 .raw files and report which files
contain passive-mode pings.

Usage:
    ekScan /path/to/data
    ekScan /path/to/data --all
    ekScan /path/to/data --csv scan.csv
    ekScan /path/to/data --min-range 300

How it works
------------
An EK80 .raw file is a sequence of datagrams. Each datagram starts with a
4-byte little-endian length, followed by a 4-character type, an 8-byte
timestamp and the payload, and ends with a repeat of the length [KI]. The
length counts the type, timestamp and payload. The scanner reads only the
16-byte header of each datagram, reads the payload of the XML0 datagrams
and the 140-byte header of the RAW3 sample datagrams, and skips over all
other bytes, including the sample values. A file of 100 MB is therefore
scanned in a fraction of a second.

In the files examined during development, the EK80 writes one Parameter XML
datagram before each ping's sample datagram (RAW3), and that Parameter
datagram contains one <Channel> element for the pinging channel; the
counts below agree with the ping counts that echopype reports. The scanner
counts
these elements by channel, by ChannelMode and by PulseForm. [KI] defines
the two attributes on the Initial Parameter XML datagram page: ChannelMode
0 indicates active mode and 1 indicates passive mode, and PulseForm 0
indicates CW and 1 indicates LFM up. Other values are reported as numbers.

By default, the scanner lists only the files that contain at least one
passive ping, and it marks files in which a channel has both active and
passive pings. With --all, it lists every file.

Recorded range
--------------
The header of each RAW3 sample datagram [KI] contains the channel ID, the
number of the first sample (Offset) and the number of samples (Count). The
scanner takes the sample interval and the sound speed from the most recent
Parameter datagram for the same channel and reports, for each channel, the
largest recorded range, (Offset + Count) * SampleInterval * SoundVelocity / 2.
This is the range from the transducer to the last recorded sample, using the
sound speed stored with the ping. With --min-range, the scanner lists only
the files in which at least one channel with passive pings was recorded to
that range or beyond.

References
----------
[KI]  Kongsberg. Simrad EK80 Interface Specifications, 463229/F, raw file
      datagrams (Parameter XML datagram and RAW3 sample datagram). A copy is
      in the docs/ directory.
      https://www.kongsbergdiscovery.online/ek80/interface_en/default.html

Copyright (c) 2026, Val E. Schmidt and the University of New Hampshire.
BSD 3-Clause License; see LICENSE.

positional arguments:
  directory             The directory to search, including subdirectories, for
                        .raw files.

options:
  -h, --help            show this help message and exit
  --all                 List every file, not only those with passive pings.
  --min-range MIN_RANGE
                        List only files in which a channel with passive pings
                        was recorded to at least this range in metres.
  --csv CSV             Also write one row per file and channel to this CSV
                        file.
```

## Contents of the repository

| Path | Contents |
|---|---|
| `ekPSD.py` | The `ekPSD` command. |
| `ekScan.py` | The `ekScan` command. Its docstring describes how the scanner reads the datagrams. |
| `analysis/` | Exploratory scripts used to work out how the EK80 software computes its noise spectrum, including the comparison with the spectra published through its REST interface. See `analysis/README.md`. |
| `install.ps1`, `uninstall.ps1` | Install and remove `ekPSD` and `ekScan` on Windows with uv (see [Installation](#windows)). |
| `docs/` | Copies of the cited references and the EK80 `sounder.proto` (see `docs/README.md`), and [`ekPSD_walkthrough.pdf`](docs/ekPSD_walkthrough.pdf), a step-by-step illustration of the processing with plots and a reference for every option, built by `python docs/make_walkthrough.py` (needs pdflatex). |
| `data/` | `DRIX08-D20260930-T145130-excerpt.raw`, the example file used in this README and the walkthrough: the first 3 pings of a passive-mode recording, each cut to its first 0.2 s (4.6 MB, from 86 MB), made with `tools/raw_excerpt.py`. Other `.raw` files put here are not tracked by git. |
| `tools/` | `raw_excerpt.py`, which writes a smaller copy of a `.raw` file: its first few pings, each cut to its first part (`--pings`, `--duration`). |

---

# How `ekPSD` works

Equation numbers refer to the published version of [A24], which differ from
those of its arXiv preprint (arXiv:2104.07248). The references are listed at
the end of this file.

## Processing in brief

For each channel, `ekPSD` does the following. The sections below, and the
walkthrough [docs/ekPSD_walkthrough.pdf](docs/ekPSD_walkthrough.pdf), give
the details.

1. Read the complex samples, an array of (ping, sector, sample).
2. In each ping, drop the samples before the end of the start-of-ping burst
   (see [Transmit pulse](#transmit-pulse)) and any NaN padding. A ping with
   fewer valid samples than one segment (`--nperseg`) is skipped.
3. Combine the sectors into one complex time series per ping, a "signal":
   their complex mean by default. With `--beam-combine each`, every sector
   of every ping is a signal of its own.
4. Cut each signal into segments of `--nperseg` samples (default 1000) that
   overlap by `--noverlap` samples (default half a segment). For each
   segment, remove its mean, multiply it by the window (default Hann), take
   the FFT X, and compute the periodogram |X|² / (fs·Σw²), a density in
   sample units²/Hz. The periodograms of one signal are the columns of its
   spectrogram.
5. Add the periodograms of every segment of every signal, bin by bin, to a
   running sum, in ping order. With `--n-windows N`, stop after N segments.
6. Divide the sum by the total number of segments, N, from all pings. This
   is the PSD: every segment has the same weight, whichever ping it came
   from. The number of segments from each ping is used only for the degrees
   of freedom of the confidence interval (see
   [Averaging and confidence interval](#averaging-and-confidence-interval)),
   because overlapping segments of the same ping are correlated and those
   of different pings are not.
7. Map the frequencies of the decimated signal to absolute frequency (see
   [Frequency axis](#frequency-axis)).
8. Convert the PSD to received power in W/Hz by multiplying it by the
   matched-load factor, and from there to mean-square pressure in µPa²/Hz
   by dividing it by the receive sensitivity (see
   [Received electric power](#received-electric-power-db-re-1-whz) and
   [Acoustic level](#acoustic-level-db-re-1-µpahz)). With `--units watts`
   the second conversion is skipped, and with `--units relative` both are.
9. With `--ek80-display` only, convert power per hertz to power per
   spectral point, as the EK80 software shows it, by multiplying by the
   point spacing Δf = fs/1000: W/Hz becomes W, and µPa²/Hz becomes µPa², so
   that levels in dB re 1 µPa/√Hz become levels in dB re 1 µPa (see
   [Matching the EK80 Diagnostics → Noise tab](#matching-the-ek80-diagnostics--noise-tab---ek80-display)).
10. Compute the three noise summary values as means of the PSD (see
    [Noise summary values](#noise-summary-values)).
11. Convert to dB, 10·log10, only at the end, to print the noise values and
    to plot the PSD and write it to the CSV file. The confidence limits
    are added as constant offsets in dB.

Every step up to the last works in linear units: power, or power per hertz.
Sums, means and unit conversions are all done there, and each conversion is
a multiplication. Means of dB values would be lower than the dB value of the
mean wherever the PSD varies.

## Output

For each channel, the script prints the settings stored in the file
(channel mode, pulse type, transmit power, pulse duration for CW pulses,
frequency band and sample rate) followed by the three noise values that the
EK80 software reports on its Diagnostics → Noise tab (see
[Noise summary values](#noise-summary-values)). It then plots one axis per
channel, stacked vertically.

By default, the PSD and the noise values are given in dB re 1 µPa/√Hz, the
unit used by the EK80 software [KM], converted with the receive sensitivity
derived from the transducer gain as described below, and the values in
dB re 1 W/Hz are printed alongside. When the conversion is a single offset
(nominal gain), a right-hand axis shows the PSD in dB re 1 W/Hz; when it
varies with frequency (calibrated gain), there is no second axis. With
`--units watts`, the PSD is plotted in dB re 1 W/Hz, and with
`--units relative` it is plotted in sample units²/Hz.

## Frequency axis

[A24] describes the receiver processing as a sequence of stages, each of
which applies a complex band-pass filter and then decimates (Eq. 1), giving
a final sample rate equal to the receiver sample rate divided by the product
of the decimation factors (Eq. 2). The chain contains no mixing stage. The
filter coefficients and decimation factors are recorded in the FIL1
datagrams [KI]; echopype stores them as the WBT (first-stage) and PC
(second-stage) filters.

Because each decimation aliases the band down by a multiple of the output
sample rate fs, the spectrum of the recorded samples is generally not
centred on the transmit centre frequency. The script maps each Welch
frequency bin back to absolute frequency by choosing the alias that lies in
the window [fc − fs/2, fc + fs/2), where fc is the midpoint of the transmit
band recorded in the file. The option `--show-filter` overlays the combined
response of the two filter stages, computed from the stored coefficients; a
PSD of noise should follow this shape.

## Transmit pulse

In active mode, each ping begins with the transmit pulse, which can be
roughly 100 dB above the noise. In the passive-mode example file examined
during development, a burst of similar duration was also present at the
start of every ping; its origin has not been established. Either burst
dominates a PSD of the whole record.

By default, the script therefore finds where the burst ends in each channel
and excludes the earlier samples from the PSD and the noise summary values.
The option `--keep-pulse` includes them instead. The option `--min-sample`
sets a later first sample if needed; the later of the two is used. This
also matches [KM], which states that the EK80 software estimates noise from
the range after the transmit pulse. `analysis/pulse_end_plots.py`
illustrates the detection on several files.

## Averaging and confidence interval

The PSD is the mean of the periodograms of Welch segments: each ping (with
`--beam-combine each`, each ping and sector) is divided into segments of
`--nperseg` samples that overlap by `--noverlap` samples, and the windowed
periodogram of every segment is computed. By default, every segment in the
file is averaged. With `--n-windows N`, only the first N segments, taken in
ping order from the start of the file, are averaged; if the file has fewer,
the script prints a warning and uses them all. The number of segments
averaged is shown as "N = …" in each plot title, and in the figure title when
it is the same for every channel. Pings with fewer valid samples than one
segment are skipped, so every segment has the full length. Spectra computed with the same N,
`--nperseg`, `--noverlap`, `--window` and `--beam-combine` have the same
statistical uncertainty and can be compared directly.

The default segment length is 1000 samples, the number of points in the
noise spectrum of the EK80 software, so that the bins are fs/1000 apart in
both and narrowband lines that the software shows also appear in the
script's plot. A shorter segment (for example `--nperseg 256`) gives about
1000/256 ≈ 4 times as many segments from the same data, and so a smoother PSD
with a narrower confidence interval, but its bins are 4 times wider: a line
narrower than a bin is spread over the bin, so its peak level per hertz
falls and it may disappear into the noise.

Each plot shades a confidence interval around the PSD (95% by default,
`--confidence` to change it). For complex, circular Gaussian noise, the
periodogram of a single segment at each frequency is distributed as
S·χ²₂/2, so the mean of K independent segments is distributed as
S·χ²_ν/ν with ν = 2K degrees of freedom. Overlapping segments are
correlated, which reduces ν. Following [W67] and [PW93], the script
computes the equivalent degrees of freedom as

```
nu = 2 K^2 / sum_g [ K_g + 2 * sum_{m=1}^{K_g-1} (K_g - m) * rho(m)^2 ]
```

where K_g is the number of segments taken from signal g (one signal per
ping, or per ping and sector with `--beam-combine each`), K is their total,
and rho(m) = Σ w[n]·w[n + m·step] / Σ w[n]² is the correlation of the window
w with itself shifted by m segment steps (step = nperseg − noverlap). For a
Hann window with 50% overlap, ν ≈ 1.9·K. The interval is then

```
[ nu * S / chi2_nu(1 - a/2),  nu * S / chi2_nu(a/2) ],   a = 1 - confidence
```

Because the factors multiply S, the interval in dB is the same offset at
every frequency and in every unit. The script prints N, ν and the interval in
dB for each channel. The interval accounts only for the random error of the
spectral estimate. It assumes that the noise is stationary over the
segments averaged, and that different pings, and with
`--beam-combine each` different sectors, are independent. Noise that is
correlated between sectors makes the interval for `each` too narrow. The
interval does not include the uncertainty in the conversion to W/Hz or to
µPa/√Hz.

## CSV output

`--csv FILE` writes the values in the plot to a CSV file, one row per
channel and frequency. The columns are the channel name, the frequency in Hz,
the PSD and its lower and upper confidence limits in dB in the plotted unit,
the filter response as plotted (shifted to the PSD level; empty without
`--show-filter`), and, repeated on every row, the unit, the number of
segments averaged, ν, the confidence level, nperseg, noverlap, the window and
the beam combination. The noise summary values are not included.

## Received electric power (dB re 1 W/Hz)

[A24] defines the received power into a matched receiver load, summed over
all N_u transducer sectors, as (Eq. 13)

```
p = N_u * (|y| / (2*sqrt(2)))^2 * (|z_rx + z_td| / z_rx)^2 / z_td
```

where y is the complex sample averaged over the sectors (Eq. 8), z_rx is the
transceiver impedance and z_td is the transducer impedance. In [A24], y is
the pulse-compressed signal. This script does not pulse-compress; it
applies the same scale factor to the Welch PSD of the uncompressed
sector-mean samples. The result is the PSD, in W/Hz, of the electric power
delivered to a matched load within the receiver's filter bandwidth.
Integrating it over frequency recovers the time-domain mean of p computed
from the uncompressed samples.

z_rx is read from the file. If the file contains a broadband calibration
table for the channel (see below), z_td is taken from that table at each
frequency; otherwise it is 75 Ω, the default used by echopype.
`--z-transducer` sets a constant z_td that overrides both. With
`--beam-combine sum`, the factor is divided by N_u² relative to `mean`,
because the sum is N_u times the mean. With `--beam-combine each`, every
sector is treated as a separate receiver with N_u = 1.

## Acoustic level (dB re 1 µPa/√Hz)

The script writes levels with the traditional references: dB re 1 µPa/√Hz
for a spectral density and dB re 1 µPa for a power per spectral point. The
quantity computed is the mean-square pressure (per hertz, or per point), and
10·log10(p²/p_ref²) = 20·log10(p/p_ref), so these levels are numerically
equal to the same levels written with the mean-square references
dB re 1 µPa²/Hz and dB re 1 µPa².

[KM] states that the EK80 software compensates its PSD for the transducer
receive sensitivity. The file does not contain a receive sensitivity, so
the script derives one from the transducer gain. The derivation is this
project's own and is not given in [A24]. [LK16] (Eqs. 3–4) defines the axial
transducer gain as g0 = η·D0, the product of the electroacoustic efficiency
and the axial directivity factor. The single-target power budget in [A24]
(Eq. 19) contains the product p_tx·λ²·g²/(16π²). That product equals the
intensity incident on the target, p_tx·g/(4πr²), multiplied by an effective
receiving area A = g·λ²/(4π). A plane wave with mean-square pressure p_a²
therefore delivers a received power P = A·p_a²/(ρc), which gives

```
p_a^2 [Pa^2/Hz] = P [W/Hz] * 4*pi*rho*c / (g * lambda^2)
```

and multiplying by 10¹² converts Pa² to µPa².

The gain g comes from one of two sources:

* **Calibrated gain.** If the Transducer configuration XML contains a
  broadband calibration for the channel (FrequencyPar elements, which
  echopype stores as `gain` and `impedance_transducer` against
  `cal_frequency`), the script interpolates the gain g(f) at each frequency
  and uses λ(f) = c/f. The conversion then varies across the band. Outside
  the calibrated band, the gain at the nearest end of the table is used.
* **Nominal gain.** Otherwise, the script uses the gain g0 at the nominal
  frequency f_n (echopype variable `gain_correction`, taking the
  pulse-duration entry nearest to the recorded pulse duration) and assumes
  that the gain scales as g(f) = g0·(f/f_n)², as it would for a transducer of
  fixed effective area. Under that assumption, g·λ² = g0·(c/f_n)² is constant
  across the band, and the conversion reduces to a single offset in dB,
  which the script prints.

The script prints which source it used for each channel. The sound speed c
is the transducer sound speed recorded in the file (override with
`--sound-speed`), and the water density ρ defaults to 1026 kg/m³ (`--rho`).
The result is the on-axis plane-wave pressure that would produce the
measured power. For a noise field arriving from many directions, the true
pressure level differs because the beam pattern weights each direction.

The levels from this script are per hertz. The Diagnostics → Noise tab of
the current EK80 software reports levels that are per frequency bin, even
though it labels them dB re 1 µPa/√Hz; see
[Matching the EK80 Diagnostics → Noise tab](#matching-the-ek80-diagnostics--noise-tab---ek80-display).

## Noise summary values

[KM] describes the Diagnostics → Noise tab of the EK80 software (the manual
calls it the Noise page of the Diagnostics dialog box), which must be in
passive mode to show it. For LFM pulses, the tab plots the spectrum of the received
noise, estimated with Welch's method from the echogram range after the
transmit pulse, compensated for the transducer receive sensitivity and
bandwidth, and reported in dB re 1 µPa/√Hz. [KM] summarises the spectrum
with three values, which the script computes from its own Welch PSD as
follows by default:

* **Mean noise level.** [KM] defines it as "the average value of all data
  points in the noise plot". The script averages the PSD over the band
  described below. (With `--ek80-display` it averages over the whole
  spectrum instead.)
* **Estimated noise floor.** [KM] defines it as "a mean level calculated
  from the quietest 10% of samples in the noise plot". The script averages
  the quietest 10% of the PSD bins in the band.
* **CW band noise.** [KM] defines it as "the mean noise within the bandwidth
  of a 512 µs pulse around the transducer's nominal frequency". [KM] does not
  give that bandwidth; the script uses 1/(512 µs), or 1953 Hz, which can be
  changed with `--cw-noise-bandwidth`. The comparison with the EK80 software
  described below confirmed this bandwidth.

For an LFM pulse, the band is the transmit band recorded in the file. For a
CW pulse, the recorded start and stop frequencies are equal, so the band is
the nominal bandwidth of the transmitted pulse, from f − 1/(2τ) to
f + 1/(2τ), where f is the transmit frequency and τ is the pulse duration.
[KM] states that in CW mode the software reports a single noise value at the
operating frequency; the script reports all three values for CW pulses, and
they are close to each other because the bands are narrow.

The script takes all means in linear power and then converts them to dB.
[KM] does not say whether the software averages the plotted values in dB or
in linear power. Averaging in dB gives a lower value wherever the PSD varies
across the band, for example around tones; the size of the difference
depends on the spectrum. [KM] also states that the software averages the
spectrum over a calculation interval set by the user (200 pings in the
installation examined during development); the script averages over all
pings in the file. The 2024 version of the EK80 software, which was used to
view the example files, instead displays a "Noise Estimate" and a noise
spectrum in dB rel 1 W; the script does not reproduce those displays.

## Matching the EK80 Diagnostics → Noise tab (`--ek80-display`)

The noise spectra of the current EK80 software were obtained exactly
through its REST noise-spectrum subscription [KI] (NoiseDatagram in the
software's `sounder.proto`) for seven pings of each channel of a
passive-mode file, and compared with the script for the same pings and the
same 10 to 160 m range window (`analysis/ek80_rest_noise.py` and
`analysis/compare_rest.py`). The comparison showed the following:

* Each spectrum has 1000 points spread evenly over one sample-rate width,
  centred on the transmit band, the same alias window that the script uses.
  The points are therefore Δf = fs/1000 apart, which is the bin spacing of a
  1000-point FFT. Δf is neither the bandwidth of a point (with a Hann window,
  each FFT point responds to an equivalent noise bandwidth of 1.5·Δf) nor
  the total bandwidth (fs).
* The levels are power per spectral point, not power per hertz: they equal
  the script's per-hertz levels L_Hz plus 10·log10(Δf),

  ```
  L_EK80 = L_Hz + 10*log10(fs / 1000)
  ```

  which is a power spectrum whose points add up to the total mean power (the
  normalisation |X_k|²/N² of an unwindowed N-point FFT). The software
  nevertheless labels them dB re 1 µPa/√Hz. This correction reproduced the
  ES70-18CD spectrum, which uses the nominal gain, to within 0.1 dB, with no
  tilt across the band. For the ES200-7C, which uses a calibration table, a
  residual of +1.45 dB (software minus script) remained, rising by about
  1.6 dB across the band.
* Mean noise level is the linear mean over all 1000 points, including the
  points outside the transmit band. Estimated noise floor is the mean of the
  quietest 10% of the points within the transmit band. CW band noise is the
  linear mean over ±976.6 Hz, that is 1/(512 µs), around the nominal
  frequency. Computed in these ways from the software's own spectrum, all
  three reproduced the values that the software reported to within 0.1 dB.
* The software combines the four sectors by averaging their power spectra,
  not by averaging their complex samples. With the complex mean of Eq. 8 of
  [A24], the ES70-18CD differed by up to 6 dB between 66 and 73 kHz, where
  the noise was partly correlated between sectors; with the mean of the
  sector power spectra (`--beam-combine each`), the difference was the same
  across the whole band (+0.8 dB, spread 1.4 dB). For noise that is
  uncorrelated between sectors, the two methods give the same level.
* The software converts to pressure with the nominal gain, scaled as
  (f/f_n)², even for a channel that has a calibration table. For the
  ES200-7C, using the calibration table left a difference that varied by
  0.9 dB across the band, following the shape of the calibrated gain; using
  the nominal gain made it constant to within 0.3 dB.
* The software computes each spectrum from a single ping.

With all of these conventions applied, the software's levels were higher
than the script's by a constant +2.7 dB for the ES200-7C and +0.8 dB for the
ES70-18CD. The cause of these remaining differences has not been found.

The option `--ek80-display` applies these conventions. The 1000-sample
Welch segments, which give the software's frequency resolution of fs/1000,
are the default in any case. In addition, the option averages the power spectra of the
sectors (unless `--beam-combine` is given); it uses the nominal gain even
when a calibration table is present; it reports the spectrum and the noise
values as power per spectral point, L_Hz + 10·log10(fs/1000), in
dB re 1 µPa (or dB re 1 W); and it takes the Mean noise level over the whole
spectrum. It still averages over all pings in the file (or the first
`--n-windows` segments) rather than showing a single ping. These levels are not spectral densities and depend on the
sample rate, so they are useful only for comparison with the EK80 software.

## Other notes

* Split-beam transducers record one complex sample per sector, usually
  four. By default (`--beam-combine mean`), the complex samples are averaged
  over sectors before the PSD is computed, as in Eq. 8 of [A24]. With
  `--beam-combine each`, a PSD is computed for each sector and the PSDs are
  averaged.
* echopype pads every channel to the largest number of sectors in the file,
  so a 3-sector transducer recorded alongside a 4-sector one has a sector
  that is empty in every ping. The script drops such sectors.
* The channel mode is read from the ChannelMode attribute in the Parameter
  XML datagram. [KI] defines it on the Initial Parameter XML datagram page:
  0 indicates active mode and 1 indicates passive mode.

## References

Copies of [A24], [LK16] (both CC BY 4.0), [KM] and [KI] are in `docs/`;
`docs/README.md` lists what each document is used for.

* **[A24]** Andersen, L. N., Chu, D., Handegard, N. O., Heimvoll, H.,
  Korneliussen, R., Macaulay, G. J., Ona, E., Patel, R., and Pedersen, G.
  (2024). "Quantitative processing of broadband data as implemented in a
  scientific split-beam echosounder." *Methods in Ecology and Evolution*
  15(2), 317–328. doi:10.1111/2041-210X.14261
* **[LK16]** Lunde, P., and Korneliussen, R. J. (2016). "Power-budget
  equations and calibration factors for fish abundance estimation using
  scientific echo sounder and sonar systems." *Journal of Marine Science and
  Engineering* 4(3), 43. doi:10.3390/jmse4030043
* **[PW93]** Percival, D. B., and Walden, A. T. (1993). *Spectral Analysis
  for Physical Applications*. Cambridge University Press, §6.17.
* **[W67]** Welch, P. D. (1967). "The use of fast Fourier transform for the
  estimation of power spectra: a method based on time averaging over short,
  modified periodograms." *IEEE Transactions on Audio and Electroacoustics*
  15(2), 70–73. doi:10.1109/TAU.1967.1161901
* **[KM]** Kongsberg. *Simrad EK80 Reference Manual*, 395234/M, Diagnostics
  dialog box, Noise page.
  <https://www.kongsbergdiscovery.online/ek80/ref/ek80_ref_en_us.pdf>
* **[KI]** Kongsberg. *Simrad EK80 Interface Specifications*, 463229/F, raw
  file datagrams.
  <https://www.kongsbergdiscovery.online/ek80/interface_en/default.html>

## License

Copyright (c) 2026, Val E. Schmidt and the University of New Hampshire.
Released under the BSD 3-Clause License; see [`LICENSE`](LICENSE).
