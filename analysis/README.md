# EK80 noise analysis

This folder contains the exploratory scripts that were used to work out how
the EK80 software computes the noise spectrum and the single-value "Noise
Estimate" shown in its Diagnostics dialog box. All of them use the full
recording `data/DRIX08-D20260930-T145130.raw` (9 pings, 86 MB), which is not
in the repository; `data/DRIX08-D20260930-T145130-excerpt.raw` is an excerpt of it. In that file, both channels were
recorded in passive mode with LFM pulses: an ES200-7C sweeping 160 to
260 kHz and an ES70-18CD sweeping 55 to 90 kHz.

Run the scripts from the project root, for example with
`python analysis/spec_test.py`. They import `ekPSD`, which is installed
by `pip install -e .`, and the helper functions in echopype's
`echopype.calibrate.ek80_complex` module. Equation numbers below refer to
the published version of Andersen et al. (2024), listed under References.

| File | Contents |
|---|---|
| `noise_test.py`, `noise_test.png` | This script compares three Welch PSDs of the ES200 sector-mean samples: one of the whole record, one of the first 2000 samples and one of the last 100,000 samples. The first roughly 200 samples of every ping contain a burst that is about 107 dB above the rest of the record, and this burst dominates the PSD of the whole record. The PSD of the last 100,000 samples is noise, and its shape matches the combined power response of the two receiver filter stages stored in the file. |
| `ne_test.py` | This script tests several ways of averaging the pulse-compressed received power (Eqs. 7, 8 and 13) against the single-value Noise Estimate that the EK80 software displayed. |
| `spec_test.py`, `spec_test.png` | This script reproduces the EK80 noise spectrum by applying Eqs. 21 to 24 to segments of noise. The red crosses in the figure are values read by eye from screenshots of the EK80 display. |
| `psd_example.png` | This is the output of `ekPSD --skip-pulse --show-filter` for the example file. |
| `pulse_end_plots.py`, `pulse_end_DRIX08-*.png` | This script illustrates `ekPSD.pulse_end_sample()` on six files, which cover passive and active pings, CW and LFM pulses and pulse durations from 0.512 to 8.192 ms. For each channel, it plots the power averaged over pings and sectors against time from the start of the ping, with the samples that the PSD keeps drawn in orange over the full record in grey. In the passive files, the detected end falls just after the start-of-ping burst drops to the noise floor. In the active files, it falls partway down the decaying reverberation, so the samples kept still contain reverberation 10 to 15 dB above the noise floor. Five of the files are on `/Volumes/ASV_03`, which must be mounted. |

## Current EK80 software: Diagnostics → Noise tab reproduced through the REST interface (2026-10-06)

The current EK80 software publishes its noise spectra through its REST
data-subscription interface (EK80 Interface Specifications 463229/F,
"Getting familiar with REST API"). Each spectrum arrives as a
NoiseDatagram, defined in `sounder.proto`, which is copied from
`C:\ProgramData\Kongsberg\EK80\REST API\` on the EK80 computer to
`../docs/sounder.proto`. These files were used:

| File | Contents |
|---|---|
| `ek80_rest_noise.py` | This script creates a noise-spectrum subscription for each channel, a ZeroMQ communication endpoint and the links between them, receives the NoiseDatagram messages, saves them to a JSON-lines file, and deletes the subscriptions and the endpoint when it ends. It needs the EK80 software in Replay or Normal mode, with Enable Web Api, Remote Control and Data Subscription set to Client PC on LAN on the Web API Configuration page of the Installation dialog box, and the playback running when the subscriptions are created. |
| `ek80proto/` | `sounder.proto` converted to UTF-8 and `sounder_pb2.py` generated from it with `protoc --python_out=. sounder.proto`. |
| `rest_noise_DRIX08-D20240628-T011251.jsonl` | The datagrams received for seven pings of each channel of `DRIX08-D20240628-T011251.raw` (ES200-7C and ES70-18CD, passive, LFM 4.096 ms), with a range window of 10 to 160 m. |
| `compare_rest.py`, `rest_compare.png` | This script compares the received spectra with `ekPSD` for the same pings and the same samples, and plots three spectra for each channel: the software's spectrum; the script's PSD per hertz, L_Hz, computed with the software's processing as far as it is known (1000-sample Hann segments, the mean of the sector power spectra and the nominal gain); and the same PSD converted to power per spectral point, L_EK80 = L_Hz + 10*log10(fs/1000), where fs/1000 is the spacing of the software's 1000 spectral points. The two script curves differ only by that correction. |

The comparison showed that the Diagnostics → Noise tab differs from a per-hertz PSD in
four ways, all of which `ekPSD.py --ek80-display` now applies:

1. Each spectrum has 1000 points over one sample-rate width, so the points
   are Delta_f = fs/1000 apart, and its levels are power per spectral point
   (dB re 1 uPa), not power per hertz, although the page labels them
   dB re 1 uPa/sqrt(Hz). The levels equal the per-hertz levels plus
   10*log10(fs/1000), which accounts for differences of
   +24.0 dB (ES200-7C, fs = 250 kHz) and +16.7 dB (ES70-18CD,
   fs = 46.875 kHz), which is why the offsets seen in screenshots depended
   on the transducer.
2. The four sectors are combined by averaging their power spectra, not by
   averaging their complex samples ([A24] Eq. 8). With the complex mean,
   the ES70-18CD differed by up to 6 dB between 66 and 73 kHz, where the
   noise was partly correlated between sectors.
3. The conversion to pressure uses the nominal gain with the (f/f_n)^2
   scaling, even for the ES200-7C, which has a calibration table. With the
   calibration table, the difference varied by 0.9 dB across the band; with
   the nominal gain, it was constant to within 0.3 dB.
4. Mean noise level is the linear mean over all 1000 points, Estimated noise
   floor is the mean of the quietest 10% of the points in the transmit band,
   and CW band noise is the linear mean over +-976.6 Hz around the nominal
   frequency. These definitions reproduce the software's three values from
   its own spectrum to within 0.1 dB.

With these conventions, the software's levels exceed the script's by a
constant +2.7 dB for the ES200-7C and +0.8 dB for the ES70-18CD, across the
whole spectrum and from ping to ping. The cause of these remaining
differences has not been found. The software also computes each spectrum
from a single ping, whereas `ekPSD.py` averages over all pings.

The sections below describe the earlier analysis of the 2024 version of the
EK80 software, which displayed a different noise spectrum and a "Noise
Estimate" in dB rel 1 W.

## Findings for the 2024 software (2026-10-05)

For the example file, the EK80 software displayed a Noise Estimate of
-144.8 dB rel 1 W for the ES200 and -155.9 dB rel 1 W for the ES70.

### Noise spectrum: reproduced to within about 1 dB

The spectrum was reproduced with the following steps:

1. Pulse-compress the complex samples of each sector with the filtered
   transmit replica, normalised by the squared l2-norm of the replica
   (Eq. 7).
2. Average the compressed complex samples over the sectors (Eq. 8).
   Because pulse compression is a linear operation, this gives the same
   result as compressing the sector mean.
3. Divide the record after the start-of-ping burst into consecutive
   segments. Each segment has length NDFT, equal to the length of the
   normalised autocorrelation of the replica (Eq. 5). NDFT is 387 samples
   for the ES200 and 101 samples for the ES70, which gives frequency bins of
   about 0.49 kHz.
4. Compute the DFT of each segment (Eq. 21) and divide it by the DFT of the
   autocorrelation (Eqs. 22 and 23). Eq. 22 uses a reduced autocorrelation
   for single targets; for noise, the full autocorrelation was used, which
   is an assumption.
5. Convert the result to received power into a matched load (Eq. 24), using
   z_rx = 10800 ohm from the file and z_td = 75 ohm (the echopype default),
   and average the segment spectra in linear power.

The reproduced ES70 spectrum agrees with the screenshot to within about
1 dB at the six points compared, which include the tones near 58.5 and
78.5 kHz and both band edges. The ES200 spectrum reproduces the shape and
level of the floor and the positions of the tones near 211, 218, 228 and
235 kHz. Averaging in dB instead of linear power gives a spectrum about
2.5 dB lower, which does not match.

Two features of the EK80 display follow from this method. First, the
curves rise towards both band edges because the noise spectrum is divided
by the spectrum of the transmit signal, which falls off at the edges; the
Welch PSD of the uncompressed noise is flat there. Second, the units are
power per DFT bin (dB rel 1 W), not power per hertz, so the level of the
curve depends on NDFT.

### Noise Estimate: reproduced for the ES70 only

| Method | ES200 | ES70 |
|---|---|---|
| EK80 display | -144.8 | -155.9 |
| Mean of the per-sample received power in dB | -147.2 | -155.89 |
| Linear mean of the received power | -144.3 | -153.4 |

All values are in dB rel 1 W. The received power is computed from the
pulse-compressed sector mean (Eqs. 7, 8 and 13), excluding the start-of-ping
burst. For the ES70, the mean of the per-sample power in dB reproduces the
EK80 value. For the ES200, the same method is 2.4 dB too low. Averaging the
power over blocks of about 256 us before converting to dB matches the ES200,
but the same block length does not match the ES70. None of the averaging
methods tested fits both channels. More example files, such as a CW
recording or the ES200 with a different pulse duration, are needed to
resolve the difference.

## References

- Andersen, L. N., Chu, D., Handegard, N. O., Heimvoll, H., Korneliussen, R.,
  Macaulay, G. J., Ona, E., Patel, R., and Pedersen, G. (2024). "Quantitative
  processing of broadband data as implemented in a scientific split-beam
  echosounder." Methods in Ecology and Evolution 15(2), 317-328.
  doi:10.1111/2041-210X.14261. A copy is in ../docs/.
- Kongsberg. Simrad EK80 Reference Manual, 395234/M, Diagnostics dialog box,
  Noise page. https://www.kongsbergdiscovery.online/ek80/ref/ek80_ref_en_us.pdf
- Kongsberg. EK80 interface specification, raw file datagrams.
  https://www.kongsbergdiscovery.online/ek80/interface_en/default.html
