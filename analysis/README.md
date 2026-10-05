# EK80 noise analysis

Exploratory scripts used to work out how the EK80 software computes its
Diagnostics > Noise display, using `data/DRIX08-D20260930-T145130.raw`
(passive mode, LFM, ES200-7C 160-260 kHz and ES70-18CD 55-90 kHz).

Run from the project root, e.g. `python analysis/spec_test.py`. They import
`ek80_psd` (installed with `pip install -e .`) and echopype's
`echopype.calibrate.ek80_complex` helpers.

| File | What it shows |
|---|---|
| `noise_test.py` / `noise_test.png` | ES200 PSD of the whole record vs. first 2000 samples vs. last 100k samples, with the WBT x PC filter response. The first ~200 samples (start-of-ping burst) are ~107 dB above the noise and dominate a whole-record PSD; the remaining noise follows the filter shape. |
| `ne_test.py` | Candidate averaging rules for the single-value "Noise Estimate" (dB rel 1 W), using pulse-compressed received power (Andersen et al. 2021, Eq. 23). |
| `spec_test.py` / `spec_test.png` | Reproduction of the EK80 noise spectrum (Andersen Eqs. 20-23 applied to noise segments) against points read off the EK80 screenshots (red x). |
| `psd_example.png` | Output of `ek80-psd --skip-pulse --show-filter` for the same file. |

## Findings (2026-10-05)

EK80 values for this file: Noise Estimate -144.8 dB rel 1 W (ES200),
-155.9 dB rel 1 W (ES70).

- **Spectrum: reproduced to within ~1 dB.** Pulse-compress the sector mean
  with the transmit replica, split the post-pulse record into segments of
  NDFT = length of the matched-filter autocorrelation (387 / 101 samples,
  ~0.49 kHz bins), DFT each, divide by the DFT of the normalised
  autocorrelation, convert to W with Eq. 23 (z_rx from file, z_td = 75 ohm),
  and average in linear power. Dividing by the transmit spectrum is why the
  EK80 curves rise at the band edges; the units are W per bin, not W/Hz.
- **Noise Estimate: ES70 reproduced exactly, ES200 not yet.** Mean of
  10*log10 of the per-sample pulse-compressed received power gives -155.89
  for ES70 (EK80 -155.9) but -147.2 for ES200 (EK80 -144.8). The linear mean
  gives -153.4 / -144.3. No single averaging rule tested fits both channels;
  more files (e.g. CW, or other pulse durations) are needed.

## References

- Andersen et al. (2021), "Quantitative processing of broadband data as
  implemented in a scientific splitbeam echosounder", arXiv:2104.07248.
- Simrad EK80 Reference Manual 395234, Diagnostics > Noise page:
  https://www.kongsbergdiscovery.online/ek80/ref/ek80_ref_en_us.pdf
- EK80 interface specification (raw datagrams):
  https://www.kongsbergdiscovery.online/ek80/interface_en/default.html
