# References

This folder holds copies of the documents cited in `ek80_psd.py`,
`ek80_scan.py` and `analysis/`. The citation keys are those used in the
top-level `README.md`.

| Key | File | Used for |
|---|---|---|
| [A24] | `Methods Ecol Evol - 2023 - Andersen - Quantitative processing of broadband data as implemented in a scientific split%E2%80%90beam.pdf` | Andersen et al. (2024), Methods in Ecology and Evolution 15(2), 317-328, doi:10.1111/2041-210X.14261. The receiver's filter and decimation stages (Eqs. 1-2), the transmit replica and pulse compression (Eqs. 3-7), the mean over sectors (Eq. 8), the received power into a matched load (Eq. 13), the target-strength power budget (Eq. 19) and the frequency-domain received power (Eqs. 21-24). All equation numbers in this project refer to this published version, not to the arXiv preprint (arXiv:2104.07248), whose numbering differs. |
| [LK16] | `JMSE - 2016 - Lunde - Power-Budget Equations and Calibration Factors.pdf` | Lunde and Korneliussen (2016), Journal of Marine Science and Engineering 4(3), 43, doi:10.3390/jmse4030043. The definition of the axial transducer gain as g0 = eta * D0 (Eqs. 3-4), used to derive the conversion from received power to acoustic pressure. |
| [KM] | `Kongsberg - EK80 Reference Manual 395234.pdf` | Simrad EK80 Reference Manual, 395234/M. The Diagnostics dialog box and its Noise page, including the definitions of Mean noise level, Estimated noise floor and CW band noise. |
| [D17] | `ICES_report_WBT.pdf` | Demer, D. A., Andersen, L. N., Bassett, C., Berger, L., Chu, D., Condiotty, J., Cutter, G. R., et al. (2017). Evaluation of a wideband echosounder for fisheries and marine ecosystem science. ICES Cooperative Research Report No. 336, 69 pp., doi:10.17895/ices.pub.2318. The nominal receiver impedance of the commercial EK80 receiver (5400 ohm) and transducer impedance (75 ohm) (Section 1.2.4.6.1), the received-power equation in Section 1.2.4.2 (Eq. 6), and EK80 noise measurements in dB re 1 W (Section 2.4). |
| [D15] | `Demeretal_ICES_2015.pdf` | Demer, D. A., et al. (2015). Calibration of acoustic instruments. ICES Cooperative Research Report No. 326. Sphere calibration methods for the transducer gain. |
| — | `Andersenetal_arXivpreprint_2021.pdf` | The arXiv preprint (arXiv:2104.07248) of [A24]. Its equation numbers differ from those of the published version and are not used in this project. |
| [KI] | `Kongsberg - EK80 Interface Specifications 463229.pdf` | Simrad EK80 Interface Specifications, 463229/F. The raw file datagrams, including the definition of ChannelMode on the Initial Parameter XML datagram page, and the noise spectrum subscription of the REST interface. |

## Walkthrough

`ek80_psd_walkthrough.pdf` illustrates the processing of `ek80_psd.py` step
by step on one channel of a `.raw` file, with a plot of each intermediate
result, the equations used (with equation numbers from the references
above), and a description and example of every command-line option. It is
built by `make_walkthrough.py`, which needs pdflatex and the echopype
environment:

```sh
python docs/make_walkthrough.py                       # data/DRIX08-D20260930-T145130.raw
python docs/make_walkthrough.py other.raw --channel ES70
```

The help text of each option is read from `ek80_psd.build_parser()`; when an
option is added, the script stops until it is given an entry in
`OPTION_NOTES`.
