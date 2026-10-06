# References

This folder holds copies of the documents cited in `ek80_psd.py`,
`ek80_scan.py` and `analysis/`. The citation keys are those used in the
`ek80_psd.py` docstring.

| Key | File | Used for |
|---|---|---|
| [A24] | `Methods Ecol Evol - 2023 - Andersen - Quantitative processing of broadband data as implemented in a scientific split%E2%80%90beam.pdf` | Andersen et al. (2024), Methods in Ecology and Evolution 15(2), 317-328, doi:10.1111/2041-210X.14261. The receiver's filter and decimation stages (Eqs. 1-2), the transmit replica and pulse compression (Eqs. 3-7), the mean over sectors (Eq. 8), the received power into a matched load (Eq. 13), the target-strength power budget (Eq. 19) and the frequency-domain received power (Eqs. 21-24). All equation numbers in this project refer to this published version, not to the arXiv preprint (arXiv:2104.07248), whose numbering differs. |
| [LK16] | `JMSE - 2016 - Lunde - Power-Budget Equations and Calibration Factors.pdf` | Lunde and Korneliussen (2016), Journal of Marine Science and Engineering 4(3), 43, doi:10.3390/jmse4030043. The definition of the axial transducer gain as g0 = eta * D0 (Eqs. 3-4), used to derive the conversion from received power to acoustic pressure. |
| [KM] | `Kongsberg - EK80 Reference Manual 395234.pdf` | Simrad EK80 Reference Manual, 395234/M. The Diagnostics dialog box and its Noise page, including the definitions of Mean noise level, Estimated noise floor and CW band noise. |
| [KI] | `Kongsberg - EK80 Interface Specifications 463229.pdf` | Simrad EK80 Interface Specifications, 463229/F. The raw file datagrams, including the definition of ChannelMode on the Initial Parameter XML datagram page, and the noise spectrum subscription of the REST interface. |
