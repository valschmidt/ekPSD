"""
Apply the spectrum reproduction of spec_test.py to several files and plot
one panel per channel, so that the result can be compared with screenshots
of the EK80 Diagnostics noise display.

The method is the one described in spec_test.py and analysis/README.md: for
each channel, pulse-compress each sector (Andersen et al. 2024, Eq. 7),
average over sectors (Eq. 8), divide the post-burst record into segments of
NDFT samples equal to the length of the replica's normalised
autocorrelation (Eq. 5), compute each segment's DFT (Eq. 21), divide by the
DFT of the autocorrelation (Eqs. 22-23), convert to received power with
z_td = 75 ohm (Eq. 24), and average the segment spectra in linear power.
The script prints the median level over the transmit band and saves
analysis/spec_multi.png.

Usage (from the project root):
    python analysis/spec_multi.py FILE [FILE ...]
"""
import os
import sys

import echopype as ep
import echopype.calibrate.ek80_complex as e
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import ek80_psd as m  # noqa: E402

Z_TD = 75.0
panels = []
for path in sys.argv[1:]:
    ed = ep.open_raw(path, sonar_model="EK80")
    vend = ed["Vendor_specific"]
    coeff = e.get_filter_coeff(vend)
    for beam in m.iter_beam_groups(ed):
        types = set(np.asarray(beam["transmit_type"].values).astype(str).ravel())
        if types <= {"CW", "nan"}:
            print(f"{os.path.basename(path)}: CW group skipped")
            continue
        tx, _ = e.get_transmit_signal(beam, coeff, "BB",
                                      vend["receiver_sampling_frequency"])
        bs = beam["backscatter_r"] + 1j * beam["backscatter_i"]
        pc = e.compress_pulse(backscatter=bs, chirp=tx) / e.get_norm_fac(chirp=tx)
        for ch in beam.channel.values:
            z_rx = m.retrieve_scalar_per_channel_by_name(vend, "impedance_transceiver", ch)
            k = (abs(z_rx + Z_TD) / z_rx) ** 2 / Z_TD / 8
            ymf = np.asarray(tx[ch])
            # Normalised autocorrelation of the replica (Eq. 5).
            auto = np.convolve(ymf, np.conj(ymf[::-1])) / np.linalg.norm(ymf) ** 2
            ndft = auto.size
            fs = 1 / m.retrieve_scalar_per_channel_by_name(beam, "sample_interval", ch)
            fc = m.centre_frequency(beam, ch)
            f0 = m.retrieve_scalar_per_channel_by_name(beam, "transmit_frequency_start", ch)
            f1 = m.retrieve_scalar_per_channel_by_name(beam, "transmit_frequency_stop", ch)
            fabs = m.absolute_frequency(np.fft.fftfreq(ndft, 1 / fs), fc, fs)
            o = np.argsort(fabs)
            fabs = fabs[o]
            A = np.fft.fft(auto)[o]
            x = bs.sel(channel=ch).transpose("ping_time", "beam", "range_sample")
            n_u = x.sizes["beam"]
            s0 = m.pulse_end_sample(x.values) + 2 * ymf.size
            y = pc.sel(channel=ch).mean(dim="beam").transpose(
                "ping_time", "range_sample").values
            spec = []
            for ping in y:
                v = ping[s0:]
                v = v[np.isfinite(v) & (v != 0)]
                for i in range(0, v.size - ndft, ndft):
                    # Normalised DFT (Eqs. 21-23) converted to power (Eq. 24).
                    spec.append(n_u * np.abs(np.fft.fft(v[i:i + ndft])[o] / A) ** 2 * k)
            lin = 10 * np.log10(np.mean(spec, axis=0))
            band = (fabs >= f0) & (fabs <= f1)
            tau = m.retrieve_scalar_per_channel_by_name(beam, "transmit_duration_nominal", ch)
            label = f"{os.path.basename(path)[7:-4]} {ch.split()[-1]} {tau*1e3:g} ms"
            print(f"{label}: NDFT {ndft}, bin {fs/ndft:.0f} Hz, {len(spec)} segments, "
                  f"in-band median {np.median(lin[band]):.1f} dB rel 1 W")
            panels.append((label, fabs[band] / 1e3, lin[band]))

fig, axes = plt.subplots(len(panels), 1, figsize=(8, 2.6 * len(panels)), squeeze=False)
for ax, (label, f, s) in zip(axes[:, 0], panels):
    ax.plot(f, s, lw=0.8)
    ax.set_title(label, fontsize=9)
    ax.set_ylabel("dB rel 1 W")
    ax.grid(alpha=0.3)
axes[-1, 0].set_xlabel("Frequency (kHz)")
fig.tight_layout()
fig.savefig("analysis/spec_multi.png", dpi=110)
