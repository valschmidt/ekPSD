import echopype as ep, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
import echopype.calibrate.ek80_complex as e
import ek80_psd as m
ed = ep.open_raw("data/DRIX08-D20260930-T145130.raw", sonar_model="EK80")
vend = ed["Vendor_specific"]; beam = ed["Sonar/Beam_group1"]
coeff = e.get_filter_coeff(vend)
tx, _ = e.get_transmit_signal(beam, coeff, "BB", vend["receiver_sampling_frequency"])
bs = beam["backscatter_r"] + 1j*beam["backscatter_i"]
pc = e.compress_pulse(backscatter=bs, chirp=tx) / e.get_norm_fac(chirp=tx)
K = (abs(10800.+75.)/10800.)**2/75./8
checks = {"ES200": [(180,-120),(230,-125.5),(211,-109),(235,-112),(161,-111),(259,-115)],
          "ES70":  [(65,-137.5),(58.5,-125),(78.5,-126),(55,-131),(90,-128),(73,-135)]}
fig, axes = plt.subplots(2,1,figsize=(9,7))
for ax, ch in zip(axes, beam.channel.values):
    key = "ES200" if "ES200" in ch else "ES70"
    ymf = np.asarray(tx[ch]); nmf = ymf.size
    auto = np.convolve(ymf, np.conj(ymf[::-1])) / np.linalg.norm(ymf)**2
    ndft = auto.size
    fs = 1/float(beam.sample_interval.sel(channel=ch)[0])
    fc = m.centre_frequency(beam, ch)
    f0=float(beam.transmit_frequency_start.sel(channel=ch)[0]); f1=float(beam.transmit_frequency_stop.sel(channel=ch)[0])
    fabs = m.absolute_frequency(np.fft.fftfreq(ndft, 1/fs), fc, fs)
    o = np.argsort(fabs); fabs = fabs[o]
    A = np.fft.fft(auto)[o]
    y = pc.sel(channel=ch).mean(dim="beam").transpose("ping_time","range_sample").values
    x = bs.sel(channel=ch).transpose("ping_time","beam","range_sample").values
    s0 = m.pulse_end_sample(x) + 2*nmf
    spec=[]
    for ping in y:
        v = ping[s0:]; v = v[np.isfinite(v) & (v != 0)]
        for k in range(0, v.size-ndft, ndft):
            spec.append(4*np.abs(np.fft.fft(v[k:k+ndft])[o]/A)**2*K)
    spec = np.array(spec)
    lin = 10*np.log10(spec.mean(0)); dbm = (10*np.log10(spec)).mean(0)
    band = (fabs>=f0)&(fabs<=f1)
    print(f"{ch}: NDFT {ndft}, bin {fs/ndft:.0f} Hz, {len(spec)} segments")
    for f,t in checks[key]:
        i = np.argmin(abs(fabs-f*1e3))
        print(f"   {f:6.1f} kHz  EK80~{t:7.1f}   lin-avg {lin[i]:7.1f}   dB-avg {dbm[i]:7.1f}")
    print(f"   band: mean(dB of lin-avg) {lin[band].mean():.1f}, lin mean {10*np.log10(spec.mean(0)[band].mean()):.1f}")
    ax.plot(fabs[band]/1e3, lin[band], label="Eq.23, linear avg"); ax.plot(fabs[band]/1e3, dbm[band], label="Eq.23, dB avg")
    for f,t in checks[key]: ax.plot(f,t,"rx")
    ax.set_title(ch); ax.grid(alpha=.3); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("analysis/spec_test.png", dpi=110)
