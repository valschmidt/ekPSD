import echopype as ep, numpy as np
import echopype.calibrate.ek80_complex as e
import ek80_psd as m
ed = ep.open_raw("data/DRIX08-D20260930-T145130.raw", sonar_model="EK80")
vend = ed["Vendor_specific"]; beam = ed["Sonar/Beam_group1"]
coeff = e.get_filter_coeff(vend)
tx, _ = e.get_transmit_signal(beam, coeff, "BB", vend["receiver_sampling_frequency"])
bs = beam["backscatter_r"] + 1j*beam["backscatter_i"]
pc = e.compress_pulse(backscatter=bs, chirp=tx) / e.get_norm_fac(chirp=tx)
K = (abs(10800.+75.)/10800.)**2/75./8
target = {"ES200": -144.8, "ES70": -155.9}
for ch in beam.channel.values:
    key = "ES200" if "ES200" in ch else "ES70"
    fs = 1/float(beam.sample_interval.sel(channel=ch)[0])
    nmf = len(tx[ch])
    x = bs.sel(channel=ch).transpose("ping_time","beam","range_sample").values
    s0 = m.pulse_end_sample(x) + 2*nmf
    y = pc.sel(channel=ch).mean(dim="beam").transpose("ping_time","range_sample").values[:, s0:]
    p = 4*np.abs(y)**2*K
    p = np.where(p > 0, p, np.nan)
    print("   zero/NaN samples:", np.sum(~np.isfinite(p)), "of", p.size)
    # also per-sector-incoherent power for comparison
    ys = pc.sel(channel=ch).transpose("ping_time","beam","range_sample").values[:, :, s0:]
    p_inc = np.nanmean(np.abs(ys)**2, axis=1)*K
    print(f"{ch}  target {target[key]}  (fs {fs/1e3:g} kHz)")
    print(f"   lin mean                {10*np.log10(np.nanmean(p)):7.2f}")
    print(f"   median                  {10*np.log10(np.nanmedian(p)):7.2f}")
    print(f"   mean of dB (per sample) {np.nanmean(10*np.log10(p)):7.2f}")
    print(f"   incoherent sector sum   {10*np.log10(np.nanmean(p_inc)):7.2f}")
    for T in (10e-6, 20e-6, 50e-6, 100e-6, 256e-6, 512e-6, 1e-3):
        n = max(1, int(round(T*fs)))
        rows=[]
        for r in p:
            r = r[np.isfinite(r)]; k = r.size//n
            rows.append(r[:k*n].reshape(k, n).mean(axis=1))
        b = np.concatenate(rows)
        print(f"   mean of dB, {T*1e6:5.0f} us blocks (n={n:3d}) {np.mean(10*np.log10(b)):7.2f}")
