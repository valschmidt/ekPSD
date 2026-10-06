"""
Test candidate definitions of the EK80 single-value "Noise Estimate"
against the values that the EK80 software displayed for the example file
(-144.8 dB rel 1 W for the ES200 and -155.9 dB rel 1 W for the ES70).

Following Andersen et al. (2024), the script pulse-compresses each sector
with the filtered transmit replica, normalised by the squared l2-norm of
the replica (Eq. 7), using echopype's implementation. It averages the
compressed complex samples over the sectors (Eq. 8) and converts each sample
to received power into a matched load (Eq. 13), with z_rx = 10800 ohm (from
the file) and z_td = 75 ohm (the echopype default). It excludes the
start-of-ping burst plus two replica lengths, so that the compression does
not spread the burst into the samples used. It then prints the power
averaged in several ways: the linear mean, the median, the mean of the
per-sample power in dB, the incoherent sum over sectors, and the mean in dB
of power first averaged over blocks of fixed duration.

Run the script from the project root.
"""
import echopype as ep, numpy as np
import echopype.calibrate.ek80_complex as e
import ek80_psd as m
ed = ep.open_raw("data/DRIX08-D20260930-T145130.raw", sonar_model="EK80")
vend = ed["Vendor_specific"]; beam = ed["Sonar/Beam_group1"]
coeff = e.get_filter_coeff(vend)
# Build the filtered and decimated transmit replica for each channel
# (Andersen et al. 2024, Eqs. 3-4).
tx, _ = e.get_transmit_signal(beam, coeff, "BB", vend["receiver_sampling_frequency"])
bs = beam["backscatter_r"] + 1j*beam["backscatter_i"]
# Pulse-compress each sector and normalise by ||y_mf||^2 (Eq. 7).
pc = e.compress_pulse(backscatter=bs, chirp=tx) / e.get_norm_fac(chirp=tx)
# Impedance factor of Eq. 13, including the 1/(2*sqrt(2))^2 = 1/8 term,
# with z_rx = 10800 ohm and z_td = 75 ohm.
K = (abs(10800.+75.)/10800.)**2/75./8
target = {"ES200": -144.8, "ES70": -155.9}
for ch in beam.channel.values:
    key = "ES200" if "ES200" in ch else "ES70"
    fs = 1/float(beam.sample_interval.sel(channel=ch)[0])
    nmf = len(tx[ch])
    x = bs.sel(channel=ch).transpose("ping_time","beam","range_sample").values
    s0 = m.pulse_end_sample(x) + 2*nmf
    # Average the compressed samples over the sectors (Eq. 8) and convert to
    # power with N_u = 4 (Eq. 13).
    y = pc.sel(channel=ch).mean(dim="beam").transpose("ping_time","range_sample").values[:, s0:]
    p = 4*np.abs(y)**2*K
    # Exact zeros occur in the padded part of the shorter ES70 pings; treat
    # them as missing so that they do not produce -inf in dB.
    p = np.where(p > 0, p, np.nan)
    print("   zero/NaN samples:", np.sum(~np.isfinite(p)), "of", p.size)
    # For comparison, square each sector before averaging (incoherent sum).
    ys = pc.sel(channel=ch).transpose("ping_time","beam","range_sample").values[:, :, s0:]
    p_inc = np.nanmean(np.abs(ys)**2, axis=1)*K
    print(f"{ch}  target {target[key]}  (fs {fs/1e3:g} kHz)")
    print(f"   lin mean                {10*np.log10(np.nanmean(p)):7.2f}")
    print(f"   median                  {10*np.log10(np.nanmedian(p)):7.2f}")
    print(f"   mean of dB (per sample) {np.nanmean(10*np.log10(p)):7.2f}")
    print(f"   incoherent sector sum   {10*np.log10(np.nanmean(p_inc)):7.2f}")
    # Average the power over blocks of duration T before converting to dB.
    for T in (10e-6, 20e-6, 50e-6, 100e-6, 256e-6, 512e-6, 1e-3):
        n = max(1, int(round(T*fs)))
        rows=[]
        for r in p:
            r = r[np.isfinite(r)]; k = r.size//n
            rows.append(r[:k*n].reshape(k, n).mean(axis=1))
        b = np.concatenate(rows)
        print(f"   mean of dB, {T*1e6:5.0f} us blocks (n={n:3d}) {np.mean(10*np.log10(b)):7.2f}")
