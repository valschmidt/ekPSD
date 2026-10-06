"""
Show where the power in each ES200 ping comes from, and compare the noise
spectrum with the response of the receiver filters.

The script uses the passive-mode example file. It averages the complex
samples over the four sectors, prints the mean power in 2000-sample blocks
along the ping, and computes three Welch PSDs: one of the whole record, one
of the first 2000 samples (which contain the start-of-ping burst) and one of
the last 100,000 samples (which contain only noise). It overlays the
combined power response of the two filter stages stored in the file (the
WBT and PC filters; Andersen et al. 2024, Eq. 1) and saves the figure as
analysis/noise_test.png.

The sample rate (187.5 kHz), the alias-window centre (210 kHz) and the
receiver sample rate (1.5 MHz) are fixed here to the values recorded in the
example file. Run the script from the project root.
"""
import echopype as ep, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import signal
ed = ep.open_raw("data/DRIX08-D20260930-T145130.raw", sonar_model="EK80")
ds = ed["Sonar/Beam_group1"]; v = ed["Vendor_specific"]
ch = [c for c in ds.channel.values if "ES200" in c][0]
fs, fc, fsr = 187500.0, 210000.0, 1.5e6
x = (ds.backscatter_r + 1j*ds.backscatter_i).sel(channel=ch).transpose("ping_time","beam","range_sample").values
# Average the complex samples over the sectors, giving shape (ping, sample).
x = x.mean(axis=1)

def absf(fbb):
    """Map frequencies of the decimated signal to the alias in [fc - fs/2, fc + fs/2)."""
    return fc - fs/2 + np.mod(fbb - fc + fs/2, fs)

# Print the mean power in blocks of 2000 samples to show where the burst and
# any echoes are.
blk = 2000
p = np.nanmean(np.abs(x)**2, axis=0)
nb = p.size//blk
pb = 10*np.log10(np.nanmean(p[:nb*blk].reshape(nb, blk), axis=1))
print("samples/ping", x.shape[1], "=", x.shape[1]/fs, "s")
print("block power dB (first 15 blocks of 2000):", np.round(pb[:15],1))
print("median block dB:", np.round(np.median(pb),1), " max:", np.round(pb.max(),1), "at block", pb.argmax())

def psd(seg):
    """Return the ping-averaged Welch PSD of seg, sorted by absolute frequency."""
    out=[]
    for row in seg:
        row=row[np.isfinite(row)]
        if row.size<256: continue
        f,pp=signal.welch(row,fs=fs,nperseg=256,return_onesided=False,detrend="constant")
        out.append(pp)
    f=absf(f); i=np.argsort(f); return f[i], np.mean(out,axis=0)[i]

f, P_all  = psd(x)
# The first 2000 samples contain the start-of-ping burst.
_, P_early = psd(x[:, :2000])
# The last 100,000 samples (about 0.53 s) of each ping contain only noise.
_, P_late  = psd(x[:, -100000:])

def resp(name, fsamp, fq):
    """Return the power response of one stored filter stage at frequencies fq."""
    h = (v[f"{name}_filter_r"].sel(channel=ch).values + 1j*v[f"{name}_filter_i"].sel(channel=ch).values)
    h = h[np.isfinite(h)]
    _, H = signal.freqz(h, worN=fq, fs=fsamp); return np.abs(H)**2
# The WBT filter runs at the receiver sample rate. The PC filter runs at fs,
# so it is evaluated at the aliased frequency f - fs; because the response is
# periodic in fs, this equals evaluating it at f.
H = resp("WBT", fsr, f) * resp("PC", fs, f - fs)
Hdb = 10*np.log10(H/H.max())

def band(P):
    """Return the mean PSD in dB inside (170-250 kHz) and outside (<150 or >275 kHz) the band."""
    m=(f>170e3)&(f<250e3); o=(f<150e3)|(f>275e3)
    return 10*np.log10(P[m].mean()), 10*np.log10(P[o].mean())
for n,P in (("all",P_all),("early 2000",P_early),("late 100k",P_late)):
    ib,ob=band(P); print(f"{n:11s} in-band {ib:6.1f} dB  out-band {ob:6.1f} dB  diff {ib-ob:5.1f}")
fl = 10*np.log10(P_late)
print("late PSD minus filter shape: in-band std", np.round(np.std((fl-Hdb)[(f>170e3)&(f<250e3)]),2), "dB")

fig,ax=plt.subplots(figsize=(10,5))
for n,P in (("all samples",P_all),("first 2000 samples",P_early),("last 100k samples",P_late)):
    ax.plot(f/1e3,10*np.log10(P),lw=1,label=n)
# Shift the filter response to the mean noise PSD between 200 and 220 kHz.
ref=10*np.log10(P_late)[(f>200e3)&(f<220e3)].mean()
ax.plot(f/1e3,Hdb+ref,"k--",lw=1.2,label="WBT×PC filter |H|² (scaled)")
ax.set_ylim(ref-60, None)
ax.set_xlabel("Frequency (kHz, alias-corrected)"); ax.set_ylabel("PSD (dB, uncal.)")
ax.set_title(ch); ax.grid(alpha=.3); ax.legend(fontsize=8); fig.tight_layout()
fig.savefig("analysis/noise_test.png",dpi=130)
