import echopype as ep, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import signal
ed = ep.open_raw("data/DRIX08-D20260930-T145130.raw", sonar_model="EK80")
ds = ed["Sonar/Beam_group1"]; v = ed["Vendor_specific"]
ch = [c for c in ds.channel.values if "ES200" in c][0]
fs, fc, fsr = 187500.0, 210000.0, 1.5e6
x = (ds.backscatter_r + 1j*ds.backscatter_i).sel(channel=ch).transpose("ping_time","beam","range_sample").values
x = x.mean(axis=1)  # coherent sector mean -> (ping, sample)

def absf(fbb): return fc - fs/2 + np.mod(fbb - fc + fs/2, fs)

# power vs range (block means), to locate pulse/echoes
blk = 2000
p = np.nanmean(np.abs(x)**2, axis=0)
nb = p.size//blk
pb = 10*np.log10(np.nanmean(p[:nb*blk].reshape(nb, blk), axis=1))
print("samples/ping", x.shape[1], "=", x.shape[1]/fs, "s")
print("block power dB (first 15 blocks of 2000):", np.round(pb[:15],1))
print("median block dB:", np.round(np.median(pb),1), " max:", np.round(pb.max(),1), "at block", pb.argmax())

def psd(seg):
    out=[]
    for row in seg:
        row=row[np.isfinite(row)]
        if row.size<256: continue
        f,pp=signal.welch(row,fs=fs,nperseg=256,return_onesided=False,detrend="constant")
        out.append(pp)
    f=absf(f); i=np.argsort(f); return f[i], np.mean(out,axis=0)[i]

f, P_all  = psd(x)
_, P_early = psd(x[:, :2000])            # transmit + near field
_, P_late  = psd(x[:, -100000:])          # last ~0.53 s of each ping

# combined filter response at absolute frequency
def resp(name, fsamp, fq):
    h = (v[f"{name}_filter_r"].sel(channel=ch).values + 1j*v[f"{name}_filter_i"].sel(channel=ch).values)
    h = h[np.isfinite(h)]
    _, H = signal.freqz(h, worN=fq, fs=fsamp); return np.abs(H)**2
H = resp("WBT", fsr, f) * resp("PC", fs, f - fs)   # PC sees aliased baseband freq
Hdb = 10*np.log10(H/H.max())

def band(P): 
    m=(f>170e3)&(f<250e3); o=(f<150e3)|(f>275e3)
    return 10*np.log10(P[m].mean()), 10*np.log10(P[o].mean())
for n,P in (("all",P_all),("early 2000",P_early),("late 100k",P_late)):
    ib,ob=band(P); print(f"{n:11s} in-band {ib:6.1f} dB  out-band {ob:6.1f} dB  diff {ib-ob:5.1f}")
fl = 10*np.log10(P_late); 
print("late PSD minus filter shape: in-band std", np.round(np.std((fl-Hdb)[(f>170e3)&(f<250e3)]),2), "dB")

fig,ax=plt.subplots(figsize=(10,5))
for n,P in (("all samples",P_all),("first 2000 samples",P_early),("last 100k samples",P_late)):
    ax.plot(f/1e3,10*np.log10(P),lw=1,label=n)
ref=10*np.log10(P_late)[(f>200e3)&(f<220e3)].mean()
ax.plot(f/1e3,Hdb+ref,"k--",lw=1.2,label="WBT×PC filter |H|² (scaled)")
ax.set_ylim(ref-60, None)
ax.set_xlabel("Frequency (kHz, alias-corrected)"); ax.set_ylabel("PSD (dB, uncal.)")
ax.set_title(ch); ax.grid(alpha=.3); ax.legend(fontsize=8); fig.tight_layout()
fig.savefig("analysis/noise_test.png",dpi=130)
