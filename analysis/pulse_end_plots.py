"""
Illustrate ek80_psd.pulse_end_sample() on several EK80 files.

For each channel, the script averages the power |x|^2 of the complex samples
over pings and sectors, as pulse_end_sample() does before smoothing, and
plots it in dB against time from the start of the ping. The whole record is
drawn in grey and the samples that the PSD keeps (from the detected end of
the start-of-ping burst onwards) are drawn over it in orange. A dashed line
marks the detected end, and a dotted line marks the detection threshold
(the median power plus 10 dB). The left panel shows the start of the ping
and the right panel shows the whole record. One PNG is saved per file.
"""
import os
import sys

import echopype as ep
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, "/Users/vschmidt/gitsrc/ekPSD")
import ek80_psd as m  # noqa: E402

OUT = os.path.dirname(os.path.abspath(__file__))
E = "/Volumes/ASV_03/DRIX/Expeditions"
FILES = [
    ("passive, LFM 0.512 ms, WBT Tube",
     "/Users/vschmidt/gitsrc/ekPSD/data/DRIX08-D20260930-T145130.raw"),
    ("passive, LFM 4.096 ms",
     f"{E}/DX082401/drix08/02-raw/ek80/2024_Hawaii_Speed_Tests/DRIX08-D20240627-T103828.raw"),
    ("passive, CW 0.512 ms",
     f"{E}/NA136/DX082201/drix08/02-raw/ek80/DRIX08-D20220310-T010831.raw"),
    ("active, CW 1.024 ms",
     f"{E}/NA139/DX082202/drix08/02-raw/ek80/DRIX08-D20220507-T192438.raw"),
    ("active, LFM 2.048 / 8.192 ms",
     f"{E}/DX082401/drix08/02-raw/ek80/2024_Hawaii_LayerSurvey/DRIX08-D20240628-T060745.raw"),
    ("active, LFM 4.096 ms",
     f"{E}/DX082401/drix08/02-raw/ek80/2024_Hawaii_LayerSurvey/DRIX08-D20240628-T063103.raw"),
]

for label, path in FILES:
    ed = ep.open_raw(path, sonar_model="EK80")
    channels = []
    for ds in m.iter_beam_groups(ed):
        cplx = m.get_complex(ds)
        for ch in ds.channel.values:
            x = cplx.sel(channel=ch).transpose("ping_time", "beam", "range_sample").values
            dt = m.retrieve_scalar_per_channel_by_name(ds, "sample_interval", ch)
            tau = m.retrieve_scalar_per_channel_by_name(ds, "transmit_duration_nominal", ch)
            end = m.pulse_end_sample(x)
            # The same averaged power that pulse_end_sample() uses: mean over
            # pings and sectors, trailing NaN padding removed.
            p = np.abs(x) ** 2
            p = p.reshape(-1, p.shape[-1])
            p = p[:, np.any(np.isfinite(p), axis=0)]
            p = np.nanmean(p, axis=0)
            smooth = np.convolve(p, np.ones(16) / 16, mode="same")
            thresh_db = 10 * np.log10(np.median(smooth)) + 10
            channels.append((ch.split()[-1], p, end, dt, tau, thresh_db))
            print(f"{os.path.basename(path)} {ch.split()[-1]}: end at sample {end} "
                  f"= {end*dt*1e3:.2f} ms (pulse {tau*1e3:g} ms); "
                  f"{x.shape[0]} pings, {p.size} samples")

    fig, axes = plt.subplots(len(channels), 2, figsize=(12, 3.2 * len(channels)),
                             squeeze=False, gridspec_kw={"width_ratios": [1, 1.6]})
    for row, (name, p, end, dt, tau, thresh_db) in zip(axes, channels):
        t = np.arange(p.size) * dt * 1e3
        pdb = 10 * np.log10(p + np.finfo(float).tiny)
        zoom = max(4 * end, int(round(5 * tau / dt)), 200)
        for ax, n in ((row[0], min(zoom, p.size)), (row[1], p.size)):
            ax.plot(t[:n], pdb[:n], color="0.6", lw=0.8, label="all samples")
            ax.plot(t[end:n], pdb[end:n], color="tab:orange", lw=0.8,
                    label="kept for the PSD")
            ax.axvline(end * dt * 1e3, color="k", ls="--", lw=1,
                       label=f"detected end ({end*dt*1e3:.2f} ms)")
            ax.axhline(thresh_db, color="tab:blue", ls=":", lw=1,
                       label="threshold (median + 10 dB)")
            ax.grid(alpha=0.3)
        row[0].set_title(f"{name}: start of ping (pulse {tau*1e3:g} ms)", fontsize=9)
        row[1].set_title(f"{name}: whole record", fontsize=9)
        row[0].set_ylabel("power (dB re 1 unit$^2$)")
        row[0].legend(fontsize=7, loc="upper right")
    for ax in axes[-1]:
        ax.set_xlabel("time from start of ping (ms)")
    fig.suptitle(f"{label}\n{path}", fontsize=9)
    fig.tight_layout()
    out = os.path.join(OUT, "pulse_end_" + os.path.basename(path).replace(".raw", ".png"))
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print("saved", out)
