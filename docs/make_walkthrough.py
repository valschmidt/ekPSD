#!/usr/bin/env python3
"""
Build docs/ekPSD_walkthrough.pdf, a step-by-step illustration of how
ekPSD computes the power spectral density of an EK80 .raw file.

The script runs each processing step of ekPSD.py on one channel of a
.raw file, plots the intermediate result, and typesets the plots with a
short description of each step and a reference for every command-line
option. The text is written as LaTeX and compiled with pdflatex, which must
be on the PATH; the numbers quoted in the text are computed from the file.

Usage (from the repository root):
    python docs/make_walkthrough.py
    python docs/make_walkthrough.py data/other.raw --channel ES200
    python docs/make_walkthrough.py --keep-build build/walkthrough

Copyright (c) 2026, Val E. Schmidt and the University of New Hampshire.
BSD 3-Clause License; see LICENSE.
"""

import argparse
import contextlib
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import ekPSD as k  # noqa: E402

DEFAULT_RAW = os.path.join(ROOT, "data", "DRIX08-D20260930-T145130-excerpt.raw")
DEFAULT_PDF = os.path.join(HERE, "ekPSD_walkthrough.pdf")
NPERSEG = k.EK80_POINTS   # the default of --nperseg
NPERSEG_SHORT = 256      # a shorter segment, for comparison
TINY = np.finfo(float).tiny

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3,
                     "figure.dpi": 150, "savefig.bbox": "tight"})


def db(x):
    return 10 * np.log10(np.asarray(x) + TINY)


def tex_escape(s):
    """Escape plain text (such as argparse help) for LaTeX."""
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
           "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
           "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
           "-": "-{}", "<": r"\textless{}", ">": r"\textgreater{}"}
    return "".join(rep.get(c, c) for c in s)


def fill(template, **kw):
    """Substitute <<name>> placeholders in a LaTeX template."""
    for key, val in kw.items():
        template = template.replace(f"<<{key}>>", str(val))
    if "<<" in template:
        raise ValueError("unfilled placeholder in: " + template[:200])
    return template


# --------------------------------------------------------------------------- #
# Data
# --------------------------------------------------------------------------- #
def load_channel(path, want):
    """Read the file and return the values of one channel, as main() does."""
    import echopype as ep
    with contextlib.redirect_stdout(io.StringIO()):
        ed = ep.open_raw(path, sonar_model="EK80")
    vend = ed["Vendor_specific"]
    channels = []
    for ds in k.iter_beam_groups(ed):
        try:
            cplx_da = k.get_complex(ds)
        except ValueError:
            continue
        for ch in ds["channel"].values:
            channels.append(str(ch))
            if want is not None and want not in str(ch):
                continue
            da = cplx_da.sel(channel=ch)
            order = ["ping_time"] + (["beam"] if "beam" in da.dims else []) \
                + ["range_sample"]
            cplx = da.transpose(*order).values
            if cplx.ndim == 2:
                cplx = cplx[:, None, :]
            present = np.isfinite(cplx).any(axis=(0, 2))
            n_padded = int((~present).sum())
            cplx = cplx[:, present, :]
            fs = 1.0 / k.retrieve_scalar_per_channel_by_name(
                ds, "sample_interval", ch)
            return dict(
                ed=ed, ds=ds, vend=vend, ch=ch, name=str(ch), cplx=cplx,
                n_padded=n_padded, fs=fs,
                fc=k.centre_frequency(ds, ch) or 0.0,
                f_nom=k.retrieve_scalar_per_channel_by_name(
                    ds, "frequency_nominal", ch),
                settings=k.settings_summary(ds, ch),
                band=k.summary_band(ds, ch),
                cal=k.calibration_table(vend, ch),
                gain=k.nominal_gain_db(vend, ds, ch),
                z_rx=k.retrieve_scalar_per_channel_by_name(
                    vend, "impedance_transceiver", ch),
                c=k.sound_speed(ed))
    sys.exit(f"No channel matching {want!r}; channels: {channels}")


def absolute(d, freq, psd):
    """Map baseband frequencies to absolute ones and sort (Step 7)."""
    f = k.absolute_frequency(freq, d["fc"], d["fs"])
    o = np.argsort(f)
    return f[o], psd[..., o]


# --------------------------------------------------------------------------- #
# Figures
# --------------------------------------------------------------------------- #
class Figures:
    def __init__(self, outdir):
        self.outdir = outdir

    def save(self, fig, name):
        fig.savefig(os.path.join(self.outdir, name + ".pdf"))
        plt.close(fig)
        return name + ".pdf"


def fig_flow(F):
    """The processing chain as a flow diagram, for the first page."""
    from matplotlib.patches import FancyBboxPatch
    fig, ax = plt.subplots(figsize=(7.2, 5.5))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    H = 0.07

    def box(x, y, w, text, fc, ls="-", h=H, fs=7.3):
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                    boxstyle="round,pad=0.006", fc=fc,
                                    ec="0.25", lw=0.9, ls=ls))
        ax.text(x, y, text, ha="center", va="center", fontsize=fs)

    def arrow(x0, y0, x1, y1, ls="-", color="0.2"):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", lw=0.9, ls=ls,
                                    color=color, shrinkA=0, shrinkB=0))

    main_c, in_c, side_c = "#dbe9f6", "#eeeeee", "#fbe5d6"
    X, W = 0.5, 0.40
    steps = [
        ("§1  Read the .raw file with echopype\n"
         "complex samples $y$: ping × sector × range sample", None),
        ("§2  Exclude the start-of-ping burst\n"
         "drop the first samples of every ping", "complex samples"),
        ("§3  Combine the sectors\n"
         "complex mean (Eq. 8 of [A24]), sum, or each sector", "complex samples"),
        ("§4  Welch's method\n"
         "1000-sample segments → periodograms → mean of N", "one complex signal per ping"),
        ("§5  Map to absolute frequency\n"
         "undo the aliasing of decimation (Eqs. 1–2)", "PSD, sample units²/Hz"),
        ("§7  Received electric power\n"
         "× matched-load factor (Eq. 13 of [A24])", "PSD vs absolute frequency"),
        ("§8  Acoustic level\n"
         "÷ receive sensitivity $M(f)$", "W/Hz"),
        ("§9  Noise summary values\n"
         "mean level, noise floor, CW band noise", "µPa²/Hz  (dB re 1 µPa/√Hz)"),
        ("§12  Plot and CSV file", "PSD and values"),
    ]
    ys = np.linspace(0.95, 0.05, len(steps))
    for i, ((text, unit), y) in enumerate(zip(steps, ys)):
        box(X, y, W, text, main_c)
        if i:
            arrow(X, ys[i - 1] - H / 2 - 0.006, X, y + H / 2 + 0.006)
            ax.text(X + 0.01, (ys[i - 1] + y) / 2, unit, fontsize=6.3,
                    style="italic", color="0.3", va="center")

    # Inputs from the file and the options, on the left.
    XL, WL = 0.12, 0.21
    inputs = [
        (0, ".raw datagrams [KI]\nRAW3 samples, XML0\nsettings, FIL1 filters"),
        (4, "transmit band\n→ centre $f_c$"),
        (5, "$z_{rx}$ from the .raw file\n$z_{td}$ from its calibration\n"
            "table, else 75 Ω assumed\n(echopype default)"),
        (6, "gain from the .raw file:\ncalibrated $g(f)$, else nominal\n"
            "$c$ from the file, $\\rho$ = 1026"),
    ]
    for i, text in inputs:
        box(XL, ys[i], WL, text, in_c, fs=6.3,
            h=0.092 if i == 5 else 0.08 if i == 6 else H)
        arrow(XL + WL / 2 + 0.006, ys[i], X - W / 2 - 0.006, ys[i])
    box(XL, (ys[2] + ys[3]) / 2, WL,
        "--ek80-display (§11)\nchanges §3, §8, §9\nto match the EK80\n"
        "Diagnostics → Noise tab", "white", ls=":", h=0.13, fs=6.4)

    # Side results on the right.
    XR, WR = 0.875, 0.19
    box(XR, ys[3], WR, "§10  degrees of\nfreedom ν and\nconfidence interval",
        side_c, fs=6.6)
    arrow(X + W / 2 + 0.006, ys[3], XR - WR / 2 - 0.006, ys[3])
    box(XR, ys[5], WR, "§6  receiver filter\n$|H|^2$ from FIL1\n"
        "overlay only: NOT used\nin the calculation", "white", ls="--",
        h=0.125, fs=6.6)
    # Both side results go only to the plot.
    xr1 = XR + WR / 2 + 0.02
    ax.plot([XR + WR / 2 + 0.006, xr1, xr1], [ys[3], ys[3], ys[8] + 0.012],
            color="0.2", lw=0.9)
    arrow(xr1, ys[8] + 0.012, X + W / 2 + 0.006, ys[8] + 0.012)
    ax.plot([XR, XR], [ys[5] - 0.125 / 2 - 0.006, ys[8] - 0.012],
            color="0.2", lw=0.9, ls="--")
    arrow(XR, ys[8] - 0.012, X + W / 2 + 0.006, ys[8] - 0.012, ls="--")
    fig.tight_layout()
    return F.save(fig, "flow")


def fig_raw_samples(F, d, end):
    x = d["cplx"][0]
    fs = d["fs"]
    fig, axes = plt.subplots(2, 1, figsize=(7, 4.6))
    n = np.where(np.isfinite(x).all(axis=0))[0][-1] + 1
    t = np.arange(n) / fs * 1e3
    step = max(1, n // 20000)
    for s in range(x.shape[0]):
        axes[0].plot(t[::step], db(np.abs(x[s, :n:step]) ** 2), lw=0.4,
                     label=f"sector {s + 1}", rasterized=True)
    axes[0].set_xlabel("Time from start of ping (ms)")
    axes[0].set_ylabel("$|y|^2$ (dB re 1 unit$^2$)")
    axes[0].set_title("(a) Whole ping, decimated for plotting "
                      "(every %dth sample shown)" % step)
    axes[0].legend(fontsize=7, ncol=4, loc="upper right")
    m = min(n, max(6 * end, 600))
    for s in range(x.shape[0]):
        axes[1].plot(np.arange(m), x[s, :m].real, lw=0.6)
    axes[1].axvline(end, color="k", ls="--", lw=1)
    axes[1].text(end, axes[1].get_ylim()[1], " burst end", va="top", fontsize=8)
    axes[1].set_xlabel("Range sample")
    axes[1].set_ylabel("Re($y$) (sample units)")
    axes[1].set_title("(b) Real part of the first %d samples, all sectors" % m)
    fig.tight_layout()
    return F.save(fig, "raw_samples")


def fig_burst(F, d, end, threshold_db=10.0, smooth=16):
    # Repeat the computation in k.pulse_end_sample to plot its stages.
    p = np.abs(d["cplx"]) ** 2
    p = p.reshape(-1, p.shape[-1])
    p = p[:, np.any(np.isfinite(p), axis=0)]
    p = np.nanmean(p, axis=0)
    ps = np.convolve(p, np.ones(smooth) / smooth, mode="same")
    floor = np.median(ps)
    peak = int(np.argmax(ps))
    m = min(p.size, max(6 * end, 600))
    fig, ax = plt.subplots(figsize=(7, 2.8))
    ax.plot(db(p[:m]), lw=0.5, color="0.6", label="mean power over pings "
            "and sectors")
    ax.plot(db(ps[:m]), lw=1.2, label=f"{smooth}-sample moving average")
    ax.axhline(db(floor), color="g", lw=1, label="median (noise level)")
    ax.axhline(db(floor) + threshold_db, color="g", ls=":", lw=1,
               label=f"median + {threshold_db:g} dB")
    ax.axvline(peak, color="r", lw=0.8, label="peak")
    ax.axvline(end, color="k", ls="--", lw=1,
               label=f"first sample used ({end})")
    ax.set_xlabel("Range sample")
    ax.set_ylabel("dB re 1 unit$^2$")
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    return F.save(fig, "burst"), dict(peak=peak, floor_db=db(floor))


def per_sector_psds(d, start):
    """PSD of each sector (the 'each' combination, kept separate)."""
    out = []
    for s in range(d["cplx"].shape[1]):
        f, p, _, _ = k.channel_psd(d["cplx"][:, s:s + 1, :], d["fs"], NPERSEG,
                                   None, "hann", start, None, "each")
        out.append(p)
    return f, np.array(out)


def fig_sectors(F, d, start):
    n_u = d["cplx"].shape[1]
    f, sect = per_sector_psds(d, start)
    _, p_mean, _, _ = k.channel_psd(d["cplx"], d["fs"], NPERSEG, None, "hann",
                                    start, None, "mean")
    _, p_each, _, _ = k.channel_psd(d["cplx"], d["fs"], NPERSEG, None, "hann",
                                    start, None, "each")
    fa, sect = absolute(d, f, sect)
    _, p_mean = absolute(d, f, p_mean)
    _, p_each = absolute(d, f, p_each)
    fig, axes = plt.subplots(2, 1, figsize=(7, 4.8), sharex=True)
    for s in range(n_u):
        axes[0].plot(fa / 1e3, db(sect[s]), lw=0.7, label=f"sector {s + 1}")
    axes[0].set_ylabel("dB re 1 unit$^2$/Hz")
    axes[0].set_title("(a) PSD of each sector")
    axes[0].legend(fontsize=7, ncol=n_u)
    axes[1].plot(fa / 1e3, db(p_each), lw=1,
                 label="'each': mean of the sector PSDs")
    axes[1].plot(fa / 1e3, db(n_u * p_mean), lw=1,
                 label=f"'mean': PSD of the complex mean $\\times N_u$ "
                       f"($N_u$ = {n_u})")
    axes[1].set_ylabel("dB re 1 unit$^2$/Hz")
    axes[1].set_xlabel("Frequency (kHz)")
    axes[1].set_title("(b) The two ways of combining sectors, on a common "
                      "scale")
    axes[1].legend(fontsize=7)
    fig.tight_layout()
    ratio = db(n_u * p_mean) - db(p_each)
    return F.save(fig, "sectors"), ratio, fa


def fig_segments(F, d, start):
    fs = d["fs"]
    x = d["cplx"][0, :, start:].mean(axis=0)
    x = x[np.isfinite(x)]
    f, P = k.segment_periodograms(x, fs, NPERSEG, None, "hann")
    fa, P = absolute(d, f, P)
    fig = plt.figure(figsize=(7, 5.2))
    ax = fig.add_subplot(2, 1, 1)
    m = NPERSEG * 4
    ax.plot(np.arange(m), x[:m].real, lw=0.5, color="0.5")
    w = k.signal.get_window("hann", NPERSEG)
    amp = np.nanmax(np.abs(x[:m].real))
    hop = NPERSEG // 2
    for i in range(m // hop - 1):
        ax.plot(np.arange(i * hop, i * hop + NPERSEG), amp * w, lw=1.2,
                label=f"segment {i + 1}" if i < 7 else None)
    ax.set_xlabel("Sample (after the burst)")
    ax.set_ylabel("Re($y$), sector mean")
    ax.set_title(f"(a) Hann-windowed segments of {NPERSEG} samples, "
                 f"overlapping by {hop}")
    ax.legend(fontsize=6, ncol=4, loc="lower right")
    ax = fig.add_subplot(2, 1, 2)
    counts = [n for n in (1, 10, 100) if n < P.shape[0]] + [P.shape[0]]
    for n, lw in zip(counts, (0.5, 0.7, 0.9, 1.2)[-len(counts):]):
        ax.plot(fa / 1e3, db(P[:n].mean(axis=0)), lw=lw,
                label=f"mean of {n} segment{'s' if n > 1 else ''}")
    ax.set_xlabel("Frequency (kHz)")
    ax.set_ylabel("dB re 1 unit$^2$/Hz")
    ax.set_title("(b) Averaging periodograms of the first ping")
    ax.legend(fontsize=7, ncol=2, loc="lower center")
    fig.tight_layout()
    return F.save(fig, "segments"), P.shape[0]


def fig_resolution(F, d, start):
    """The default 1000-sample segments against shorter ones (Step 6)."""
    fs = d["fs"]
    out = {}
    for L in (NPERSEG, NPERSEG_SHORT):
        f, p, n, nu = k.channel_psd(d["cplx"], fs, L, None, "hann", start,
                                    None, "mean")
        fa, p = absolute(d, f, p)
        a, b = k.confidence_factors(nu, 0.95)
        out[L] = dict(fa=fa, p=p, n=n, nu=nu, ci=(db(a), db(b)))
    lo_b, hi_b = d["band"]
    r = out[NPERSEG]
    sel = (r["fa"] >= lo_b) & (r["fa"] <= hi_b)
    # Zoom on the strongest line in the band, relative to a running median.
    pb = db(r["p"][sel])
    med = np.array([np.median(pb[max(0, i - 25):i + 26])
                    for i in range(len(pb))])
    i_pk = int(np.argmax(pb - med))
    f_pk = r["fa"][sel][i_pk]
    span = 30 * fs / NPERSEG
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8),
                             gridspec_kw=dict(width_ratios=[1.5, 1]))
    for ax, (x0, x1) in zip(axes, ((lo_b, hi_b), (f_pk - span, f_pk + span))):
        for L, lw, c in ((NPERSEG_SHORT, 0.9, "C1"), (NPERSEG, 0.7, "C0")):
            o = out[L]
            m = (o["fa"] >= x0) & (o["fa"] <= x1)
            ax.plot(o["fa"][m] / 1e3, db(o["p"][m]), lw=lw, color=c,
                    label=f"L = {L}: {fs / L:.0f} Hz bins, N = {o['n']}, "
                          f"95% CI ±{o['ci'][1]:.2f} dB")
        ax.set_xlim(x0 / 1e3, x1 / 1e3)
        ax.set_xlabel("Absolute frequency (kHz)")
    axes[0].set_ylabel("dB re 1 unit$^2$/Hz")
    axes[0].set_title("(a) Transmit band")
    axes[1].set_title(f"(b) Around {f_pk / 1e3:.1f} kHz")
    axes[0].legend(fontsize=6, loc="lower center")
    fig.tight_layout()
    peak = {L: float(db(np.interp(f_pk, out[L]["fa"], out[L]["p"])))
            for L in out}
    sel_s = ((out[NPERSEG_SHORT]["fa"] >= f_pk - fs / NPERSEG_SHORT)
             & (out[NPERSEG_SHORT]["fa"] <= f_pk + fs / NPERSEG_SHORT))
    peak[NPERSEG_SHORT] = float(db(out[NPERSEG_SHORT]["p"][sel_s]).max())
    return F.save(fig, "resolution"), out, f_pk, peak


def fig_alias(F, d, freq_bb, psd):
    fs, fc = d["fs"], d["fc"]
    fig, axes = plt.subplots(2, 1, figsize=(7, 4.4))
    axes[0].plot(freq_bb / 1e3, db(psd), lw=0.8)
    axes[0].set_xlabel("Frequency of the decimated signal (kHz)")
    axes[0].set_ylabel("dB re 1 unit$^2$/Hz")
    axes[0].set_title(f"(a) Welch PSD as computed, $-f_s/2$ to $f_s/2$ "
                      f"($f_s$ = {fs / 1e3:g} kHz)")
    fa = k.absolute_frequency(freq_bb, fc, fs)
    o = np.argsort(fa)
    cut = np.argmax(np.diff(fa) < 0) + 1 if np.any(np.diff(fa) < 0) else None
    if cut is not None:
        axes[0].axvline(freq_bb[cut] / 1e3, color="k", ls="--", lw=0.8)
    axes[1].plot(fa[o] / 1e3, db(psd[o]), lw=0.8)
    axes[1].axvspan(*(np.array(d["band"]) / 1e3), color="C2", alpha=0.12,
                    label="transmit band")
    axes[1].axvline(fc / 1e3, color="k", lw=0.8, label="$f_c$")
    axes[1].set_xlabel("Absolute frequency (kHz)")
    axes[1].set_ylabel("dB re 1 unit$^2$/Hz")
    axes[1].set_title("(b) Mapped to the window $[f_c - f_s/2,\\ f_c + f_s/2)$")
    axes[1].legend(fontsize=7)
    fig.tight_layout()
    return F.save(fig, "alias")


def fig_filter(F, d, fa, psd):
    H = k.filter_response(d["vend"], d["ch"], fa)
    if H is None:
        return None
    psd_db = db(psd)
    H_db = db(H / H.max())
    ref = np.median(psd_db[H_db > -3])
    fig, ax = plt.subplots(figsize=(7, 2.8))
    ax.plot(fa / 1e3, psd_db, lw=0.9, label="PSD")
    ax.plot(fa / 1e3, H_db + ref, "k--", lw=1,
            label="WBT $\\times$ PC filter $|H|^2$, shifted to the PSD level")
    ax.set_ylim(psd_db.min() - 5, psd_db.max() + 5)
    ax.set_xlabel("Absolute frequency (kHz)")
    ax.set_ylabel("dB re 1 unit$^2$/Hz")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return F.save(fig, "filter")


def fig_summary(F, d, fa, psd_upa, stats_):
    lo, hi = d["band"]
    band = (fa >= lo) & (fa <= hi)
    vals = psd_upa[band]
    nq = max(1, int(round(0.1 * vals.size)))
    thresh = np.sort(vals)[nq - 1]
    quiet = band & (psd_upa <= thresh)
    fig, ax = plt.subplots(figsize=(7, 3.0))
    ax.plot(fa / 1e3, db(psd_upa), lw=0.9, color="C0", label="PSD")
    ax.axvspan(lo / 1e3, hi / 1e3, color="C2", alpha=0.10,
               label="summary band")
    if d["f_nom"]:
        bw = 1 / 512e-6
        ax.axvspan((d["f_nom"] - bw / 2) / 1e3, (d["f_nom"] + bw / 2) / 1e3,
                   color="C3", alpha=0.3, label="CW band (1/512 µs)")
    ax.plot(fa[quiet] / 1e3, db(psd_upa[quiet]), "o", ms=2.5, color="C1",
            label="quietest 10% of bins in band")
    styles = {"Mean noise level": "-", "Estimated noise floor": "--",
              "CW band noise": ":"}
    for name, v in stats_.items():
        ax.axhline(db(v), color="k", ls=styles[name], lw=0.9,
                   label=f"{name}: {db(v):.1f} dB")
    ax.set_xlabel("Absolute frequency (kHz)")
    ax.set_ylabel("dB re 1 µPa/$\\sqrt{\\mathrm{Hz}}$")
    ax.set_ylim(db(psd_upa[band]).min() - 15, db(psd_upa).max() + 3)
    ax.legend(fontsize=6.5, ncol=2, loc="lower center")
    fig.tight_layout()
    return F.save(fig, "summary")


def fig_ci(F, d, start, conv):
    """Confidence interval width against N, and an N = 10 check."""
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9),
                             gridspec_kw=dict(width_ratios=[1, 1.5]))
    N = np.unique(np.round(np.logspace(0, 4.3, 60)).astype(int))
    rho2 = k.overlap_correlation("hann", NPERSEG, NPERSEG // 2, N.max())
    for label, ls, fn in (("no overlap, $\\nu = 2N$", "--", lambda n: 2.0 * n),
                          ("Hann, 50% overlap, one signal", "-",
                           lambda n: k.equivalent_dof([n], rho2))):
        lo, hi = [], []
        for n in N:
            a, b = k.confidence_factors(fn(n), 0.95)
            lo.append(db(a))
            hi.append(db(b))
        line, = axes[0].semilogx(N, hi, lw=1, ls=ls, label=label)
        axes[0].semilogx(N, lo, lw=1, ls=ls, color=line.get_color())
    for n in (10, 100, 1000):
        nu = k.equivalent_dof([n], rho2)
        a, b = k.confidence_factors(nu, 0.95)
        rows.append((n, nu, db(a), db(b)))
    axes[0].axhline(0, color="k", lw=0.5)
    axes[0].set_xlabel("Segments averaged, N")
    axes[0].set_ylabel("95% limits re PSD (dB)")
    axes[0].set_title("(a) Width of the interval")
    axes[0].legend(fontsize=6.5)

    f, p10, n10, nu10 = k.channel_psd(d["cplx"], d["fs"], NPERSEG, None,
                                      "hann", start, None, "mean", 10)
    _, pall, nall, _ = k.channel_psd(d["cplx"], d["fs"], NPERSEG, None,
                                     "hann", start, None, "mean")
    fa, p10 = absolute(d, f, p10)
    _, pall = absolute(d, f, pall)
    a, b = k.confidence_factors(nu10, 0.95)
    ax = axes[1]
    ax.fill_between(fa / 1e3, db(p10 * a) + conv, db(p10 * b) + conv,
                    color="C0", alpha=0.3, lw=0, label="95% interval, N = 10")
    ax.plot(fa / 1e3, db(p10) + conv, lw=0.7, color="C0", label="PSD, N = 10")
    ax.plot(fa / 1e3, db(pall) + conv, lw=0.9, color="k",
            label=f"PSD, N = {nall} (whole file)")
    lo_b, hi_b = d["band"]
    ax.set_xlim(lo_b / 1e3, hi_b / 1e3)
    sel = (fa >= lo_b) & (fa <= hi_b)
    ax.set_ylim(db(pall[sel]).min() + conv - 8, db(pall[sel]).max() + conv + 6)
    ax.set_xlabel("Absolute frequency (kHz)")
    ax.set_ylabel("dB re 1 µPa/$\\sqrt{\\mathrm{Hz}}$")
    ax.set_title("(b) N = 10 against the whole file (transmit band)")
    ax.legend(fontsize=6.5, loc="lower center")
    fig.tight_layout()
    inside = (pall >= p10 * a) & (pall <= p10 * b)
    cover = dict(all=100 * inside.mean(), band=100 * inside[sel].mean(),
                 nu10=nu10, nall=nall)
    return F.save(fig, "ci"), rows, cover


def fig_ek80(F, d, start, M, M_nominal):
    """The default PSD against the --ek80-display spectrum (Section 11).

    M and M_nominal are single receive sensitivities in W/uPa^2: the one
    used by default, and the one from the nominal gain that --ek80-display
    always uses.
    """
    fs = d["fs"]
    f, p, _, _ = k.channel_psd(d["cplx"], fs, NPERSEG, None, "hann",
                               start, None, "mean")
    f2, p2, _, _ = k.channel_psd(d["cplx"], fs, k.EK80_POINTS, None, "hann",
                                 start, None, "each")
    fa, p = absolute(d, f, p)
    fa2, p2 = absolute(d, f2, p2)
    n_u = d["cplx"].shape[1]
    z_td = 75.0
    s_mean = k.watts_scale(d["z_rx"], z_td, n_u, "mean")
    s_each = k.watts_scale(d["z_rx"], z_td, n_u, "each")
    df = fs / k.EK80_POINTS
    fig, ax = plt.subplots(figsize=(7, 2.8))
    ax.plot(fa / 1e3, db(p * s_mean / M), lw=0.9,
            label="default: PSD, dB re 1 µPa/$\\sqrt{\\mathrm{Hz}}$")
    ax.plot(fa2 / 1e3, db(p2 * s_each * df / M_nominal), lw=0.6,
            label=f"--ek80-display: power per point, dB re 1 µPa "
                  f"(+{db(df):.1f} dB)")
    ax.set_xlabel("Absolute frequency (kHz)")
    ax.set_ylabel("dB")
    ax.legend(fontsize=7)
    fig.tight_layout()
    spec = p2 * s_each * df / M_nominal
    return F.save(fig, "ek80"), df, fa2, spec


# --------------------------------------------------------------------------- #
# Command-line reference
# --------------------------------------------------------------------------- #
# For each option: an example command, and what it is for. The help text
# itself is taken from ekPSD.build_parser(), so it cannot drift.
OPTION_NOTES = {
    "rawfile": ("ekPSD data/file.raw",
                "The one required argument. All channels with complex "
                "samples are processed and plotted, one axis each."),
    "nperseg": ("ekPSD file.raw --nperseg 256",
                "Sets the trade-off between frequency resolution and "
                "averaging: the bin spacing is $f_s/\\mathrm{nperseg}$. "
                "The default of 1000 matches the resolution of the EK80 "
                "software; a shorter segment gives more segments to "
                "average from the same data and a narrower confidence "
                "interval, but blurs narrowband lines "
                "(Section~\\ref{sec:welch})."),
    "noverlap": ("ekPSD file.raw --nperseg 512 --noverlap 0",
                 "Overlap gives more segments from the same samples, but "
                 "overlapping segments are correlated, so the degrees of "
                 "freedom grow more slowly than N "
                 "(Section~\\ref{sec:ci})."),
    "window": ("ekPSD file.raw --window blackmanharris",
               "Any window name accepted by \\texttt{scipy.signal.get\\_window}. "
               "A window with lower side lobes reduces leakage from strong "
               "lines at the cost of a wider main lobe. The overlap "
               "correction of the degrees of freedom uses the chosen window."),
    "n_windows": ("ekPSD file.raw --n-windows 500 --csv psd.csv",
                  "Averages exactly N segments, the first N in ping order, "
                  "so that spectra from different files have the same "
                  "statistical uncertainty. N is shown in the plot titles "
                  "(Section~\\ref{sec:ci})."),
    "confidence": ("ekPSD file.raw --confidence 0.99",
                   "The probability that the shaded interval contains the "
                   "true PSD (Section~\\ref{sec:ci})."),
    "min_sample": ("ekPSD file.raw --min-sample 2000",
                   "Starts later in range than the detected burst end, for "
                   "example to skip a near-field echo. The later of this "
                   "value and the burst end is used "
                   "(Section~\\ref{sec:burst})."),
    "max_sample": ("ekPSD file.raw --min-sample 500 --max-sample 20000",
                   "Ends the analysis window in range, for example before "
                   "the bottom echo of an active-mode ping."),
    "beam_combine": ("ekPSD file.raw --beam-combine each",
                     "How the sectors of a split-beam transducer are combined "
                     "(Section~\\ref{sec:sectors})."),
    "units": ("ekPSD file.raw --units watts",
              "Which of the three levels of Sections~\\ref{sec:watts} and "
              "\\ref{sec:upa} is plotted and reported."),
    "z_transducer": ("ekPSD file.raw --units watts --z-transducer 60",
                     "Overrides the transducer impedance $z_{td}$ in "
                     "Eq.~\\eqref{eq:power} (Section~\\ref{sec:watts})."),
    "sound_speed": ("ekPSD file.raw --sound-speed 1490",
                    "Overrides $c$ in the conversion to pressure "
                    "(Section~\\ref{sec:upa})."),
    "rho": ("ekPSD file.raw --rho 1000",
            "The water density $\\rho$ in the conversion to pressure; use "
            "about 1000 for fresh water (Section~\\ref{sec:upa})."),
    "cw_noise_bandwidth": ("ekPSD file.raw --cw-noise-bandwidth 1000",
                           "The width of the band around the nominal "
                           "frequency used for CW band noise "
                           "(Section~\\ref{sec:summary})."),
    "ek80_display": ("ekPSD file.raw --ek80-display",
                     "Reproduces the conventions of the EK80 software's "
                     "Diagnostics $\\rightarrow$ Noise tab, for "
                     "comparison with it "
                     "(Section~\\ref{sec:ek80})."),
    "keep_pulse": ("ekPSD file.raw --keep-pulse",
                   "Turns off the burst exclusion of "
                   "Section~\\ref{sec:burst}; the burst then dominates the "
                   "PSD."),
    "show_filter": ("ekPSD file.raw --show-filter",
                    "Overlays the receiver filter response "
                    "(Section~\\ref{sec:filter})."),
    "csv": ("ekPSD file.raw --csv psd.csv --no-show",
            "Writes the plotted values to a CSV file "
            "(Section~\\ref{sec:output})."),
    "out": ("ekPSD file.raw --out psd.png",
            "Saves the figure; the format follows the file extension "
            "(png, pdf, svg, ...)."),
    "no_show": ("ekPSD file.raw --out psd.png --no-show",
                "For batch use: does not open a plot window."),
}


def option_reference():
    ap = k.build_parser()
    parts = []
    for act in ap._actions:
        if act.help in (None, "==SUPPRESS==") or act.dest == "help":
            continue
        if act.dest not in OPTION_NOTES:
            raise SystemExit(f"OPTION_NOTES has no entry for {act.dest}; "
                             "add one so the document stays complete.")
        example, note = OPTION_NOTES[act.dest]
        if act.option_strings:
            name = ", ".join(act.option_strings)
            if act.choices:
                name += " {" + ",".join(act.choices) + "}"
            elif act.nargs != 0:
                name += " " + act.dest.upper()
        else:
            name = act.dest
        parts.append(
            "\\item[\\texttt{" + tex_escape(name) + "}]\\mbox{}\\\\\n"
            + tex_escape(act.help) + "\n\n" + note + "\n"
            + "\\begin{verbatim}\n" + example + "\n\\end{verbatim}\n")
    return ("\\begin{description}\n"
            + "\n".join(parts) + "\\end{description}\n")


# --------------------------------------------------------------------------- #
# Document
# --------------------------------------------------------------------------- #
PREAMBLE = r"""\documentclass[10pt]{article}
\usepackage[margin=0.9in]{geometry}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{float}
\usepackage[hidelinks]{hyperref}
\usepackage{textcomp}
\DeclareUnicodeCharacter{00B5}{\textmu}
\setlength{\parskip}{0.5em}
\setlength{\parindent}{0pt}
\newcommand{\codestep}[1]{\par{\small\itshape Code: #1 in
  \texttt{main()} of \texttt{ekPSD.py}.}\par}
\newcommand{\fig}[2]{\begin{figure}[H]\centering
  \includegraphics[width=\linewidth]{#1}\caption{#2}\end{figure}}
\title{How \texttt{ekPSD} computes a noise spectrum\\
  \large A step-by-step illustration}
\author{Generated by \texttt{docs/make\_walkthrough.py}}
\date{\vspace{-1.5em}}
\begin{document}
\maketitle
"""


def build_document(raw, want, outdir):
    F = Figures(outdir)
    print(f"Reading {raw} ...")
    d = load_channel(raw, want)
    fs, fc = d["fs"], d["fc"]
    n_ping, n_u, n_samp = d["cplx"].shape
    print(f"Channel {d['name']}: {n_ping} pings, {n_u} sectors")

    end = k.pulse_end_sample(d["cplx"])
    start = end
    T = []

    # ---------------------------------------------------------- intro
    T.append(fill(r"""
\section*{About this document}
This document follows the processing in \texttt{ekPSD.py} one step at a
time. Each step is run on channel \texttt{<<ch>>} of
\texttt{<<raw>>}, and the plots show the intermediate results.
Figure~\ref{fig:flow} shows the chain: the samples pass down the centre
column, from complex samples to a PSD in sample units$^2$/Hz, then W/Hz, then
µPa$^2$/Hz; the quantities read from the file enter from the left. The
receiver filter response (Section~\ref{sec:filter}) is drawn for comparison
only and is not used in the calculation. Equation numbers in brackets refer to
the published version of [A24], and the references are listed at the end.
Each section also names the corresponding \texttt{Step} comments in the code.
Section~\ref{sec:options} describes every command-line option with an
example. The document is regenerated with
\texttt{python docs/make\_walkthrough.py [rawfile] [--channel NAME]}.

\begin{figure}[H]\centering
\includegraphics[width=0.92\linewidth]{<<flow>>}
\caption{The processing chain of \texttt{ekPSD}, with section numbers.}
\label{fig:flow}\end{figure}

\newpage
\tableofcontents
\newpage
""", ch=tex_escape(d["name"]), raw=tex_escape(os.path.relpath(raw, ROOT)),
        flow=fig_flow(F)))

    # ---------------------------------------------------------- step 1-3
    shape_txt = f"{n_ping} pings $\\times$ {n_u} sectors $\\times$ {n_samp} samples"
    T.append(fill(r"""
\section{Reading the file}
\label{sec:read}
\codestep{Steps 1--4}
\textbf{Datagrams.} An EK80 \texttt{.raw} file is a sequence of
\emph{datagrams} [KI]: XML0 datagrams with the configuration and the settings
of each ping, FIL1 datagrams with the coefficients of the receiver filters,
and one RAW3 sample datagram for each channel and ping.

\textbf{Groups.} echopype (\texttt{open\_raw}) reads the datagrams and
reorganises them into an \texttt{EchoData} object made of \emph{groups},
following the SONAR-netCDF4 convention. A group is a named collection of
related variables, much like a folder; it is echopype's structure, not one
found in the \texttt{.raw} file. The script uses three kinds of group:
\begin{itemize}
\item \texttt{Sonar/Beam\_group1}, \texttt{Beam\_group2}, \dots: the samples of
  each channel, by ping and range sample, with the transmit settings of each
  ping;
\item \texttt{Vendor\_specific}: the filter coefficients and decimation
  factors, the impedances, the gain tables and any calibration table;
\item \texttt{Environment}: the sound speed.
\end{itemize}

\textbf{Complex or power/angle samples.} The output settings of the EK80
software choose how the samples of each channel are recorded: as
\emph{complex samples}, or as \emph{power/angle samples} in one of two
reduced-size forms [KM]. The Datatype field of each RAW3 datagram says which
[KI]: power, angle, or complex values, with one complex value per transducer
sector (four for a split-beam transducer). Power and angle samples can be
derived from complex samples (the power from their magnitude, the split-beam
angles from the phase differences between sectors), but not the reverse: the
phase, and with it the spectrum within the receiver band, is lost.
\texttt{ekPSD} therefore requires complex samples, which echopype stores as
\texttt{backscatter\_r} and \texttt{backscatter\_i}. The script processes every
beam group in turn (\texttt{iter\_beam\_groups}) and skips, with a message, any
group without complex samples (\texttt{get\_complex}).

For each channel, the script prints the settings stored in the file and
arranges the samples as (ping, sector, sample). For this channel:

\begin{center}\begin{tabular}{ll}\toprule
Settings & <<settings>> \\
Sample rate $f_s$ (decimated) & <<fs>> kHz \\
Nominal frequency $f_n$ & <<fn>> kHz \\
Samples & <<shape>> \\
Sound speed at transducer $c$ & <<c>> m/s \\ \bottomrule
\end{tabular}\end{center}

echopype pads every channel to the largest number of sectors in the file,
so a 3-sector transducer recorded alongside a 4-sector one has a sector of
NaN. Such sectors are dropped (<<npad>> here). Pings can also differ in
length; the NaN padding at the end of shorter pings is dropped ping by ping
when the spectrum is computed.

\fig{<<f>>}{Received samples of the first ping. (a) The power of each sector
over the whole ping, in dB re 1 sample unit$^2$; only every <<step>>th sample is
plotted, to keep the figure small, but all samples are used in the
calculation. (b) The real part at the
start of the ping, showing the burst (Section~\ref{sec:burst}).}
""", settings=tex_escape(d["settings"]), fs=f"{fs / 1e3:.3f}",
        fn=f"{d['f_nom'] / 1e3:g}" if d["f_nom"] else "n/a",
        shape=shape_txt, c=f"{d['c']:.1f}", npad=d["n_padded"],
        step=max(1, n_samp // 20000),
        f=fig_raw_samples(F, d, end)))

    # ---------------------------------------------------------- step 5
    fname, b = fig_burst(F, d, end)
    T.append(fill(r"""
\section{Excluding the start-of-ping burst}
\label{sec:burst}
\codestep{Step 5}
Each ping begins with a burst: the transmit pulse in active mode, and, in the
passive-mode files examined, a burst of similar length whose origin has not
been established. It is tens of dB above the noise and would dominate the
PSD, so \texttt{pulse\_end\_sample} finds where it ends:
\begin{enumerate}
\item average $|y|^2$ over pings and sectors, giving one value per sample,
  after dropping trailing samples that are NaN in every ping;
\item smooth it with a 16-sample moving average;
\item take the median as the noise level and find the peak;
\item find the first sample after the peak that is less than 10~dB above the
  median, and add 16 samples as a margin.
\end{enumerate}
Here the peak is at sample <<peak>>, the noise level is <<floor>> dB re 1
unit$^2$, and the first sample used is <<end>> (<<ms>> ms). With
\texttt{--keep-pulse} nothing is excluded, and \texttt{--min-sample} can set a
later start; the later of the two is used. [KM] likewise states that the EK80
software estimates noise from the range after the transmit pulse.

\fig{<<f>>}{Detecting the end of the burst.}
""", peak=b["peak"], floor=f"{b['floor_db']:.1f}", end=end,
        ms=f"{end / fs * 1e3:.2f}", f=fname))

    # ---------------------------------------------------------- step 6a
    fname, ratio, fa_r = fig_sectors(F, d, start)
    lo, hi = d["band"]
    inb = (fa_r >= lo) & (fa_r <= hi)
    T.append(fill(r"""
\section{Combining the sectors}
\label{sec:sectors}
\codestep{Step 6, \texttt{channel\_psd}}
A split-beam transducer records one complex sample per sector,
$y_1,\dots,y_{N_u}$ ($N_u$ = <<nu>> here). By default
(\texttt{--beam-combine mean}) they are averaged before the spectrum is
computed, as in Eq.~8 of [A24]:
\begin{equation}
  y[n] = \frac{1}{N_u}\sum_{u=1}^{N_u} y_u[n].
\end{equation}
\texttt{--beam-combine sum} uses the sum instead, and
\texttt{--beam-combine each} computes a PSD for every sector and averages the
PSDs. The scaling to power in Section~\ref{sec:watts} makes the three agree
for noise that is uncorrelated between sectors: the power of the mean of
$N_u$ independent signals is $1/N_u$ of the mean power, which the factor
$N_u$ in Eq.~\eqref{eq:power} restores. Where noise is correlated between
sectors (for example an acoustic source in the beam), the mean keeps the
coherent part and the two differ. In this channel the difference
$N_u\,S_{\mathrm{mean}} / S_{\mathrm{each}}$ ranges from <<rmin>> to <<rmax>>
dB within the transmit band (median <<rmed>> dB).

\fig{<<f>>}{Sector combination, averaged over all pings, before conversion to
physical units.}
""", nu=n_u, rmin=f"{ratio[inb].min():+.1f}", rmax=f"{ratio[inb].max():+.1f}",
        rmed=f"{np.median(ratio[inb]):+.1f}", f=fname))

    # ---------------------------------------------------------- step 6b
    fname, nseg1 = fig_segments(F, d, start)
    fname_r, res, f_pk, peak = fig_resolution(F, d, start)
    freq_bb, psd, n_all, nu_all = k.channel_psd(
        d["cplx"], fs, NPERSEG, None, "hann", start, None, "mean")
    T.append(fill(r"""
\section{Welch's method}
\label{sec:welch}
\codestep{Step 6, \texttt{channel\_psd}}
The combined signal of each ping is divided into segments of
$L$ = \texttt{nperseg} samples that overlap by
\texttt{noverlap} samples (default $L/2$). Each segment $x_k$ has its mean
removed, is multiplied by a window $w$ (default Hann), and gives a
periodogram, a density in sample units$^2$/Hz:
\begin{equation}
  P_k(f) = \frac{1}{f_s\sum_n w[n]^2}
    \Bigl|\sum_{n=0}^{L-1} w[n]\,x_k[n]\,e^{-i2\pi f n/f_s}\Bigr|^2 .
\end{equation}
Because the samples are complex, the spectrum is two-sided, from $-f_s/2$ to
$f_s/2$, with bins $f_s/L$ = <<df>> Hz apart. The PSD is the mean of the
periodograms of all segments of all pings (and all sectors, with
\texttt{each}), or of the first $N$ of them with \texttt{--n-windows N}:
\begin{equation}
  \hat S(f) = \frac{1}{N}\sum_{k=1}^{N} P_k(f).
\end{equation}
Its integral over frequency equals the mean of $|x|^2$. A single periodogram
fluctuates by many dB from bin to bin; averaging reduces the fluctuation, as
Figure~\ref{fig:seg}b shows. The first ping gives <<nseg1>> segments, and the
whole file <<nall>>.

\textbf{In the code}, \texttt{channel\_psd} does this as follows.
\begin{enumerate}
\item Each ping's combined signal (one per sector with \texttt{each}), with
  the burst and any NaN padding removed, goes to
  \texttt{segment\_periodograms}. A ping with fewer than $L$ valid samples
  is skipped, so that every periodogram has the same $L$ frequency bins.
\item \texttt{segment\_periodograms} calls scipy's
  \texttt{signal.spectrogram}, which cuts the signal into overlapping
  segments and returns the periodogram $P_k(f)$ of each: the columns of the
  ping's spectrogram.
\item The periodograms are added, bin by bin, to a running sum, ping after
  ping (stopping after $N$ segments with \texttt{--n-windows N}).
\item After the last ping, the sum is divided by $N$, the total number of
  segments from all pings, giving $\hat S(f)$: every segment has the same
  weight, whichever ping it came from. The number of segments from each
  ping, $K_g$, is used only for the degrees of freedom
  (Section~\ref{sec:ci}), because overlapping segments of the same ping are
  correlated and those of different pings are not.
\end{enumerate}
All of this is in linear units, sample units$^2$/Hz; levels in dB are
computed only at the end (Section~\ref{sec:output}).

\begin{figure}[H]\centering\includegraphics[width=\linewidth]{<<f>>}
\caption{(a) The first segments of the first ping and their windows. (b) The
mean of an increasing number of that ping's periodograms, up to all of
them.}\label{fig:seg}
\end{figure}

\textbf{Segment length.} The default is $L$ = <<L>>, the number of points in
the spectrum on the EK80's Diagnostics $\rightarrow$ Noise tab, so that the
bins are $f_s/1000$ = <<df>> Hz apart in both, and narrowband lines that the
EK80 software shows also appear in the script's plot. The choice is a
trade-off (Figure~\ref{fig:res}). A shorter segment, such as $L$ =
<<Ls>> (\texttt{--nperseg <<Ls>>}), gives about <<L>>/<<Ls>> = <<ratio>> times
as many segments from the same data (<<ns>> rather than <<nall>>), so the PSD
is smoother and its confidence interval narrower (Section~\ref{sec:ci}). But
its bins are <<dfs>> Hz wide, and a line narrower than a bin is spread over
the whole bin: its level per hertz falls, here from <<pk>> to <<pks>> dB at
<<fpk>> kHz, and weaker lines disappear into the noise. Broadband noise
levels are the same with either length. \texttt{--nperseg} sets any length.

\begin{figure}[H]\centering\includegraphics[width=\linewidth]{<<fr>>}
\caption{The PSD of the whole file with the default $L$ = <<L>> and with $L$
= <<Ls>>, in sample units. (b) is a zoom on the strongest narrowband line in
the transmit band.}\label{fig:res}
\end{figure}
""", L=NPERSEG, Ls=NPERSEG_SHORT, df=f"{fs / NPERSEG:.1f}",
        dfs=f"{fs / NPERSEG_SHORT:.0f}", nseg1=nseg1, nall=n_all, f=fname,
        fr=fname_r, ns=res[NPERSEG_SHORT]["n"],
        ratio=f"{NPERSEG / NPERSEG_SHORT:.1f}", fpk=f"{f_pk / 1e3:.1f}",
        pk=f"{peak[NPERSEG]:.1f}", pks=f"{peak[NPERSEG_SHORT]:.1f}"))

    # ---------------------------------------------------------- step 7
    T.append(fill(r"""
\section{The frequency axis}
\label{sec:freq}
\codestep{Step 7}
The receiver has no mixer. Following [A24] (Eqs.~1--2), the signal passes
through a chain of stages, each a complex band-pass FIR filter $h_j$ followed
by decimation by $D_j$, so that the final sample rate is the receiver rate
divided by the product of the decimation factors:
\begin{equation}
  y_j[n] = \sum_m h_j[m]\, y_{j-1}[D_j n - m],
  \qquad f_s = \frac{f_{s,\mathrm{rx}}}{\prod_j D_j}.
\end{equation}
Decimation aliases the passband down by a multiple of $f_s$, so the FFT
frequency $f$ of Section~\ref{sec:welch} corresponds to one of $f + m f_s$. The script takes
the alias in the window centred on $f_c$, the midpoint of the transmit band
(<<fc>> kHz here; \texttt{absolute\_frequency}):
\begin{equation}
  f_{\mathrm{abs}} = f_c - \frac{f_s}{2}
    + \Bigl[\bigl(f - f_c + \tfrac{f_s}{2}\bigr) \bmod f_s\Bigr],
\end{equation}
which is correct as long as the receiver band lies within
$f_c \pm f_s/2$.

\fig{<<f>>}{The same PSD (all pings, sector mean) before and after mapping to
absolute frequency. The dashed line in (a) is where the absolute frequency
wraps around.}
""", fc=f"{fc / 1e3:g}", f=fig_alias(F, d, freq_bb, psd)))
    fa, psd = absolute(d, freq_bb, psd)

    # ---------------------------------------------------------- step 8
    fname = fig_filter(F, d, fa, psd)
    if fname:
        T.append(fill(r"""
\section{The receiver filter response (\texttt{--show-filter})}
\label{sec:filter}
\codestep{Step 8}
The receiver's filters have already acted on the samples, so the noise in the
recorded data has the shape of the filter response. With
\texttt{--show-filter}, that response is drawn over the PSD so that one can
see which features of the spectrum come from the receiver and which from the
noise. \textbf{The response is shown for comparison only and is not used in
the calculation}: the PSD is not divided by it, and the noise summary values
are computed from the PSD as measured, so they include the attenuation at the
edges of the band.

The coefficients of the two filter stages are stored in the file (FIL1
datagrams [KI]; echopype's \texttt{WBT\_filter} and \texttt{PC\_filter}). With
\texttt{--show-filter} the script evaluates each stage's response at the
absolute frequencies, at that stage's own sample rate (the receiver rate for
the first stage, and the rate after the first decimation for the second), and
multiplies the power responses:
\begin{equation}
  |H(f)|^2 = |H_{\mathrm{WBT}}(f)|^2\,|H_{\mathrm{PC}}(f)|^2 .
\end{equation}
The response is normalised to its maximum and shifted to the median PSD level
where it is within 3~dB of its maximum. A PSD of white noise follows this
shape; departures from it are features of the noise.

\fig{<<f>>}{PSD with the combined filter response.}
""", f=fname))
    else:
        T.append(r"""
\section{The receiver filter response (\texttt{--show-filter})}
\label{sec:filter}
\codestep{Step 8}
This file has no filter coefficients, so the overlay is not available.
""")

    # ---------------------------------------------------------- step 10
    z_td, z_src = 75.0, "the echopype default"
    if d["cal"] is not None and np.isfinite(d["cal"][2]).all():
        z_td = np.interp(fa, d["cal"][0], d["cal"][2])
        z_src = "the calibration table"
    scale = k.watts_scale(d["z_rx"], z_td, n_u, "mean")
    psd_w = psd * scale
    T.append(fill(r"""
\section{Received electric power, dB re 1 W/Hz}
\label{sec:watts}
\codestep{Step 10}
[A24] (Eq.~13) gives the power delivered to a matched load by the
transducer, summed over its sectors, from the sector-mean sample $y$:
\begin{equation}
  p = N_u\left(\frac{|y|}{2\sqrt2}\right)^2
      \left(\frac{|z_{rx} + z_{td}|}{z_{rx}}\right)^2 \frac{1}{z_{td}},
  \label{eq:power}
\end{equation}
where $z_{rx}$ is the transceiver impedance and $z_{td}$ the transducer
impedance. The script multiplies the PSD by the same factor, giving W/Hz. For
\texttt{sum} the factor is divided by $N_u^2$, and for \texttt{each} every
sector is a receiver with $N_u = 1$. The transceiver impedance $z_{rx}$ is
always read from the file. The transducer impedance $z_{td}$ is taken from
\texttt{--z-transducer} if given, otherwise from the broadband calibration
table in the file if there is one, and otherwise it is \emph{assumed} to be
75 $\Omega$, the default that echopype uses; it is not measured or estimated.
Here $z_{rx}$ = <<zrx>> $\Omega$ and $z_{td}$ = <<ztd>> $\Omega$ (<<zsrc>>),
so the factor is <<sdb>> dB. In [A24] $y$ is pulse-compressed;
the script applies the factor to the uncompressed samples, which is what a
noise measurement needs.
""", zrx=f"{d['z_rx']:.0f}",
        ztd=(f"{np.min(z_td):.0f}--{np.max(z_td):.0f}" if np.ndim(z_td)
             else f"{z_td:.0f}"),
        zsrc=z_src, sdb=f"{np.mean(db(scale)):.1f}"))

    # ---------------------------------------------------------- step 11-12
    # The receive sensitivity M in W/uPa^2, as in ekPSD.main (Step 11).
    if d["cal"] is not None:
        M = k.receive_sensitivity_calibrated(fa, d["cal"], d["c"], 1026.0)
        gsrc = "calibrated gain"
    elif d["gain"] is not None and d["f_nom"]:
        M = k.receive_sensitivity(d["gain"], d["f_nom"], d["c"], 1026.0)
        gsrc = "nominal gain"
    else:
        # No gain: M = 1 leaves the PSD numerically in W/Hz.
        M, gsrc = 1.0, "no gain (left in dB re 1 W/Hz)"
    psd_upa = psd_w / M
    # dB re 1 uPa/sqrt(Hz) = dB re 1 W/Hz + upa_minus_w_db.
    upa_minus_w_db = -db(M)
    off_txt = (f"{np.min(upa_minus_w_db):.1f} to {np.max(upa_minus_w_db):.1f}"
               if np.ndim(M) else f"{upa_minus_w_db:.1f}")
    T.append(fill(r"""
\section{Acoustic level, dB re 1 µPa/$\sqrt{\text{Hz}}$}
\label{sec:upa}
\codestep{Steps 9, 11 and 12}
To convert received power to acoustic pressure, the script needs the
\emph{receive sensitivity} $M$ of the transducer: the electric power it
delivers into a matched load per unit mean-square pressure of an incident
plane wave,
\begin{equation}
  P = M\,p_a^2 \qquad\Longrightarrow\qquad p_a^2 = \frac{P}{M}.
  \label{eq:sens}
\end{equation}
The file does not contain $M$, but it does contain the transducer
\emph{gain} $g$, from which the script derives $M$ (the derivation is this
project's own; see README.md). [LK16] (Eqs.~3--4) defines the axial gain as
$g_0 = \eta D_0$, the electroacoustic efficiency times the directivity. The
power budget of [A24] (Eq.~19) implies that the transducer has an effective
receiving area $A = g\lambda^2/(4\pi)$. A plane wave of mean-square pressure
$p_a^2$ carries an intensity $p_a^2/(\rho c)$, so it delivers
$P = A\,p_a^2/(\rho c)$, and
\begin{equation}
  M(f) = \frac{g(f)\,\lambda^2}{4\pi\rho c}, \qquad \lambda = c/f .
  \label{eq:M}
\end{equation}
Solving Eq.~\eqref{eq:M} for $g$ shows what the gain means:
\begin{equation}
  g = \frac{4\pi\rho c}{\lambda^2}\,M = \frac{M}{M_{\mathrm{iso}}},
  \qquad M_{\mathrm{iso}} = \frac{\lambda^2}{4\pi\rho c},
  \label{eq:g}
\end{equation}
that is, the gain is the receive sensitivity relative to that of a lossless,
omnidirectional receiver, whose effective area is $\lambda^2/(4\pi)$. In
decibels, with $p_a$ in µPa,
\begin{equation}
  10\log_{10}M\ [\text{dB re 1 W/µPa}^2] = 10\log_{10}g + 20\log_{10}\lambda
    - 10\log_{10}(4\pi\rho c) - 120,
\end{equation}
and the level in dB re 1 µPa/$\sqrt{\text{Hz}}$ is the level in dB re 1 W/Hz
minus $10\log_{10}M$.

The receive sensitivity is derived in one of two ways:
\begin{itemize}
\item from the \emph{calibrated gain} $g(f)$, interpolated from the broadband
  calibration table in the file, if there is one; $M$ then varies with
  frequency as measured;
\item otherwise from the \emph{nominal gain} $g_0$ at $f_n$ (the pulse-duration
  entry nearest the recorded pulse duration), assuming $g(f) = g_0 (f/f_n)^2$,
  as for a transducer of fixed effective area; then $g\lambda^2 =
  g_0(c/f_n)^2$, so $M$ is the same at every frequency and the conversion is a
  single offset.
\end{itemize}
Here the receive sensitivity comes from the <<gsrc>><<gval>>, with $c$ =
<<c>> m/s and $\rho$ = 1026 kg/m$^3$ (\texttt{--sound-speed}, \texttt{--rho}):
$10\log_{10}M$ = <<mdb>> dB re 1 W/µPa$^2$, so dB re 1 µPa/$\sqrt{\text{Hz}}$ =
dB re 1 W/Hz + <<off>> dB. The result is the on-axis plane-wave pressure that
would produce the measured power; for noise arriving from many directions,
the beam pattern weights each direction. \texttt{--units} selects which level
is plotted (\texttt{upa}, \texttt{watts} or \texttt{relative}).
""", gsrc=gsrc,
        gval=(f" ({d['gain']:.1f} dB at {d['f_nom'] / 1e3:g} kHz)"
              if gsrc == "nominal gain" else ""),
        c=f"{d['c']:.1f}", off=off_txt,
        mdb=(f"{np.min(db(M)):.1f} to {np.max(db(M)):.1f}"
             if np.ndim(M) else f"{db(M):.1f}")))

    # ---------------------------------------------------------- step 13
    stats_ = k.noise_summary(fa, psd_upa, lo, hi, d["f_nom"], 1 / 512e-6)
    T.append(fill(r"""
\section{Noise summary values}
\label{sec:summary}
\codestep{Step 13}
In passive mode, the EK80 software shows the noise spectrum on the
Diagnostics $\rightarrow$ Noise tab ([KM] calls it the Noise page of the
Diagnostics dialog box). The same plot can also be shown in a layer of the
Numeric display, once a layer has been created there. The software summarises
the spectrum with three values, which the script computes from its PSD as
linear means (averages of power, not of dB), converted to dB afterwards:
\begin{description}
\item[Mean noise level] the mean over the summary band (with
  \texttt{--ek80-display}, over the whole spectrum);
\item[Estimated noise floor] the mean of the quietest 10\% of bins in the
  band;
\item[CW band noise] the mean over $1/(512\,\mu\text{s})$ = 1953 Hz centred
  on $f_n$ (\texttt{--cw-noise-bandwidth}).
\end{description}
The summary band is the transmit band for LFM pulses (<<lo>>--<<hi>> kHz
here); for a CW pulse it is the nominal pulse bandwidth $f \pm 1/(2\tau)$.

\fig{<<f>>}{The noise summary values in dB re 1 µPa/$\sqrt{\text{Hz}}$.}
""", lo=f"{lo / 1e3:g}", hi=f"{hi / 1e3:g}",
        f=fig_summary(F, d, fa, psd_upa, stats_)))

    # ---------------------------------------------------------- CI
    conv = float(np.mean(db(scale)) + np.mean(upa_minus_w_db))
    fname, rows, cover = fig_ci(F, d, start, conv)
    table = "\n".join(f"{n} & {nu:.1f} & {a:+.2f} & {b:+.2f} \\\\"
                      for n, nu, a, b in rows)
    T.append(fill(r"""
\section{Number of segments and confidence interval}
\label{sec:ci}
\codestep{Step 6 (\texttt{channel\_psd}, \texttt{equivalent\_dof}) and
\texttt{confidence\_factors}}
For complex Gaussian noise, each periodogram bin is distributed as
$S(f)\,\chi^2_2/2$, so the mean of $N$ \emph{independent} periodograms is
distributed as $S(f)\,\chi^2_\nu/\nu$ with $\nu = 2N$. Overlapping segments of
the same signal are correlated, which lowers $\nu$. With $K_g$ segments taken
from signal $g$ (one signal per ping, or per ping and sector with
\texttt{each}), [W67] and [PW93] give the equivalent degrees of freedom
\begin{equation}
  \nu = \frac{2N^2}{\sum_g\Bigl[K_g + 2\sum_{m=1}^{K_g-1}(K_g-m)\,\rho(m)^2\Bigr]},
  \qquad
  \rho(m) = \frac{\sum_n w[n]\,w[n+mR]}{\sum_n w[n]^2},
\end{equation}
where $R = L - \text{noverlap}$ is the step between segments and
$N = \sum_g K_g$. The $(1-a)$ confidence interval is
\begin{equation}
  \left[\frac{\nu\,\hat S}{\chi^2_{\nu}(1-a/2)},\;
        \frac{\nu\,\hat S}{\chi^2_{\nu}(a/2)}\right],
\end{equation}
a constant offset in dB at every frequency and in every unit. It is shaded
on every plot (\texttt{--confidence}, default 0.95), and $N$ is shown in the
titles. \texttt{--n-windows N} fixes $N$, so that files are compared at the
same uncertainty. For a Hann window with 50\% overlap, $\nu \approx 1.9N$:

\begin{center}\begin{tabular}{rrrr}\toprule
$N$ & $\nu$ & 95\% lower (dB) & 95\% upper (dB) \\ \midrule
<<table>>
\bottomrule\end{tabular}\end{center}

As a check, Figure~\ref{fig:ci}b compares the PSD from the first 10 segments
($\nu$ = <<nu10>>) with the PSD from the whole file ($N$ = <<nall>>). The
whole-file PSD lies inside the 95\% interval in <<cband>>\% of the bins in the
transmit band (<<call>>\% of all bins). A fraction well below 95\% indicates
that the noise changed between the first segments and the rest of the file, or
that the bins are not independent; the interval accounts only for the random
error of the estimate, not for non-stationary noise, correlation between
sectors with \texttt{each}, or errors in the gain and impedance.

\begin{figure}[H]\centering\includegraphics[width=\linewidth]{<<f>>}
\caption{(a) The 95\% confidence limits against $N$. (b) The PSD from 10
segments with its interval, and from the whole file.}\label{fig:ci}
\end{figure}
""", table=table, nu10=f"{cover['nu10']:.1f}", nall=cover["nall"],
        cband=f"{cover['band']:.0f}", call=f"{cover['all']:.0f}", f=fname))

    # ---------------------------------------------------------- EK80 display
    # A single receive sensitivity for the comparison: M itself for the
    # nominal gain, or its mean in dB for a calibrated gain; and the one from
    # the nominal gain, which --ek80-display always uses.
    M_single = float(10 ** (np.mean(db(M)) / 10))
    M_nominal = (k.receive_sensitivity(d["gain"], d["f_nom"], d["c"], 1026.0)
                 if d["gain"] is not None and d["f_nom"] else M_single)
    fname, df, fa2, spec = fig_ek80(F, d, start, M_single, M_nominal)
    st_all = k.noise_summary(fa2, spec, lo, hi, d["f_nom"], 1 / 512e-6,
                             mean_over_all=True)
    st_band = k.noise_summary(fa2, spec, lo, hi, d["f_nom"], 1 / 512e-6)
    ml_all = db(st_all["Mean noise level"])
    ml_band = db(st_band["Mean noise level"])
    ml_dbmean = float(np.mean(db(spec)))
    frac = 100 * np.mean((fa2 >= lo) & (fa2 <= hi))
    w = k.signal.get_window("hann", k.EK80_POINTS)
    enbw = k.EK80_POINTS * np.sum(w ** 2) / np.sum(w) ** 2
    T.append(fill(r"""
\section{Matching the EK80 Diagnostics $\rightarrow$ Noise tab
  (\texttt{--ek80-display})}
\label{sec:ek80}
\codestep{Steps 6, 11 and 13 (the \texttt{args.ek80\_display} branches)}
Comparing the script with spectra published by the EK80 software (README.md
describes the comparison) showed that the Noise tab uses conventions that
differ from those of the default PSD. \texttt{--ek80-display} applies them, so
that the two can be compared directly.

\textbf{Power per hertz and power per spectral point.} The default PSD
$S(f)$ is a \emph{density}: power per hertz, with levels $L_{\text{Hz}}$ in
dB re 1 µPa/$\sqrt{\text{Hz}}$ (equivalently dB re 1 µPa$^2$/Hz). The power in
a band of width $BW$ is $\int S\,df \approx S\,BW$, so, as for spectrum level
and band level in acoustics, the level in that band is
\begin{equation}
  L_{BW} = L_{\text{Hz}} + 10\log_{10}(BW).
  \label{eq:band}
\end{equation}
Each point of an $L$-point spectrum stands for a bin of width
$BW = \Delta f = f_s/L$, and the bin powers $S(f_k)\,\Delta f$ add up exactly
to the total mean power (Parseval's theorem). The EK80 Noise tab shows this
\emph{power per spectral point}, with $L$ = 1000:
\begin{equation}
  L_{\text{EK80}} = L_{\text{Hz}} + 10\log_{10}(BW), \qquad
  BW = \Delta f = \frac{f_s}{1000},
  \label{eq:ek80}
\end{equation}
that is $L_{\text{Hz}} + 10\log_{10}(f_s/1000)$, which is <<add>> dB here
($\Delta f$ = <<df>> Hz). Its unit is dB re 1 µPa, although the software labels
it dB re 1 µPa/$\sqrt{\text{Hz}}$. Unlike a density, a level per point depends
on the resolution: for the same noise, twice as many points over the same
$f_s$ gives levels 3 dB lower, and a channel with a higher sample rate gives
higher levels. (With a Hann window the equivalent noise bandwidth of one bin
is <<enbw>>$\,\Delta f$, but $\Delta f$ is the bandwidth for which the points
add up to the total power, and it is the one that reproduced the EK80
values.)

\textbf{Mean noise level over the whole spectrum.} The EK80 software's Mean
noise level is ``the average value of all data points in the noise plot''
[KM]. The comparison showed that it is a \emph{linear} mean over all 1000
points: each level is converted to power, the powers are averaged, and the
mean is converted back to dB,
\begin{equation}
  \text{Mean noise level} = 10\log_{10}\Bigl(\frac{1}{1000}\sum_{k=1}^{1000}
    10^{L_k/10}\Bigr).
\end{equation}
``All data points'' includes those outside the transmit band, where the
receiver filter attenuates the noise (here <<frac>>\% of the points are in the
band). For this channel, the linear mean over the whole spectrum is
<<mlall>> dB re 1 µPa, the linear mean of the same points over the transmit
band only (the band the script uses without \texttt{--ek80-display}) is
<<mlband>> dB, and the mean of the dB values over
the whole spectrum, which the software does \emph{not} use, would be
<<mldb>> dB. The estimated noise floor and the CW band noise keep the
definitions of Section~\ref{sec:summary} but are computed from the
per-point spectrum.

\textbf{The other conventions.}
\begin{itemize}
\item \emph{1000-point segments}: the default in any case
  (Section~\ref{sec:welch}), so the spectrum has 1000 points across $f_s$,
  as on the Noise tab. With \texttt{--nperseg}, $BW$ in
  Eq.~\ref{eq:ek80} is still $f_s/1000$.
\item \emph{Sectors}: the PSDs of the sectors are averaged
  (\texttt{--beam-combine each}) rather than the complex samples; the two
  differ where the noise is correlated between sectors
  (Section~\ref{sec:sectors}).
\item \emph{Receive sensitivity}: always from the nominal gain, even when
  the file has a calibration table (Section~\ref{sec:upa}).
\item \emph{Pings}: the software shows one ping at a time; the script still
  averages all pings, or the first \texttt{--n-windows} segments.
\end{itemize}
With these conventions, the software's levels in the comparison were still a
constant 2.7 dB (ES200-7C) and 0.8 dB (ES70-18CD) above the script's; the
cause has not been found. The per-point levels depend on the sample rate and
are useful only for comparison with the EK80 software.

\fig{<<f>>}{The default PSD (power per hertz) and the \texttt{--ek80-display}
spectrum (power per spectral point), for all pings, with $z_{td}$ = 75
$\Omega$. Both use 1000-sample segments, so they have the same
resolution and show the same narrowband lines; they differ by the
$10\log_{10}(\Delta f)$ offset, the nominal gain and the sector
combination.}
""", add=f"{db(df):+.1f}", df=f"{df:.2f}", f=fname, enbw=f"{enbw:.2f}",
        frac=f"{frac:.0f}", mlall=f"{ml_all:.1f}", mlband=f"{ml_band:.1f}",
        mldb=f"{ml_dbmean:.1f}"))

    # ---------------------------------------------------------- final output
    out_png = os.path.join(outdir, "final.pdf")
    out_csv = os.path.join(outdir, "psd.csv")
    print("Running ekPSD for the final figure ...")
    with contextlib.redirect_stdout(io.StringIO()):
        # Run from the repository root with a relative path, so that the
        # figure title does not contain the user's directories.
        cwd = os.getcwd()
        os.chdir(ROOT)
        try:
            k.main([os.path.relpath(raw, ROOT), "--show-filter", "--out",
                    out_png, "--csv", out_csv, "--no-show"])
        finally:
            os.chdir(cwd)
    plt.close("all")
    with open(out_csv) as fh:
        head = "".join(fh.readline() for _ in range(4))
    head = "\n".join(line[:85] + (" ..." if len(line) > 85 else "")
                     for line in head.splitlines())
    T.append(fill(r"""
\section{The output}
\label{sec:output}
\codestep{Steps 14--17}
Finally the script prints the noise values, plots one axis per channel and,
with \texttt{--csv}, writes the plotted values. Figure~\ref{fig:final} is
the output of
\begin{verbatim}
ekPSD <<raw>> --show-filter --csv psd.csv
\end{verbatim}
The right-hand axis gives the PSD in dB re 1 W/Hz when the conversion is a
single offset.

\textbf{Linear units until the end.} Every step before this one works in
linear units, power or power per hertz, and each conversion is a
multiplication of the linear PSD:
\begin{center}
sample units$^2$/Hz
$\xrightarrow{\ \times\,\text{matched-load factor (Section~\ref{sec:watts})}\ }$
W/Hz
$\xrightarrow{\ \div\, M(f)\text{ (Section~\ref{sec:upa})}\ }$
µPa$^2$/Hz.
\end{center}
With \texttt{--ek80-display}, the PSD is then multiplied by the point spacing
$\Delta f = f_s/1000$ (Section~\ref{sec:ek80}), which turns power per hertz
into power per spectral point: W/Hz becomes W, and µPa$^2$/Hz becomes
µPa$^2$, so that a level in dB re 1 µPa/$\sqrt{\text{Hz}}$ becomes a level in
dB re 1 µPa. The noise summary values are means of this linear PSD
(Section~\ref{sec:summary}). Only then does the script take
$10\log_{10}$, to print the noise values, plot the PSD and write the CSV
file; the confidence limits are added as constant offsets in dB
(Section~\ref{sec:ci}). Averaging levels in dB instead would give a lower
value wherever the PSD varies.

The CSV file has one row per channel and frequency; its first
lines are (truncated on the right):
\begin{verbatim}
<<head>>
\end{verbatim}
The columns are the channel, the frequency in Hz, the PSD and its confidence
limits in dB in the plotted unit, the filter response as plotted (empty
without \texttt{--show-filter}), and, on every row, the unit, $N$, $\nu$, the
confidence level, nperseg, noverlap, the window and the sector combination.

\begin{figure}[H]\centering\includegraphics[width=\linewidth]{final.pdf}
\caption{Output of \texttt{ekPSD} for all channels of the file.}
\label{fig:final}\end{figure}
""", raw=os.path.relpath(raw, ROOT), head=head))

    # ---------------------------------------------------------- options
    T.append(r"""
\section{Command-line options}
\label{sec:options}
Each entry gives the help text printed by \texttt{ekPSD --help}, a note on
when to use the option, and an example.

""" + option_reference())

    # ---------------------------------------------------------- references
    T.append(r"""
\section*{References}
\addcontentsline{toc}{section}{References}
\begin{description}
\item[{[A24]}] Andersen, L. N., et al. (2024). Quantitative processing of
  broadband data as implemented in a scientific split-beam echosounder.
  \emph{Methods in Ecology and Evolution} 15(2), 317--328.
  doi:10.1111/2041-210X.14261
\item[{[LK16]}] Lunde, P., and Korneliussen, R. J. (2016). Power-budget
  equations and calibration factors for fish abundance estimation using
  scientific echo sounder and sonar systems. \emph{J. Mar. Sci. Eng.} 4(3),
  43. doi:10.3390/jmse4030043
\item[{[KM]}] Kongsberg. \emph{Simrad EK80 Reference Manual}, 395234/M,
  Diagnostics dialog box, Noise page.
\item[{[KI]}] Kongsberg. \emph{Simrad EK80 Interface Specifications},
  463229/F, raw file datagrams.
\item[{[W67]}] Welch, P. D. (1967). The use of fast Fourier transform for the
  estimation of power spectra. \emph{IEEE Trans. Audio Electroacoust.} 15(2),
  70--73. doi:10.1109/TAU.1967.1161901
\item[{[PW93]}] Percival, D. B., and Walden, A. T. (1993). \emph{Spectral
  Analysis for Physical Applications}. Cambridge University Press, \S6.17.
\end{description}
Copies of [A24], [LK16], [KM] and [KI] are in \texttt{docs/}.
\end{document}
""")
    # In a typewriter font LaTeX turns "--" into a single dash; keep both.
    body = re.sub(r"\\texttt\{([^{}]*)\}",
                  lambda m: "\\texttt{" + m.group(1).replace("--", "-{}-")
                  + "}", "".join(T))
    return PREAMBLE + body


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rawfile", nargs="?", default=DEFAULT_RAW,
                    help="The EK80 .raw file to illustrate "
                         "(default data/DRIX08-D20260930-T145130-excerpt.raw).")
    ap.add_argument("--channel", default=None,
                    help="Part of the name of the channel to illustrate "
                         "(default: the first channel).")
    ap.add_argument("--out", default=DEFAULT_PDF,
                    help="The PDF to write (default docs/ekPSD_walkthrough.pdf).")
    ap.add_argument("--keep-build", default=None,
                    help="Build in this directory and keep the LaTeX source "
                         "and figures (default: a temporary directory).")
    args = ap.parse_args()
    if shutil.which("pdflatex") is None:
        sys.exit("pdflatex not found; install a TeX distribution.")
    raw = os.path.abspath(args.rawfile)

    tmp = None
    if args.keep_build:
        outdir = os.path.abspath(args.keep_build)
        os.makedirs(outdir, exist_ok=True)
    else:
        tmp = tempfile.TemporaryDirectory()
        outdir = tmp.name
    try:
        tex = build_document(raw, args.channel, outdir)
        with open(os.path.join(outdir, "walkthrough.tex"), "w") as fh:
            fh.write(tex)
        print("Running pdflatex ...")
        for _ in range(2):  # twice, for the contents and references
            r = subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
                 "walkthrough.tex"], cwd=outdir, capture_output=True,
                text=True)
            if r.returncode:
                hint = (f"source kept in {outdir}" if args.keep_build
                        else "rerun with --keep-build DIR to inspect it")
                sys.exit(r.stdout[-3000:] + f"\npdflatex failed; {hint}")
        shutil.copy(os.path.join(outdir, "walkthrough.pdf"), args.out)
        print(f"Saved {args.out}")
    finally:
        if tmp is not None:
            tmp.cleanup()


if __name__ == "__main__":
    main()
