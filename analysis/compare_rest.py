"""
Compare the noise spectra that the EK80 software published through its REST
noise-spectrum subscription with the spectra computed by ekPSD.py for the
same pings and the same samples, and plot three spectra per channel:

  1. "EK80 software": the spectrum in the NoiseDatagram, with its 1000 points
     spread evenly over the frequency_limits of the datagram. The software
     labels it dB re 1 uPa/sqrt(Hz); the comparison shows that it is power
     per spectral point, in dB re 1 uPa, with the points Delta_f = fs/1000
     apart.
  2. "ekPSD": L_Hz(f), the script's PSD in dB re 1 uPa/sqrt(Hz), computed
     to match the
     software's processing as closely as is known: the same ping; the same
     samples, between the start and total range reported in the datagram;
     Welch segments of 1000 samples with a Hann window, so that the
     frequency resolution is fs/1000, as in the software; the mean of the
     power spectra of the four sectors, each treated as a receiver with
     N_u = 1; the received power of [A24] Eq. 13 with z_td = 75 ohm; and
     the nominal gain with the (f/f_n)^2 scaling, even for a channel with a
     calibration table.
  3. "ekPSD + 10*log10(fs/1000)": the same PSD converted to power per
     spectral point, in dB re 1 uPa, as the EK80 Diagnostics -> Noise tab reports it:

         L_EK80(f) = L_Hz(f) + 10*log10(Delta_f),   Delta_f = fs / 1000,

     where fs is the sample rate of the recorded samples and Delta_f is the
     spacing of the 1000 spectral points. This is the only
     difference between curves 2 and 3, and it is what
     ekPSD.py --ek80-display reports.

For each ping in the JSON-lines file written by ek80_rest_noise.py, the script
finds the ping with the same time in the .raw file. It prints the in-band
mean and spread of the differences, checks how the software's three values
follow from its own spectrum, and saves analysis/rest_compare.png with the
three spectra for the last ping of each channel.

Usage (from the project root):
    python analysis/compare_rest.py RAWFILE JSONL
"""
import json
import os
import sys

import echopype as ep
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ekPSD as m  # noqa: E402

RAW, JSONL = sys.argv[1], sys.argv[2]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rest_compare.png")
Z_TD, RHO = 75.0, 1026.0

# Read the datagrams, keeping one per channel and ping (each arrives twice).
recs = {}
for line in open(JSONL):
    r = json.loads(line)
    if r["spectrum"]:
        recs[(r["channel"], r["ping_number"])] = r

ed = ep.open_raw(RAW, sonar_model="EK80")
vend = ed["Vendor_specific"]
ds = next(m.iter_beam_groups(ed))
c = m.sound_speed(ed)
channels = [ch for ch in ds.channel.values if any(k[0] == ch for k in recs)]
fig, axes = plt.subplots(len(channels), 1, figsize=(10, 4.2 * len(channels)), squeeze=False)

for ax, ch in zip(axes[:, 0], channels):
    da = m.get_complex(ds).sel(channel=ch).transpose("ping_time", "beam", "range_sample")
    x, times = da.values, da.ping_time.values
    fs = 1 / m.retrieve_scalar_per_channel_by_name(ds, "sample_interval", ch)
    fc = m.centre_frequency(ds, ch)
    fn = m.retrieve_scalar_per_channel_by_name(ds, "frequency_nominal", ch)
    z_rx = m.retrieve_scalar_per_channel_by_name(vend, "impedance_transceiver", ch)
    cal = m.calibration_table(vend, ch)
    gain = m.nominal_gain_db(vend, ds, ch)
    band = m.summary_band(ds, ch)
    bin_db = 10 * np.log10(fs / m.EK80_POINTS)
    name = str(ch).split()[-1]
    print(f"\n{name}: fs {fs:.0f} Hz, point spacing fs/1000 = {fs/1000:.2f} Hz ({bin_db:+.2f} dB), "
          f"nominal gain {gain:.2f} dB"
          + (" (a calibration table is present but not used)" if cal is not None else ""))

    def level(k, i0, i1, nperseg, combine, use_cal=True):
        """Return (frequency, PSD in dB re 1 uPa/sqrt(Hz)) for ping k, samples i0:i1.

        The defaults of the call below are those described in the ekPSD
        README; the arguments are kept so that alternatives can be tested.
        """
        f, psd, _, _ = m.channel_psd(x[k:k + 1], fs, nperseg, None, "hann",
                                     i0, i1, combine)
        f = m.absolute_frequency(f, fc, fs)
        o = np.argsort(f)
        f, psd = f[o], psd[o]
        p_w = psd * m.watts_scale(z_rx, Z_TD, 4, combine)
        # The receive sensitivity M in W/uPa^2; p_a^2 = P / M.
        M = (m.receive_sensitivity_calibrated(f, cal, c, RHO)
             if cal is not None and use_cal
             else m.receive_sensitivity(gain, fn, c, RHO))
        return f, 10 * np.log10(p_w / M)

    diffs_hz, diffs_ek, checks = [], [], []
    for (_, pn) in sorted(k for k in recs if k[0] == ch):
        r = recs[(ch, pn)]
        t = np.datetime64(r["ping_time"].replace("+00:00", ""))
        k = int(np.argmin(np.abs(times - t)))
        i0 = int(round(2 * r["start_range"] * fs / c))
        i1 = int(round(2 * r["total_range"] * fs / c))
        sw = np.array(r["spectrum"])
        f_sw = np.linspace(*r["frequency_limits"][:2], sw.size)
        inb = (f_sw >= band[0]) & (f_sw <= band[1])
        # Curve 2: per hertz, with the same processing as the software.
        f1, L_hz = level(k, i0, i1, m.EK80_POINTS, "each", use_cal=False)
        # Curve 3: the same PSD as power per spectral point, Delta_f = fs/1000.
        f2, L_ek = f1, L_hz + bin_db
        n_samples = i1 - i0
        d_hz = sw - np.interp(f_sw, f1, L_hz)
        d_ek = sw - np.interp(f_sw, f2, L_ek)
        diffs_hz.append(d_hz)
        diffs_ek.append(d_ek)
        # The software's three values, recomputed from its own spectrum.
        lin = 10 ** (sw / 10)
        quiet = np.sort(sw[inb])[:max(1, int(round(0.1 * inb.sum())))]
        cw = np.abs(f_sw - fn) <= 1 / 512e-6 / 2
        checks.append((r["mean_noise_spectrum"] - 10 * np.log10(lin.mean()),
                       r["avg_noise_floor"] - quiet.mean(),
                       r["cw_avg_noise_floor"] - 10 * np.log10(lin[cw].mean())))
        print(f"  ping {pn} ({str(times[k])[11:23]}), samples {i0}-{i1} ({n_samples}): "
              f"software minus script, in band: per Hz {d_hz[inb].mean():+.2f} dB "
              f"(std {d_hz[inb].std():.2f}); corrected {d_ek[inb].mean():+.2f} dB "
              f"(std {d_ek[inb].std():.2f})")
    chk = np.array(checks)
    print(f"  software's three values minus the same values recomputed from its spectrum "
          f"(mean over pings): mean noise {chk[:, 0].mean():+.2f}, floor {chk[:, 1].mean():+.2f}, "
          f"CW band {chk[:, 2].mean():+.2f} dB")

    # The three spectra for the last ping.
    df = f"{fs / m.EK80_POINTS:.4g} Hz"
    ax.axvspan(band[0] / 1e3, band[1] / 1e3, color="0.92", zorder=0, label="transmit band")
    ax.plot(f_sw / 1e3, sw, lw=0.9, color="tab:orange",
            label=f"EK80 software: dB re 1 $\\mu$Pa per spectral point, $\\Delta f$ = {df} "
                  f"(labelled dB re 1 $\\mu$Pa/$\\sqrt{{Hz}}$)")
    ax.plot(f1 / 1e3, L_hz, lw=0.9, color="tab:blue",
            label="ekPSD: dB re 1 $\\mu$Pa/$\\sqrt{Hz}$")
    ax.plot(f2 / 1e3, L_ek, lw=0.9, ls="--", color="tab:green",
            label=f"ekPSD + 10$\\log_{{10}}$($f_s$/1000) = {bin_db:+.2f} dB: "
                  f"dB re 1 $\\mu$Pa per spectral point, $\\Delta f$ = {df}")
    ax.set_xlim(f_sw[0] / 1e3, f_sw[-1] / 1e3)
    ax.set_title(f"{name}, ping {pn} ({str(times[k])[11:19]} UTC), {r['start_range']:g}-"
                 f"{r['total_range']:g} m ({n_samples} samples per sector), "
                 f"fs = {fs/1e3:.4g} kHz", fontsize=9)
    ax.set_ylabel("dB")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower center")
axes[-1, 0].set_xlabel("Frequency (kHz)")
fig.suptitle(RAW, fontsize=8)
fig.tight_layout()
fig.savefig(OUT, dpi=120)
print("saved", OUT)
