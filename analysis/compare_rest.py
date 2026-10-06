"""
Compare the noise spectra that the EK80 software published through its REST
noise-spectrum subscription with the spectra computed by ek80_psd.py for the
same pings and the same range window, and plot three spectra per channel:

  1. "ek80_psd (per Hz)": the script's default output, a Welch PSD with
     256-sample segments in dB re 1 uPa^2/Hz (numerically dB re
     1 uPa/sqrt(Hz)).
  2. "EK80 software": the spectrum in the NoiseDatagram, with its 1000 points
     spread evenly over the frequency_limits of the datagram.
  3. "ek80_psd, EK80 conventions": the script's PSD with the conventions of
     the EK80 Noise page applied (as --ek80-display does): 1000-sample Welch
     segments, so that the resolution is fs/1000; the mean of the power
     spectra of the four sectors, each treated as a receiver with N_u = 1,
     instead of the complex mean of the sectors; the nominal gain with the
     (f/f_n)^2 scaling, even for a channel with a calibration table; and
     levels per bin of width fs/1000, that is the per-hertz PSD plus
     10*log10(fs/1000).

For each ping in the JSON-lines file written by ek80_rest_noise.py, the script
finds the ping with the same time in the .raw file and uses the samples
between the start and total range reported in the datagram. The received
power follows Eq. 13 of [A24] with z_td = 75 ohm, and the conversion to
pressure uses the calibrated gain if the channel has a calibration table and
the nominal gain otherwise (see the ek80_psd.py docstring). The script prints
the in-band mean and spread of each difference, checks how the software's
three values follow from its own spectrum, and saves analysis/rest_compare.png
with the last ping of each channel and the difference averaged over pings.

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
import ek80_psd as m  # noqa: E402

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
fig, axes = plt.subplots(len(channels), 2, figsize=(14, 4.2 * len(channels)), squeeze=False,
                         gridspec_kw={"width_ratios": [1.6, 1]})

for row, ch in zip(axes, channels):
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
    print(f"\n{name}: fs {fs:.0f} Hz, bin width fs/1000 = {fs/1000:.2f} Hz ({bin_db:+.2f} dB), "
          f"{'calibrated' if cal is not None else 'nominal'} gain")

    def level(k, i0, i1, nperseg, combine, use_cal=True):
        """Return (frequency, PSD in dB re 1 uPa^2/Hz) for ping k, samples i0:i1."""
        f, psd = m.channel_psd(x[k:k + 1], fs, nperseg, None, "hann", i0, i1, combine)
        f = m.absolute_frequency(f, fc, fs)
        o = np.argsort(f)
        f, psd = f[o], psd[o]
        p_w = psd * m.watts_scale(z_rx, Z_TD, 4, combine)
        off = (m.upa_offset_db_calibrated(f, cal, c, RHO) if cal is not None and use_cal
               else m.upa_offset_db(gain, fn, c, RHO))
        return f, 10 * np.log10(p_w) + off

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
        f1, L_hz = level(k, i0, i1, 256, "mean")
        f2, L_ek = level(k, i0, i1, m.EK80_POINTS, "each", use_cal=False)
        L_ek = L_ek + bin_db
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
        print(f"  ping {pn} ({str(times[k])[11:23]}), samples {i0}-{i1}: software minus script, "
              f"in band: per Hz {d_hz[inb].mean():+.2f} dB (std {d_hz[inb].std():.2f}); "
              f"EK80 conventions {d_ek[inb].mean():+.2f} dB (std {d_ek[inb].std():.2f})")
    chk = np.array(checks)
    print(f"  software's three values minus the same values recomputed from its spectrum "
          f"(mean over pings): mean noise {chk[:, 0].mean():+.2f}, floor {chk[:, 1].mean():+.2f}, "
          f"CW band {chk[:, 2].mean():+.2f} dB")

    # Left panel: the three spectra for the last ping.
    ax = row[0]
    ax.axvspan(band[0] / 1e3, band[1] / 1e3, color="0.92", zorder=0, label="transmit band")
    ax.plot(f1 / 1e3, L_hz, lw=0.9, label="ek80_psd (per Hz, 256-sample segments)")
    ax.plot(f_sw / 1e3, sw, lw=0.9, label="EK80 software (REST NoiseDatagram)")
    ax.plot(f2 / 1e3, L_ek, lw=0.9, ls="--",
            label=f"ek80_psd, EK80 conventions (per {fs/1000:.4g} Hz bin, 1000-sample "
                  f"segments, mean of sector spectra, nominal gain)")
    ax.set_xlim(f_sw[0] / 1e3, f_sw[-1] / 1e3)
    ax.set_title(f"{name}, ping {pn} ({str(times[k])[11:19]} UTC), {r['start_range']:g}-"
                 f"{r['total_range']:g} m", fontsize=9)
    ax.set_ylabel("dB re 1 $\\mu$Pa$^2$/Hz, or per bin for the\nsoftware and EK80 conventions")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="lower center")

    # Right panel: differences averaged over pings, within the transmit band.
    ax = row[1]
    Dh, De = np.mean(diffs_hz, axis=0), np.mean(diffs_ek, axis=0)
    ax.plot(f_sw[inb] / 1e3, Dh[inb], lw=0.8,
            label=f"software minus per Hz (mean {Dh[inb].mean():+.1f} dB)")
    ax.plot(f_sw[inb] / 1e3, De[inb], lw=0.8,
            label=f"software minus EK80 conventions (mean {De[inb].mean():+.1f} dB)")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_title(f"{name}: differences in the transmit band, mean over {len(diffs_hz)} pings",
                 fontsize=9)
    ax.set_ylabel("dB")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
for ax in axes[-1]:
    ax.set_xlabel("Frequency (kHz)")
fig.suptitle(RAW, fontsize=8)
fig.tight_layout()
fig.savefig(OUT, dpi=120)
print("saved", OUT)
