"""
Compute candidate definitions of the EK80 "Noise Estimate" ping by ping for
several passive-mode files, so that they can be compared with the values the
EK80 software displayed at a given playback time.

For each channel, the script computes the received power into a matched
load (Andersen et al. 2024, Eq. 13) from the sector-mean complex samples
(Eq. 8), with z_rx read from the file and z_td = 75 ohm (the echopype
default). For LFM pings it uses the pulse-compressed samples (Eq. 7), built
with echopype's transmit replica. For CW pings it computes the power both
with and without pulse compression, because echopype does not compress CW
data. Samples before the end of the start-of-ping burst, plus two replica
lengths, are excluded. For every ping, the script prints the ping time, the
linear mean of the power and the mean of the per-sample power in dB.

Usage (from the project root):
    python analysis/ne_multi.py FILE [FILE ...]
"""
import sys

import echopype as ep
import echopype.calibrate.ek80_complex as e
import numpy as np

import ek80_psd as m

Z_TD = 75.0


def db(x):
    """Return 10*log10(x)."""
    return 10 * np.log10(x)


for path in sys.argv[1:]:
    ed = ep.open_raw(path, sonar_model="EK80")
    vend = ed["Vendor_specific"]
    coeff = e.get_filter_coeff(vend)
    print(f"\n=== {path}")
    for beam in m.iter_beam_groups(ed):
        bs = beam["backscatter_r"] + 1j * beam["backscatter_i"]
        types = set(np.asarray(beam["transmit_type"].values).astype(str).ravel())
        mode = "CW" if types <= {"CW", "nan"} else "BB"
        tx, _ = e.get_transmit_signal(beam, coeff, mode,
                                      vend["receiver_sampling_frequency"])
        # Pulse-compress each sector and normalise by ||y_mf||^2 (Eq. 7).
        pc = e.compress_pulse(backscatter=bs, chirp=tx) / e.get_norm_fac(chirp=tx)
        for ch in beam.channel.values:
            z_rx = m.retrieve_scalar_per_channel_by_name(vend, "impedance_transceiver", ch)
            # Impedance factor of Eq. 13, including the 1/(2*sqrt(2))^2 term.
            k = (abs(z_rx + Z_TD) / z_rx) ** 2 / Z_TD / 8
            x = bs.sel(channel=ch).transpose("ping_time", "beam", "range_sample")
            n_u = x.sizes["beam"]
            nmf = len(tx[ch])
            s0 = m.pulse_end_sample(x.values) + 2 * nmf
            # Average the complex samples over the sectors (Eq. 8) and convert
            # to power with Eq. 13, with and without pulse compression.
            y_pc = pc.sel(channel=ch).mean(dim="beam").transpose(
                "ping_time", "range_sample").values[:, s0:]
            y_raw = x.mean(dim="beam").values[:, s0:]
            print(f"  {ch}: {mode}, N_u = {n_u}, z_rx = {z_rx:.0f} ohm, "
                  f"replica {nmf} samples, first sample used {s0}")
            print("    ping time (UTC)            compressed: lin   dB-mean"
                  "   uncompressed: lin   dB-mean")
            for t, a, b in zip(x.ping_time.values, y_pc, y_raw):
                pa = n_u * np.abs(a) ** 2 * k
                pb = n_u * np.abs(b) ** 2 * k
                pa = pa[np.isfinite(pa) & (pa > 0)]
                pb = pb[np.isfinite(pb) & (pb > 0)]
                if not pa.size:
                    continue
                print(f"    {str(t)[:23]}   {db(pa.mean()):8.1f} "
                      f"{db(pa).mean():8.1f}          {db(pb.mean()):8.1f} "
                      f"{db(pb).mean():8.1f}")
