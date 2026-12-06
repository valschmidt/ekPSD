#!/usr/bin/env python3
"""
Write a smaller copy of a Simrad EK80 .raw file: its first few pings, each
cut to the first part of its range.

An EK80 .raw file is a sequence of datagrams [KI]: each starts with a 4-byte
little-endian length, then a 4-character type, an 8-byte time and the
payload, and ends with a repeat of the length. This script copies them in
order and changes only the RAW3 (sample) datagrams:

* it stops before the ping after the last one to keep, that is before the
  XML0 PingSequence and Parameter datagrams that precede that ping's first
  RAW3 datagram;
* it keeps the first `duration` seconds of samples of every RAW3 datagram,
  using the SampleInterval of the channel's latest XML0 Parameter datagram,
  and sets the datagram's Count and length to match.

The samples of a RAW3 datagram are stored sample by sample (all sectors and
values of one sample, then the next), so the first n samples are its first
n * bytes-per-sample bytes. All other datagrams (configuration, filters,
environment, NMEA, motion) are copied unchanged, so the excerpt reads like
the original. The size of the excerpt is roughly

    pings * duration * sum over channels of (fs * bytes per sample)

Usage:
    python tools/raw_excerpt.py original.raw excerpt.raw --pings 3 --duration 0.2

Reference:
    [KI] Kongsberg, Simrad EK80 Interface Specifications, 463229/F.
"""
import argparse
import re
import struct

# RAW3 datagram, after the length: type (4), time (8), ChannelID (128),
# Datatype (int16), spare (2), Offset (int32), Count (int32), then samples.
RAW3_CHANNEL = slice(12, 140)
RAW3_DATATYPE = slice(140, 142)
RAW3_COUNT = slice(148, 152)
RAW3_HEADER = 152


def datagrams(data):
    """Yield (offset, type, body) for each datagram; body excludes the lengths."""
    i = 0
    while i < len(data):
        (n,) = struct.unpack("<i", data[i:i + 4])
        body = data[i + 4:i + 4 + n]
        (n_end,) = struct.unpack("<i", data[i + 4 + n:i + 8 + n])
        if n_end != n:
            raise ValueError(f"datagram at byte {i}: lengths {n} and {n_end} differ")
        yield i, body[:4].decode("latin1"), body
        i += 8 + n


def bytes_per_sample(datatype):
    """Bytes per sample of a RAW3 datagram, from its Datatype field [KI]."""
    n_complex = (datatype >> 8) & 0x7
    if datatype & 0x8:                    # ComplexFloat32
        return 8 * n_complex
    if datatype & 0x4:                    # ComplexFloat16
        return 4 * n_complex
    return 2 * bool(datatype & 0x1) + 2 * bool(datatype & 0x2)  # power, angle


def pack(body):
    return struct.pack("<i", len(body)) + body + struct.pack("<i", len(body))


def excerpt(data, n_pings, duration):
    """Return the excerpt of the .raw file `data` and a summary per channel."""
    out = []                # datagrams written, as (type, bytes)
    interval = {}           # channel -> SampleInterval in s
    pings = {}              # channel -> RAW3 datagrams kept
    summary = {}
    for _, kind, body in datagrams(data):
        if kind == "XML0":
            text = body[12:].decode("utf-8", "replace")
            for ch, dt in re.findall(
                    r'<Channel ChannelID="([^"]+)"[^>]*SampleInterval="([^"]+)"', text):
                interval[ch] = float(dt)
            # Mark the per-ping datagrams, which may have to be dropped.
            per_ping = re.search(r"<(PingSequence|Parameter)\b", text) is not None
            out.append((kind, per_ping, pack(body)))
            continue
        if kind != "RAW3":
            out.append((kind, False, pack(body)))
            continue
        ch = body[RAW3_CHANNEL].split(b"\0")[0].decode("latin1")
        if pings.get(ch, 0) >= n_pings:
            # The first datagram of a ping not kept: drop the PingSequence and
            # Parameter datagrams just before it, and everything after.
            while out and out[-1][0] == "XML0" and out[-1][1]:
                out.pop()
            break
        pings[ch] = pings.get(ch, 0) + 1
        (datatype,) = struct.unpack("<h", body[RAW3_DATATYPE])
        (count,) = struct.unpack("<i", body[RAW3_COUNT])
        bps = bytes_per_sample(datatype)
        if ch not in interval:
            raise ValueError(f"{ch}: no SampleInterval before its first RAW3 datagram")
        keep = min(count, int(round(duration / interval[ch])))
        new = (body[:RAW3_COUNT.start] + struct.pack("<i", keep)
               + body[RAW3_HEADER:RAW3_HEADER + keep * bps])
        out.append((kind, False, pack(new)))
        s = summary.setdefault(ch, dict(pings=0, samples=keep, of=count,
                                        fs=1 / interval[ch]))
        s["pings"] += 1
    return b"".join(d for _, _, d in out), summary


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rawfile", help="The EK80 .raw file to read.")
    ap.add_argument("out", help="The excerpt to write.")
    ap.add_argument("--pings", type=int, default=3,
                    help="The number of pings to keep, from the start (default 3).")
    ap.add_argument("--duration", type=float, default=0.2,
                    help="The length of each ping to keep, in seconds from the "
                         "first sample (default 0.2).")
    args = ap.parse_args()
    with open(args.rawfile, "rb") as fh:
        data = fh.read()
    new, summary = excerpt(data, args.pings, args.duration)
    with open(args.out, "wb") as fh:
        fh.write(new)
    for ch, s in summary.items():
        print(f"{ch}: {s['pings']} pings, {s['samples']} of {s['of']} samples "
              f"({s['samples'] / s['fs']:.3f} s at {s['fs'] / 1e3:g} kHz)")
    print(f"Wrote {args.out}: {len(new) / 1e6:.2f} MB (from {len(data) / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
