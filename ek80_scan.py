#!/usr/bin/env python3
"""
Scan a directory tree of Simrad EK80 .raw files and report which files
contain passive-mode pings.

Usage:
    ek80-scan /path/to/data
    ek80-scan /path/to/data --all
    ek80-scan /path/to/data --csv scan.csv
    ek80-scan /path/to/data --min-range 300

How it works
------------
An EK80 .raw file is a sequence of datagrams. Each datagram starts with a
4-byte little-endian length, followed by a 4-character type, an 8-byte
timestamp and the payload, and ends with a repeat of the length [KI]. The
length counts the type, timestamp and payload. The scanner reads only the
16-byte header of each datagram, reads the payload of the XML0 datagrams
and the 140-byte header of the RAW3 sample datagrams, and skips over all
other bytes, including the sample values. A file of 100 MB is therefore
scanned in a fraction of a second.

In the files examined during development, the EK80 writes one Parameter XML
datagram before each ping's sample datagram (RAW3), and that Parameter
datagram contains one <Channel> element for the pinging channel; the
counts below agree with the ping counts that echopype reports. The scanner
counts
these elements by channel, by ChannelMode and by PulseForm. [KI] defines
the two attributes on the Initial Parameter XML datagram page: ChannelMode
0 indicates active mode and 1 indicates passive mode, and PulseForm 0
indicates CW and 1 indicates LFM up. Other values are reported as numbers.

By default, the scanner lists only the files that contain at least one
passive ping, and it marks files in which a channel has both active and
passive pings. With --all, it lists every file.

Recorded range
--------------
The header of each RAW3 sample datagram [KI] contains the channel ID, the
number of the first sample (Offset) and the number of samples (Count). The
scanner takes the sample interval and the sound speed from the most recent
Parameter datagram for the same channel and reports, for each channel, the
largest recorded range, (Offset + Count) * SampleInterval * SoundVelocity / 2.
This is the range from the transducer to the last recorded sample, using the
sound speed stored with the ping. With --min-range, the scanner lists only
the files in which at least one channel with passive pings was recorded to
that range or beyond.

References
----------
[KI]  Kongsberg. Simrad EK80 Interface Specifications, 463229/F, raw file
      datagrams (Parameter XML datagram and RAW3 sample datagram). A copy is
      in the docs/ directory.
      https://www.kongsbergdiscovery.online/ek80/interface_en/default.html

Copyright (c) 2026, Val E. Schmidt and the University of New Hampshire.
BSD 3-Clause License; see LICENSE.
"""

import argparse
import csv
import os
import re
import struct
import sys
from collections import defaultdict

# Meanings of ChannelMode and PulseForm, as defined on the Initial Parameter
# XML datagram page of the EK80 interface specification [KI].
CHANNEL_MODES = {0: "active", 1: "passive"}
PULSE_FORMS = {0: "CW", 1: "LFM"}

# Matches one <Channel .../> element and captures its attribute text.
CHANNEL_RE = re.compile(r"<Channel\s+([^>]*?)/?>")
# Matches one name="value" attribute.
ATTR_RE = re.compile(r'(\w+)="([^"]*)"')


# Size of the fixed part of a RAW3 payload: ChannelID[128], Datatype (short),
# Spare[2], Offset (long) and Count (long) [KI].
RAW3_HEADER = struct.Struct("<128sh2sii")


def iter_datagrams(path):
    """Yield the XML0 and RAW3 datagrams of an EK80 .raw file.

    For an XML0 datagram, the function yields ("XML0", text). For a RAW3
    datagram, it yields ("RAW3", (channel_id, offset, count)) from the
    header and skips the sample values. Other datagrams are skipped. The
    function stops at the end of the file, or at the first datagram whose
    length is too small to be valid, which indicates a truncated or corrupt
    file.
    """
    with open(path, "rb") as f:
        while True:
            header = f.read(16)
            if len(header) < 16:
                return
            length = struct.unpack("<i", header[:4])[0]
            dtype = header[4:8]
            # The length covers the 4-byte type, the 8-byte timestamp and
            # the payload, so it must be at least 12.
            if length < 12:
                return
            payload = length - 12
            if dtype == b"XML0":
                yield "XML0", f.read(payload).decode("utf-8", errors="replace")
            elif dtype == b"RAW3" and payload >= RAW3_HEADER.size:
                raw_id, _, _, offset, count = RAW3_HEADER.unpack(
                    f.read(RAW3_HEADER.size))
                channel_id = raw_id.split(b"\0", 1)[0].decode(
                    "utf-8", errors="replace").strip()
                yield "RAW3", (channel_id, offset, count)
                f.seek(payload - RAW3_HEADER.size, os.SEEK_CUR)
            else:
                f.seek(payload, os.SEEK_CUR)
            # Skip the trailing copy of the length.
            f.seek(4, os.SEEK_CUR)


def scan_file(path):
    """Return per-channel ping statistics for one .raw file.

    The result maps each channel ID to a dictionary that holds the number of
    pings in each channel mode ("modes") and in each pulse form ("forms"),
    the sets of transmit bands and pulse durations seen ("bands",
    "durations"), and the largest recorded range in metres ("max_range",
    or 0 if it could not be computed). Only Parameter XML datagrams are
    counted, so each count is a number of pings.
    """
    stats = defaultdict(lambda: {"modes": defaultdict(int),
                                 "forms": defaultdict(int),
                                 "bands": set(), "durations": set(),
                                 "max_range": 0.0})
    # The most recent Parameter attributes of each channel, used to convert
    # the sample count of the following RAW3 datagram to a range.
    last_params = {}
    for dtype, content in iter_datagrams(path):
        if dtype == "RAW3":
            ch, offset, count = content
            attrs = last_params.get(ch, {})
            try:
                dt = float(attrs["SampleInterval"])
                c = float(attrs["SoundVelocity"])
            except (KeyError, ValueError):
                continue
            rng = (offset + count) * dt * c / 2
            stats[ch]["max_range"] = max(stats[ch]["max_range"], rng)
            continue
        xml = content
        # The Initial Parameter datagram also contains <Channel> elements, but
        # it does not correspond to a ping, so only <Parameter> is counted.
        if "<Parameter>" not in xml:
            continue
        for attr_text in CHANNEL_RE.findall(xml):
            attrs = dict(ATTR_RE.findall(attr_text))
            ch = attrs.get("ChannelID", "unknown channel")
            last_params[ch] = attrs
            s = stats[ch]
            s["modes"][_label(attrs.get("ChannelMode"), CHANNEL_MODES)] += 1
            s["forms"][_label(attrs.get("PulseForm"), PULSE_FORMS)] += 1
            # CW pings may give a single Frequency instead of a start and
            # stop frequency.
            f0 = attrs.get("FrequencyStart", attrs.get("Frequency"))
            f1 = attrs.get("FrequencyEnd", attrs.get("Frequency"))
            if f0 and f1:
                s["bands"].add((float(f0), float(f1)))
            if attrs.get("PulseDuration"):
                s["durations"].add(float(attrs["PulseDuration"]))
    return stats


def _label(value, names):
    """Return the name for a numeric attribute value, or the value itself."""
    try:
        return names.get(int(value), f"value {value}")
    except (TypeError, ValueError):
        return "missing"


def describe_channel(s):
    """Return a one-line description of a channel's pings for the report."""
    modes = ", ".join(f"{n} {m}" for m, n in sorted(s["modes"].items()))
    forms = "/".join(sorted(s["forms"]))
    bands = ", ".join(f"{a/1e3:g}-{b/1e3:g} kHz" if a != b else f"{a/1e3:g} kHz"
                      for a, b in sorted(s["bands"])) or "band n/a"
    durs = ", ".join(f"{d*1e3:g} ms" for d in sorted(s["durations"])) or "n/a"
    rng = f"range to {s['max_range']:.0f} m" if s["max_range"] else "range n/a"
    return f"{modes} pings; {forms}; {bands}; pulse {durs}; {rng}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("directory",
                    help="The directory to search, including subdirectories, "
                         "for .raw files.")
    ap.add_argument("--all", action="store_true",
                    help="List every file, not only those with passive pings.")
    ap.add_argument("--min-range", type=float, default=None,
                    help="List only files in which a channel with passive "
                         "pings was recorded to at least this range in "
                         "metres.")
    ap.add_argument("--csv", default=None,
                    help="Also write one row per file and channel to this CSV "
                         "file.")
    args = ap.parse_args()

    paths = sorted(
        os.path.join(root, name)
        for root, _, names in os.walk(args.directory)
        for name in names
        if name.lower().endswith(".raw") and not name.startswith("._")
    )
    if not paths:
        sys.exit(f"No .raw files found under {args.directory}")

    rows = []
    n_passive = n_mixed = n_failed = n_listed = 0
    for path in paths:
        rel = os.path.relpath(path, args.directory)
        try:
            stats = scan_file(path)
        except OSError as e:
            print(f"{rel}: could not be read ({e})")
            n_failed += 1
            continue

        has_passive = any(s["modes"].get("passive") for s in stats.values())
        # A file is mixed if any channel has both active and passive pings.
        mixed = any(s["modes"].get("passive") and s["modes"].get("active")
                    for s in stats.values())
        n_passive += has_passive
        n_mixed += mixed

        # With --min-range, a file qualifies only if a channel with passive
        # pings reaches that range.
        long_enough = args.min_range is None or any(
            s["modes"].get("passive") and s["max_range"] >= args.min_range
            for s in stats.values())
        n_listed += bool(has_passive and long_enough)

        if (has_passive and long_enough) or args.all:
            tag = " [mixed active/passive]" if mixed else ""
            if not stats:
                tag = " [no Parameter datagrams found]"
            print(f"{rel}{tag}")
            for ch, s in sorted(stats.items()):
                print(f"    {ch}: {describe_channel(s)}")

        for ch, s in sorted(stats.items()):
            rows.append({
                "file": rel, "channel": ch,
                "passive_pings": s["modes"].get("passive", 0),
                "active_pings": s["modes"].get("active", 0),
                "pulse_forms": "/".join(sorted(s["forms"])),
                "bands_khz": ";".join(f"{a/1e3:g}-{b/1e3:g}"
                                      for a, b in sorted(s["bands"])),
                "pulse_durations_ms": ";".join(f"{d*1e3:g}"
                                               for d in sorted(s["durations"])),
                "max_range_m": round(s["max_range"], 1),
            })

    print(f"\nScanned {len(paths)} files: {n_passive} contain passive pings, "
          f"{n_mixed} of them mixed with active pings"
          + (f", {n_failed} could not be read." if n_failed else "."))
    if args.min_range is not None:
        print(f"{n_listed} files have passive pings recorded to at least "
              f"{args.min_range:g} m.")

    if args.csv:
        with open(args.csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["file"])
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote {args.csv}")


if __name__ == "__main__":
    main()
