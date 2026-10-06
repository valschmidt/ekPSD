"""
Subscribe to the noise spectrum of every channel through the EK80 REST data
subscription interface and save each NoiseDatagram to a JSON-lines file.

The procedure follows "Adding a data subscription" in the EK80 Interface
Specifications (463229/F): create a noise-spectrum subscription per channel,
create a ZeroMQ communication endpoint, attach the subscriptions to it with
protobuf serialisation, and receive the messages with a ZeroMQ SUB socket.
The message layout is NoiseDatagram in sounder.proto (compiled with protoc
into sounder_pb2.py next to this script). The subscriptions and the endpoint
are always deleted when the script ends.

Usage:
    python ek80_rest_noise.py --host 192.168.8.238 --seconds 300 --out noise.jsonl
"""
import argparse
import datetime as dt
import json
import os
import sys
import time

import requests
import zmq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "ek80proto"))
import sounder_pb2  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--host", required=True)
ap.add_argument("--data-port", type=int, default=20034)
ap.add_argument("--range-start", type=float, default=10.0)
ap.add_argument("--range", type=float, default=150.0)
ap.add_argument("--seconds", type=float, default=300.0)
ap.add_argument("--out", required=True)
args = ap.parse_args()

CTRL = f"http://{args.host}:12345"
SUBS = f"http://{args.host}:12346"
EPOCH_1601 = dt.datetime(1601, 1, 1, tzinfo=dt.timezone.utc)


def call(method, url, **kw):
    """Make an HTTP request, print it, and fail on an error status."""
    r = requests.request(method, url, timeout=10, **kw)
    print(f"{method} {url.split(':', 2)[2]} -> {r.status_code} {r.text[:200]}", flush=True)
    r.raise_for_status()
    return r.json() if r.text else None


channels = call("GET", f"{CTRL}/api/sounder/ping-configuration/channel-list")
sub_ids, endpoint_id = {}, None
try:
    # Step 1: one noise-spectrum subscription per channel.
    for ch in channels:
        sub_ids[ch] = call("POST", f"{SUBS}/api/sounder/data-output/noise-spectrum-subscriptions", json={
            "channel-id": ch,
            "settings": {"range": args.range, "range-start": args.range_start,
                         "state-command": "start-noise-calculation", "layer-type": "surface"},
            "subscription-name": f"ekPSD noise {ch.split()[-1]}",
            "subscriber-name": "ekPSD"})
    # Step 2: a ZeroMQ endpoint that the EK80 software publishes on.
    endpoint_id = call("POST", f"{SUBS}/api/sounder/data-output/communication-end-points", json={
        "name": f"ekPSD-{args.data_port}", "configuration": f"tcp://{args.host}:{args.data_port}",
        "communication-type": "zero-mq"})
    # Step 3: attach each subscription to the endpoint, serialised as protobuf.
    for ch, sid in sub_ids.items():
        call("POST", f"{SUBS}/api/sounder/data-output/communication-end-points/{endpoint_id}/data-subscriptions",
             json={"subscription-id": sid, "data-serialization": "proto-buf"})
    # Confirm that the software lists the subscriptions on the endpoint.
    call("GET", f"{SUBS}/api/sounder/data-output/communication-end-points/{endpoint_id}/data-subscriptions")

    # Step 4: receive. The topic and the data arrive as separate frames.
    names = {sid: ch for ch, sid in sub_ids.items()}
    ctx = zmq.Context()
    sock = ctx.socket(zmq.SUB)
    sock.connect(f"tcp://{args.host}:{args.data_port}")
    sock.setsockopt(zmq.SUBSCRIBE, b"")
    sock.setsockopt(zmq.RCVTIMEO, 2000)
    print(f"listening on tcp://{args.host}:{args.data_port} for {args.seconds:g} s; press play now", flush=True)
    n, topic, t_end = 0, None, time.time() + args.seconds
    with open(args.out, "w") as out:
        while time.time() < t_end:
            try:
                frame = sock.recv()
            except zmq.Again:
                continue
            if frame.startswith(b"Noi") and len(frame) < 32:
                topic = frame
                continue
            msg = sounder_pb2.NoiseDatagram()
            try:
                msg.ParseFromString(frame)
            except Exception as exc:  # noqa: BLE001
                print(f"undecodable frame after topic {topic!r}: {len(frame)} bytes ({exc})")
                continue
            when = EPOCH_1601 + dt.timedelta(microseconds=msg.ping_time / 10)
            rec = {"channel": names.get(msg.subscription_id, str(msg.subscription_id)),
                   "topic": topic.decode() if topic else None,
                   "ping_number": msg.ping_number, "ping_time": when.isoformat(),
                   "data_source": msg.data_source, "start_range": msg.start_range,
                   "total_range": msg.total_range,
                   "error_status": sounder_pb2.NoiseError.Name(msg.error_status),
                   "mean_noise_spectrum": msg.mean_noise_spectrum,
                   "avg_noise_floor": msg.avg_noise_floor,
                   "cw_avg_noise_floor": msg.cw_avg_noise_floor,
                   "frequency_limits": list(msg.frequency_limits),
                   "spectrum": list(msg.spectrum)}
            out.write(json.dumps(rec) + "\n")
            out.flush()
            n += 1
            print(f"{rec['channel'].split()[-1]:13s} ping {msg.ping_number:5d} {when:%H:%M:%S.%f} "
                  f"{rec['error_status']:12s} mean {msg.mean_noise_spectrum:6.1f} floor "
                  f"{msg.avg_noise_floor:6.1f} cw {msg.cw_avg_noise_floor:6.1f} "
                  f"range {msg.start_range:g}+{msg.total_range:g} m, {len(msg.spectrum)} points, "
                  f"limits {[round(x) for x in msg.frequency_limits]}", flush=True)
    print(f"received {n} noise datagrams", flush=True)
finally:
    # Always remove what was created on the EK80 computer.
    for ch, sid in sub_ids.items():
        try:
            call("DELETE", f"{SUBS}/api/sounder/data-output/noise-spectrum-subscriptions/{sid}")
        except Exception as exc:  # noqa: BLE001
            print(f"could not delete subscription {sid}: {exc}")
    if endpoint_id is not None:
        try:
            call("DELETE", f"{SUBS}/api/sounder/data-output/communication-end-points/{endpoint_id}")
        except Exception as exc:  # noqa: BLE001
            print(f"could not delete endpoint {endpoint_id}: {exc}")
