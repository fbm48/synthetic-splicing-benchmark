#!/usr/bin/env python3
"""Sequential, resumable AlphaGenome/HeLa inference; Linux, Python 3.11.

Run --help. Each construct is committed atomically before the next request.
Coordinates are zero-based indices into the ORIGINAL FASTA, without shifts.
SDK pinning does NOT pin the hosted model. Dates/metadata are recorded, but
undisclosed server weight changes cannot be detected by this script.
"""
import argparse
import csv
import fcntl
import gzip
import hashlib
import json
import logging
import os
from pathlib import Path
import random
import signal
import sys
import tempfile
import time
from datetime import datetime, timezone
from importlib.metadata import version

import numpy as np

HELA = "EFO:0002791"
ASSAY = "polyA plus RNA-seq"
COLUMNS = ["Donor_raw_plus", "Acceptor_raw_plus", "Donor_raw_minus",
           "Acceptor_raw_minus", "HeLa_usage_plus", "HeLa_usage_minus"]


def utc():
    return datetime.now(timezone.utc).isoformat()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


def fasta_records(path, length, count):
    records, identifier, parts = [], None, []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    records.append((identifier, "".join(parts).upper()))
                if not line[1:].split():
                    raise ValueError("Empty FASTA identifier")
                identifier, parts = line[1:].split()[0], []
            else:
                if identifier is None:
                    raise ValueError("Sequence before FASTA header")
                parts.append(line)
    if identifier is not None:
        records.append((identifier, "".join(parts).upper()))
    if not records or len({r[0] for r in records}) != len(records):
        raise ValueError("Empty FASTA or duplicate identifiers")
    if count and len(records) != count:
        raise ValueError(f"Expected {count} constructs, found {len(records)}")
    for identifier, seq in records:
        if len(seq) != length or set(seq) - set("ACGT"):
            raise ValueError(f"{identifier}: expected {length} A/C/G/T bases")
    return records


def atomic_write(path, writer):
    """Temporary files live on the destination filesystem for atomic rename."""
    fd, tmp = tempfile.mkstemp(prefix=".partial_", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as handle:
            writer(handle)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)


def write_json(path, obj):
    atomic_write(path, lambda h: h.write((canonical(obj) + "\n").encode()))


def select_column(metadata, **criteria):
    mask = np.ones(len(metadata), dtype=bool)
    for key, value in criteria.items():
        mask &= metadata[key].astype(str).eq(value).to_numpy()
    indices = np.flatnonzero(mask)
    if len(indices) != 1:
        raise ValueError(f"Expected ONE track for {criteria}; found {indices.tolist()}")
    return int(indices[0])


def validate_values(values, length):
    if values.shape != (length, 6):
        raise ValueError(f"Incorrect cropped shape: {values.shape}")
    if not np.isfinite(values).all() or (values < 0).any() or (values > 1).any():
        raise ValueError("Non-finite scores or values outside [0,1]")


def extract(output, length, context):
    left = (context - length) // 2
    selected, track_metadata = [], {}
    for label, data in [("splice_sites", output.splice_sites),
                        ("splice_site_usage", output.splice_site_usage)]:
        vals = np.asarray(data.values)
        md = data.metadata
        if vals.ndim != 2 or vals.shape != (context, len(md)):
            raise ValueError(f"Unexpected {label} dimensions: {vals.shape}")
        if getattr(data, "resolution", 1) != 1:
            raise ValueError("Expected single-base resolution")
        track_metadata[label] = json.loads(md.to_json(orient="records"))
        for strand in ("+", "-"):
            types = ("donor", "acceptor") if label == "splice_sites" else (None,)
            for kind in types:
                criteria = {"strand": strand}
                if kind:
                    criteria["name"] = kind
                else:
                    criteria.update(ontology_curie=HELA, **{"Assay title": ASSAY})
                col = select_column(md, **criteria)
                selected.append(np.asarray(vals[left:left + length, col], dtype=np.float32))
    values = np.column_stack(selected)
    validate_values(values, length)
    return values, track_metadata


def load_checkpoint(path, expected):
    with np.load(path, allow_pickle=False) as data:
        info = json.loads(str(data["metadata"].item()))
        for key, value in expected.items():
            if info.get(key) != value:
                raise ValueError(f"Checkpoint mismatch: {path.name}, {key}")
        values = data["values"]
        validate_values(values, expected["length"])
        if info["values_sha256"] != digest(values.tobytes()):
            raise ValueError(f"Checksum mismatch: {path.name}")
    return values, info


def request_with_retry(call, attempts, grpc):
    transient = {grpc.StatusCode.UNAVAILABLE, grpc.StatusCode.DEADLINE_EXCEEDED,
                 grpc.StatusCode.RESOURCE_EXHAUSTED, grpc.StatusCode.ABORTED,
                 grpc.StatusCode.INTERNAL}
    for attempt in range(attempts):
        try:
            return call()
        except grpc.RpcError as exc:
            code = exc.code()
            # Do not print remote details: they may contain request information.
            if code not in transient or attempt + 1 == attempts:
                raise RuntimeError(f"API failed: {code.name}; batch stopped") from None
            delay = min(60, 2 ** (attempt + 1)) + random.uniform(0, 1)
            logging.warning("API %s; retry %d/%d in %.1fs", code.name,
                            attempt + 2, attempts, delay)
            time.sleep(delay)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--outdir", type=Path, required=True)
    p.add_argument("--context", type=int, choices=[16384, 131072, 524288, 1048576], default=16384)
    p.add_argument("--expected-count", type=int, default=6138, help="0 disables count check")
    p.add_argument("--length", type=int, default=1047)
    p.add_argument("--limit", type=int, default=0, help="First N constructs; 0 = all; resume-compatible")
    p.add_argument("--attempts", type=int, default=5, help="Outer retry limit; SDK may retry internally")
    p.add_argument("--interval", type=float, default=1, help="Seconds between successful requests")
    p.add_argument("--export-only", action="store_true", help="Validate and export selected checkpoints; no API")
    p.add_argument("--typed-usage", action="store_true", help="Add EXPLORATORY argmax-RAW usage columns at export")
    args = p.parse_args()
    if args.limit < 0 or args.attempts < 1 or args.interval < 0 or not 0 < args.length <= args.context:
        p.error("Invalid length, limit, attempts or interval")
    records = fasta_records(args.fasta, args.length, args.expected_count)
    sdk = version("alphagenome")
    if sdk != "0.9.0":
        raise ValueError(f"This workflow requires SDK 0.9.0; found {sdk}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    lock = (args.outdir / ".run.lock").open("a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise RuntimeError("Another process is using this output directory") from None
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=[logging.StreamHandler(), logging.FileHandler(args.outdir / "run.log")])
    config = {"schema": 1, "sdk": sdk, "script_sha256": digest(Path(__file__).read_bytes()),
              "fasta_sha256": digest(args.fasta.read_bytes()), "count": len(records),
              "length": args.length, "context": args.context, "ontology": HELA,
              "assay": ASSAY, "organism": "HOMO_SAPIENS", "columns": COLUMNS,
              "positions": "zero-based input indices, no coordinate shifts",
              "hosted_model": "API default; NOT pinned by SDK version"}
    fingerprint = digest(canonical(config).encode())
    manifest = args.outdir / "manifest.json"
    if manifest.exists():
        if json.loads(manifest.read_text())["config"] != config:
            raise ValueError("Configuration changed: use a NEW output directory")
    else:
        if any(args.outdir.glob("checkpoints/*.npz")):
            raise ValueError("Checkpoints without manifest; refusing to mix runs")
        write_json(manifest, {"created_utc": utc(), "config": config})
    checkpoints = args.outdir / "checkpoints"
    checkpoints.mkdir(exist_ok=True)
    selected = records[:args.limit] if args.limit else records
    jobs, previous_tracks = [], None
    for number, (identifier, seq) in enumerate(selected, 1):
        expected = {"identifier": identifier, "sequence_sha256": digest(seq.encode()),
                    "length": len(seq), "config_sha256": fingerprint}
        path = checkpoints / f"{number:06d}.npz"
        if path.exists():
            _, info = load_checkpoint(path, expected)
            if previous_tracks is not None and previous_tracks != info["tracks"]:
                raise ValueError("Track metadata changed between checkpoints")
            previous_tracks = info["tracks"]
        jobs.append((path, seq, expected))
    missing = sum(not path.exists() for path, _, _ in jobs)
    logging.info("Selected=%d, validated complete=%d, pending=%d", len(jobs), len(jobs)-missing, missing)
    if args.export_only and missing:
        raise ValueError("Missing checkpoints: export-only requires all selected constructs")
    if missing:
        import grpc
        from alphagenome.models import dna_client
        from alphagenome.models.dna_output import OutputType
        key = os.environ.get("ALPHAGENOME_API_KEY", "")
        if not key or any(c.isspace() for c in key):
            raise ValueError("Missing API key or whitespace in key; enter it again securely")
        model = dna_client.create(key)
        for path, seq, expected in jobs:
            if path.exists():
                continue
            left = (args.context-len(seq)) // 2
            padded = "N" * left + seq + "N" * (args.context-len(seq)-left)
            started = utc()
            output = request_with_retry(lambda: model.predict_sequence(
                sequence=padded, organism=dna_client.Organism.HOMO_SAPIENS,
                requested_outputs=[OutputType.SPLICE_SITES, OutputType.SPLICE_SITE_USAGE],
                ontology_terms=[HELA]), args.attempts, grpc)
            values, tracks = extract(output, len(seq), args.context)
            if previous_tracks is not None and previous_tracks != tracks:
                raise ValueError("API track metadata changed; stopping before saving")
            previous_tracks = tracks
            info = dict(expected, tracks=tracks, started_utc=started, completed_utc=utc(),
                        left_padding=left, right_padding=args.context-len(seq)-left,
                        values_sha256=digest(values.tobytes()))
            atomic_write(path, lambda h: np.savez_compressed(h, values=values, metadata=canonical(info)))
            load_checkpoint(path, expected)
            logging.info("SAVED %s (%s)", path.stem, expected["identifier"])
            del output
            time.sleep(args.interval)
    suffix = "_typed" if args.typed_usage else ""
    destination = args.outdir / f"scores_first_{len(jobs)}{suffix}.csv.gz"
    def export(handle):
        import io
        with gzip.GzipFile(fileobj=handle, mode="wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as text:
                writer = csv.writer(text)
                extra = ["HeLa_donor_usage_typed", "HeLa_acceptor_usage_typed"] if args.typed_usage else []
                writer.writerow(["Gene", "Pos"] + COLUMNS + extra)
                for path, _, expected in jobs:
                    values, _ = load_checkpoint(path, expected)
                    for pos, row in enumerate(values):
                        numbers = [float(v) for v in row]
                        if args.typed_usage:
                            # Exploratory only; ties assigned donor, including zero/zero.
                            numbers += [float(row[4]) if row[0] >= row[1] else 0.,
                                        float(row[4]) if row[1] > row[0] else 0.]
                        writer.writerow([expected["identifier"], pos] + numbers)
    atomic_write(destination, export)
    write_json(args.outdir / f"export_first_{len(jobs)}{suffix}.json", {
        "exported_utc": utc(), "config_sha256": fingerprint, "constructs": len(jobs),
        "rows": len(jobs)*args.length, "file": destination.name,
        "typed_usage_rule": "exploratory: usage assigned to larger RAW; ties to donor" if args.typed_usage else None})
    logging.info("COMPLETE: %s (%d rows)", destination, len(jobs)*args.length)


def interrupted(signum, frame):
    raise KeyboardInterrupt


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, interrupted)
    try:
        main()
    except KeyboardInterrupt:
        logging.warning("Interrupted. Committed checkpoints are retained; rerun to resume.")
        sys.exit(130)
    except Exception as exc:
        logging.error("STOPPED (%s): %s", type(exc).__name__, exc)
        sys.exit(1)
