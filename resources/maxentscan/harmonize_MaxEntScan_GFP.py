#!/usr/bin/env python3
"""Audit and merge GFP MaxEntScan scores on the original experimental grid."""
import argparse
from collections import Counter
from contextlib import nullcontext
import json
import math
from pathlib import Path
import shutil
import tempfile

JOBS = (
    ("Donor", "Don.combined_output.tsv", 9, 4, b"GT"),
    ("Acceptor", "Acc.combined_output.tsv", 23, 20, b"AG"),
)


def read_fasta(path):
    records = {}
    name = None
    with path.open("rb") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(b">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(f"Duplicate FASTA ID {name!r}")
                records[name] = bytearray()
            elif line:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                records[name].extend(b"".join(line.split()).upper())
    if not records or any(not seq for seq in records.values()):
        raise ValueError("Empty FASTA or reference sequence")
    return records


def triples(path, *, usage=False):
    with open(path, "rb") as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.split()
            if len(fields) != 3:
                raise ValueError(f"{path}:{line_number}: expected three fields")
            name, position, value = fields
            number = float(value)
            if not math.isfinite(number):
                raise ValueError(f"{path}:{line_number}: non-finite value")
            if usage and not 0 <= number <= 1:
                raise ValueError(f"{path}:{line_number}: value outside [0,1]")
            yield name, int(position), value, number


def process(records, job, offset, stage):
    site, activity_file, width, anchor, motif = job
    scores = {}
    counts = Counter()
    for name, start, value, _ in triples(f"{site.lower()}_scored_clean.txt"):
        seq = records.get(name)
        if seq is None or not 0 <= start <= len(seq) - width:
            raise ValueError(f"{site}: unknown ID or incomplete window {name!r}:{start}")
        if name not in scores:
            scores[name] = [None] * len(seq)
        index = start + anchor - 1
        if scores[name][index] is not None:
            raise ValueError(f"{site}: duplicate score {name!r}:{start}")
        scores[name][index] = value
        counts["score_rows"] += 1

    counts["missing_complete_windows_in_scores"] = (
        sum(max(0, len(seq) - width + 1) for seq in records.values())
        - counts["score_rows"]
    )
    diagnostics = {shift: [0, 0, 0.0] for shift in range(-2, 3)}
    active = 0
    total_activity = 0.0
    seen = {}
    dest = stage / f"{site}_MaxEntScan_Splicing.tsv" if stage else None
    with (dest.open("wb") if dest else nullcontext()) as out:
        if out:
            out.write(f"Sequence_ID\tPosition\tSplicing\t{site}_score\n".encode())
        for name, pos, usage, activity in triples(activity_file, usage=True):
            seq = records.get(name)
            if seq is None or not 1 <= pos <= len(seq):
                raise ValueError(f"{activity_file}: unknown ID or invalid position {name!r}:{pos}")
            if name not in seen:
                seen[name] = bytearray(len(seq))
            if seen[name][pos - 1]:
                raise ValueError(f"{activity_file}: duplicate position {name!r}:{pos}")
            seen[name][pos - 1] = 1
            counts["experimental_rows"] += 1

            if activity > 0:
                active += 1
                total_activity += activity
                for shift, stats in diagnostics.items():
                    base = pos + shift
                    start = base - 1 if site == "Donor" else base - 2
                    if 0 <= start and start + 2 <= len(seq):
                        stats[0] += 1
                        if seq[start:start + 2] == motif:
                            stats[1] += 1
                            stats[2] += activity

            if offset is not None:
                base = pos + offset
                start = base - anchor
                complete_window = 0 <= start <= len(seq) - width
                track = scores.get(name)
                score = track[base - 1] if complete_window and track is not None else None
                if score is None:
                    key = "missing_interior" if complete_window else "missing_boundary"
                    counts[key] += 1
                    counts["missing_at_active_sites"] += activity > 0
                else:
                    counts["matched"] += 1
                out.write(b"\t".join((name, str(pos).encode(), usage,
                                     b"NA" if score is None else score)) + b"\n")

    if not seen or any(mask.count(1) != len(mask) for mask in seen.values()):
        raise ValueError(f"{activity_file}: incomplete experimental grid")
    result = {
        "site": site,
        "reference_sequences": len(records),
        "experimental_sequences": len(seen),
        "score_sequences": len(scores),
        "counts": dict(counts),
        "active_sites": active,
        "experimental_offset": offset,
        "score_anchor": f"1-based reference base = zero-based window start + {anchor}",
        "motifs_by_experimental_shift": {
            shift: {
                "evaluable_active": n,
                "canonical_active": canonical,
                "percent_total_activity_canonical": (
                    100 * weighted / total_activity if total_activity else None
                ),
            }
            for shift, (n, canonical, weighted) in diagnostics.items()
        },
    }
    print(json.dumps(result, indent=2), flush=True)
    return result, set(seen)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, default=Path("BC_GFP.fasta"))
    parser.add_argument("--experimental-offsets", type=int, nargs=2,
                        metavar=("DONOR", "ACCEPTOR"),
                        help="Explicit reference base minus experimental Position")
    parser.add_argument("--outdir", type=Path, default=Path("MaxEntScan_GFP_harmonized"))
    args = parser.parse_args()
    records = read_fasta(args.fasta)
    if args.experimental_offsets is None:
        for job in JOBS:
            process(records, job, None, None)
        return

    if args.outdir.exists():
        parser.error(f"Output already exists: {args.outdir}")
    stage = Path(tempfile.mkdtemp(prefix=".maxentscan-", dir=args.outdir.parent))
    try:
        donor, donor_ids = process(records, JOBS[0], args.experimental_offsets[0], stage)
        acceptor, acceptor_ids = process(records, JOBS[1], args.experimental_offsets[1], stage)
        if donor_ids != acceptor_ids:
            raise ValueError("Donor and acceptor experimental barcode sets differ")
        (stage / "MaxEntScan_GFP_summary.json").write_text(
            json.dumps([donor, acceptor], indent=2) + "\n"
        )
        stage.rename(args.outdir)
    finally:
        if stage.exists():
            shutil.rmtree(stage)


if __name__ == "__main__":
    main()
