#!/usr/bin/env python3
"""Audit and merge GFP GeneSplicer scores on the original experimental grid."""
import argparse
from collections import Counter
from contextlib import nullcontext
import json
import math
from pathlib import Path
import shutil
import tempfile

JOBS = (
    ("Donor", "Don.combined_output.tsv", 0, 81, 81, b"GT"),
    ("Acceptor", "Acc.combined_output.tsv", 1, 82, 80, b"AG"),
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


def triples(path, *, usage=False, header=None):
    with open(path, "rb") as handle:
        if header is not None and handle.readline().split() != header:
            raise ValueError(f"{path}: expected header BC Start Score")
        for line_number, line in enumerate(handle, 1 if header is None else 2):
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
    site, activity_file, anchor, lower, right_margin, motif = job
    scores = {}
    counts = Counter()
    score_file = f"{site}_scores_GFP.txt"
    for name, start, value, _ in triples(score_file, header=[b"BC", b"Start", b"Score"]):
        seq = records.get(name)
        base = start + anchor
        if seq is None or not lower <= base <= len(seq) - right_margin:
            raise ValueError(f"{site}: unknown ID or prediction outside evaluable region {name!r}:{start}")
        if seq[start - 1:start + 1] != motif:
            raise ValueError(f"{site}: expected {motif!r} at {name!r}:{start}")
        key = (name, base)
        if key in scores:
            raise ValueError(f"{site}: duplicate prediction {name!r}:{start}")
        scores[key] = value
    counts["reported_scores"] = len(scores)
    for metric in ("reported_matched", "assigned_zero", "missing_boundary",
                   "active_reported", "active_assigned_zero", "active_missing_boundary"):
        counts[metric] = 0
    diagnostics = {shift: [0, 0, 0.0] for shift in range(-2, 3)}
    active = 0
    total_activity = 0.0
    seen = {}
    dest = stage / f"{site}_GeneSplicer_Splicing.tsv" if stage else None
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
                if not lower <= base <= len(seq) - right_margin:
                    score = b"NA"
                    category = "missing_boundary"
                    active_category = "active_missing_boundary"
                elif (name, base) in scores:
                    score = scores[name, base]
                    category = "reported_matched"
                    active_category = "active_reported"
                else:
                    score = b"0"
                    category = "assigned_zero"
                    active_category = "active_assigned_zero"
                counts[category] += 1
                counts[active_category] += activity > 0
                out.write(b"\t".join((name, str(pos).encode(), usage,
                                     score)) + b"\n")

    if seen.keys() != records.keys() or any(mask.count(1) != len(mask) for mask in seen.values()):
        raise ValueError(f"{activity_file}: incomplete experimental grid")
    if offset is not None and counts["reported_matched"] != len(scores):
        raise ValueError(f"{site}: reported scores outside experimental grid")
    result = {
        "site": site,
        "reference_sequences": len(records),
        "experimental_sequences": len(seen),
        "score_sequences": len({name for name, base in scores}),
        "counts": dict(counts),
        "active_sites": active,
        "experimental_offset": offset,
        "score_anchor": f"1-based reference base = 1-based Start + {anchor}",
        "evaluable_fasta_positions": f"{lower}..L-{right_margin}",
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
    parser.add_argument("--outdir", type=Path, default=Path("GeneSplicer_GFP_harmonized"))
    args = parser.parse_args()
    records = read_fasta(args.fasta)
    if args.experimental_offsets is None:
        for job in JOBS:
            process(records, job, None, None)
        return

    if args.outdir.exists():
        parser.error(f"Output already exists: {args.outdir}")
    stage = Path(tempfile.mkdtemp(prefix=".genesplicer-", dir=args.outdir.parent))
    try:
        donor, donor_ids = process(records, JOBS[0], args.experimental_offsets[0], stage)
        acceptor, acceptor_ids = process(records, JOBS[1], args.experimental_offsets[1], stage)
        if donor_ids != acceptor_ids:
            raise ValueError("Donor and acceptor experimental barcode sets differ")
        (stage / "GeneSplicer_GFP_summary.json").write_text(
            json.dumps([donor, acceptor], indent=2) + "\n"
        )
        stage.rename(args.outdir)
    finally:
        if stage.exists():
            shutil.rmtree(stage)


if __name__ == "__main__":
    main()
