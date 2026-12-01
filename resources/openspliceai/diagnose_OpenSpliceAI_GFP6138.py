#!/usr/bin/env python3
"""Read-only coordinate and canonical-motif audit for OpenSpliceAI GFP6138 BED files.

Checks experimental active-site GT/AG agreement across nearby shifts and tests
candidate BED-coordinate-to-experimental-position offsets against the motifs in
the top-scoring predictions. It writes no files.
"""
import argparse
import heapq
import math
from collections import Counter


def read_fasta(path):
    sequences = {}
    name = None
    parts = []
    with open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in sequences:
                        raise ValueError("Duplicate FASTA ID: " + name)
                    sequences[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise ValueError("Sequence text before first FASTA header")
                parts.append("".join(line.split()))
    if name is not None:
        if name in sequences:
            raise ValueError("Duplicate FASTA ID: " + name)
        sequences[name] = "".join(parts).upper()
    return sequences


def read_grid(path, sequences, site):
    active = {}
    counts = Counter()
    seen = set()
    with open(path) as handle:
        for line_no, raw in enumerate(handle, 1):
            fields = raw.split()
            if not fields:
                continue
            if len(fields) != 3:
                raise ValueError("{}:{}: expected 3 fields".format(path, line_no))
            seq_id = fields[0]
            if seq_id not in sequences:
                raise ValueError("{}:{}: unknown FASTA ID {}".format(path, line_no, seq_id))
            try:
                pos = int(fields[1])
                usage = float(fields[2])
            except ValueError as exc:
                raise ValueError("{}:{}: invalid position/usage".format(path, line_no)) from exc
            if not math.isfinite(usage):
                raise ValueError("{}:{}: non-finite usage".format(path, line_no))
            if pos < 1 or pos > len(sequences[seq_id]):
                raise ValueError("{}:{}: position outside FASTA".format(path, line_no))
            key = (seq_id, pos)
            if key in seen:
                raise ValueError("{}:{}: duplicate ID/position {}".format(path, line_no, key))
            seen.add(key)
            counts[seq_id] += 1
            if usage > 0:
                active[key] = usage
    return active, counts, len(seen)


def has_motif(seq, site, anchor):
    """anchor is a 1-based motif start for donor or motif end for acceptor."""
    if site == "Donor":
        start = anchor - 1
        return start >= 0 and start + 2 <= len(seq) and seq[start:start + 2] == "GT"
    end = anchor
    return end >= 2 and end <= len(seq) and seq[end - 2:end] == "AG"


def active_motif_audit(active, sequences, site, shifts):
    print("\n{} experimental active sites: {}".format(site, len(active)))
    print("Shift  Evaluable  Canonical  Canonical_%  Activity_at_canonical_%")
    for shift in shifts:
        evaluable = canonical = 0
        all_usage = canonical_usage = 0.0
        for (seq_id, pos), usage in active.items():
            anchor = pos + shift
            seq = sequences[seq_id]
            if site == "Donor":
                valid = 1 <= anchor <= len(seq) - 1
            else:
                valid = 2 <= anchor <= len(seq)
            if not valid:
                continue
            evaluable += 1
            all_usage += usage
            if has_motif(seq, site, anchor):
                canonical += 1
                canonical_usage += usage
        site_pct = 100.0 * canonical / evaluable if evaluable else 0.0
        usage_pct = 100.0 * canonical_usage / all_usage if all_usage else 0.0
        print("{:+d}    {:>8}  {:>9}  {:>11.2f}  {:>23.2f}".format(
            shift, evaluable, canonical, site_pct, usage_pct))


def bed_audit(path, site, coord_col, sequences, top_n, offsets):
    # Store top predictions as (score, sequence ID, BED coordinate).
    top = []
    rows = 0
    per_id = Counter()
    min_score = math.inf
    max_score = -math.inf
    with open(path) as handle:
        for line_no, raw in enumerate(handle, 1):
            fields = raw.split()
            if not fields:
                continue
            if len(fields) < 5:
                raise ValueError("{}:{}: expected at least 5 BED fields".format(path, line_no))
            seq_id = fields[0]
            if seq_id.endswith(":+"):
                seq_id = seq_id[:-2]
            if seq_id not in sequences:
                raise ValueError("{}:{}: unknown FASTA ID {}".format(path, line_no, seq_id))
            try:
                coord = int(fields[coord_col - 1])
                score = float(fields[4])
            except ValueError as exc:
                raise ValueError("{}:{}: invalid coordinate/score".format(path, line_no)) from exc
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError("{}:{}: score is not finite in [0,1]".format(path, line_no))
            rows += 1
            per_id[seq_id] += 1
            min_score = min(min_score, score)
            max_score = max(max_score, score)
            item = (score, seq_id, coord)
            if len(top) < top_n:
                heapq.heappush(top, item)
            elif item > top[0]:
                heapq.heapreplace(top, item)

    print("\n{} BED: {}".format(site, path))
    print("Rows: {}; IDs: {}; rows/ID range: {}..{}".format(
        rows, len(per_id), min(per_id.values(), default=0), max(per_id.values(), default=0)))
    print("Score range: {}..{}".format(min_score, max_score))
    print("Coordinate column tested: {}; top N: {}".format(coord_col, len(top)))
    print("Offset  Evaluable  Canonical_motifs  Canonical_%")
    for offset in offsets:
        evaluable = canonical = 0
        for _, seq_id, bed_coord in top:
            exp_pos = bed_coord + offset
            seq = sequences[seq_id]
            # GFP grid motif convention: donor GT begins at experimental Position+1;
            # acceptor AG ends at experimental Position-1.
            anchor = exp_pos + 1 if site == "Donor" else exp_pos - 1
            valid = (1 <= anchor <= len(seq) - 1) if site == "Donor" else (2 <= anchor <= len(seq))
            if not valid:
                continue
            evaluable += 1
            if has_motif(seq, site, anchor):
                canonical += 1
        pct = 100.0 * canonical / evaluable if evaluable else 0.0
        print("{:+d}    {:>8}  {:>16}  {:>11.2f}".format(
            offset, evaluable, canonical, pct))


def parse_offsets(text):
    try:
        return [int(item) for item in text.split(",") if item.strip()]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("offsets must be comma-separated integers") from exc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", default="BC_GFP.fasta")
    ap.add_argument("--donor-grid", default="Don.combined_output.tsv")
    ap.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    ap.add_argument("--donor-bed", default="donor_predictions.bed")
    ap.add_argument("--acceptor-bed", default="acceptor_predictions.bed")
    ap.add_argument("--top-n", type=int, default=1000)
    ap.add_argument("--active-shifts", type=parse_offsets, default=parse_offsets("-2,-1,0,1,2"))
    ap.add_argument("--donor-offsets", type=parse_offsets, default=parse_offsets("-2,-1,0,1,2,3,4"))
    ap.add_argument("--acceptor-offsets", type=parse_offsets, default=parse_offsets("-2,-1,0,1,2,3,4"))
    args = ap.parse_args()
    if args.top_n < 1:
        ap.error("--top-n must be positive")

    sequences = read_fasta(args.fasta)
    print("FASTA sequences: {}; total bases: {}".format(
        len(sequences), sum(map(len, sequences.values()))))
    lengths = Counter(map(len, sequences.values()))
    print("Sequence lengths: {}".format(dict(sorted(lengths.items()))))

    donor_active, donor_counts, donor_rows = read_grid(args.donor_grid, sequences, "Donor")
    acceptor_active, acceptor_counts, acceptor_rows = read_grid(args.acceptor_grid, sequences, "Acceptor")
    expected = {seq_id: len(seq) for seq_id, seq in sequences.items()}
    for label, counts, rows in (
        ("Donor grid", donor_counts, donor_rows),
        ("Acceptor grid", acceptor_counts, acceptor_rows),
    ):
        mismatches = {seq_id: (counts.get(seq_id, 0), n)
                      for seq_id, n in expected.items() if counts.get(seq_id, 0) != n}
        print("{}: rows={}; IDs={}; length mismatches={}".format(
            label, rows, len(counts), len(mismatches)))
        if mismatches:
            print("  First mismatches: {}".format(list(mismatches.items())[:5]))

    active_motif_audit(donor_active, sequences, "Donor", args.active_shifts)
    active_motif_audit(acceptor_active, sequences, "Acceptor", args.active_shifts)
    bed_audit(args.donor_bed, "Donor", 2, sequences, args.top_n, args.donor_offsets)
    bed_audit(args.acceptor_bed, "Acceptor", 3, sequences, args.top_n, args.acceptor_offsets)
    print("\nDiagnostic only; no files were changed.")
    print("BED-to-grid mapping tested: donor uses column 2; acceptor uses column 3.")
    print("For BED audits, candidate experimental Position = tested BED coordinate + offset.")
    print("The top-score BED motif audit uses GFP grid anchors: donor GT at Position+1, acceptor AG ends at Position-1.")


if __name__ == "__main__":
    main()

