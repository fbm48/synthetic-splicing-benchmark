#!/usr/bin/env python3
"""Read-only AlphaGenome GFP6138 coverage, method-A, and coordinate audit.

Checks the plus-strand raw export against the FASTA and experimental grids,
then audits GT/AG motif enrichment for candidate mappings from zero-based
AlphaGenome Pos to the 1-based experimental Position.
"""
import argparse
import csv
import gzip
import hashlib
import heapq
import math
from pathlib import Path

OFFSETS = range(-2, 5)


def read_fasta(path):
    records = {}
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        raise ValueError(f"Duplicate FASTA ID: {name}")
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise ValueError("Sequence found before FASTA header")
                parts.append("".join(line.split()))
    if name is not None:
        if name in records:
            raise ValueError(f"Duplicate FASTA ID: {name}")
        records[name] = "".join(parts).upper()
    if not records:
        raise ValueError("No FASTA records found")
    return records


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_grid(path, fasta, label):
    seen = {name: bytearray(len(seq) + 1) for name, seq in fasta.items()}
    active = {name: [] for name in fasta}
    nrows = 0
    for line_no, line in enumerate(open(path), 1):
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 3:
            raise ValueError(f"{path}:{line_no}: expected 3 fields")
        name, pos_text, value_text = fields
        if name not in fasta:
            raise ValueError(f"{path}:{line_no}: unknown sequence {name}")
        pos = int(pos_text)
        if pos < 1 or pos > len(fasta[name]):
            raise ValueError(f"{path}:{line_no}: position out of range: {pos}")
        if seen[name][pos]:
            raise ValueError(f"{path}:{line_no}: duplicate key {name}:{pos}")
        value = float(value_text)
        if not math.isfinite(value) or value < 0 or value > 1:
            raise ValueError(f"{path}:{line_no}: invalid activity {value_text}")
        seen[name][pos] = 1
        nrows += 1
        if value > 0:
            active[name].append((pos, value))
    expected = sum(map(len, fasta.values()))
    if nrows != expected:
        raise ValueError(f"{label} grid has {nrows} rows; expected {expected}")
    incomplete = [(name, sum(1 for p in range(1, len(seq) + 1) if not seen[name][p]))
                  for name, seq in fasta.items() if not all(seen[name][1:])]
    if incomplete:
        raise ValueError(f"{label} grid has incomplete sequences: {incomplete[:5]}")
    return active, nrows


def motif(seq, site, experimental_pos):
    """Test the canonical motif at a 1-based motif anchor."""
    if site == "Donor":
        # GT begins at anchor; convert the 1-based coordinate to Python index.
        start = experimental_pos - 1
        return seq[start:start + 2] == "GT"
    # AG ends at anchor; Python's exclusive slice end equals that coordinate.
    end = experimental_pos
    return end >= 2 and seq[end - 2:end] == "AG"


def active_motif_audit(active, fasta, site):
    print(f"\n{site} experimental active-site motif audit")
    print("Motif_shift  Active_sites  Canonical  Canonical_%  Activity_at_canonical_%")
    for shift in OFFSETS:
        nactive = ncanonical = 0
        total_activity = canonical_activity = 0.0
        for name, entries in active.items():
            seq = fasta[name]
            for pos, value in entries:
                nactive += 1
                total_activity += value
                if motif(seq, site, pos + shift):
                    ncanonical += 1
                    canonical_activity += value
        pct = 100 * ncanonical / nactive if nactive else 0
        wpct = 100 * canonical_activity / total_activity if total_activity else 0
        print(f"{shift:+d}\t{nactive}\t{ncanonical}\t{pct:.2f}\t{wpct:.2f}")


def raw_audit(path, fasta, top_n):
    expected_header = ["Gene", "Pos", "Donor_raw_plus", "Acceptor_raw_plus",
                       "Donor_raw_minus", "Acceptor_raw_minus",
                       "HeLa_usage_plus", "HeLa_usage_minus"]
    seen = {name: bytearray(len(seq)) for name, seq in fasta.items()}
    counts = {name: 0 for name in fasta}
    heaps = {"Donor": [], "Acceptor": []}
    minimum = {"Donor": math.inf, "Acceptor": math.inf}
    maximum = {"Donor": -math.inf, "Acceptor": -math.inf}
    assignments = {"donor": 0, "acceptor": 0, "tie": 0}
    usage_totals = {"donor": 0.0, "acceptor": 0.0, "unassigned_tie": 0.0}
    nrows = 0
    with gzip.open(path, "rt", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        if header != expected_header:
            raise ValueError(f"Unexpected raw header: {header}")
        for line_no, row in enumerate(reader, 2):
            if len(row) != 8:
                raise ValueError(f"{path}:{line_no}: expected 8 CSV columns")
            name = row[0]
            if name not in fasta:
                raise ValueError(f"{path}:{line_no}: unknown sequence {name}")
            q = int(row[1])
            if q < 0 or q >= len(fasta[name]):
                raise ValueError(f"{path}:{line_no}: Pos out of range: {q}")
            if seen[name][q]:
                raise ValueError(f"{path}:{line_no}: duplicate key {name}:{q}")
            seen[name][q] = 1
            counts[name] += 1
            nrows += 1
            donor = float(row[2])
            acceptor = float(row[3])
            usage = float(row[6])
            if not all(math.isfinite(x) and x >= 0 for x in (donor, acceptor, usage)):
                raise ValueError(f"{path}:{line_no}: nonfinite or negative raw/usage value")
            for site, score in (("Donor", donor), ("Acceptor", acceptor)):
                minimum[site] = min(minimum[site], score)
                maximum[site] = max(maximum[site], score)
                item = (score, name, q)
                heap = heaps[site]
                if len(heap) < top_n:
                    heapq.heappush(heap, item)
                elif score > heap[0][0]:
                    heapq.heapreplace(heap, item)
            if donor > acceptor:
                assignments["donor"] += 1
                usage_totals["donor"] += usage
            elif acceptor > donor:
                assignments["acceptor"] += 1
                usage_totals["acceptor"] += usage
            else:
                assignments["tie"] += 1
                usage_totals["unassigned_tie"] += usage
    expected = sum(map(len, fasta.values()))
    if nrows != expected:
        raise ValueError(f"Raw CSV has {nrows} rows; expected {expected}")
    incomplete = [(name, counts[name], len(seq)) for name, seq in fasta.items()
                  if counts[name] != len(seq) or not all(seen[name])]
    if incomplete:
        raise ValueError(f"Raw CSV has missing positions: {incomplete[:5]}")
    return nrows, heaps, minimum, maximum, assignments, usage_totals


def top_score_audit(heaps, fasta, site):
    print(f"\n{site} RAW top-score motif audit (top {len(heaps[site])})")
    print("Offset  Evaluable  Canonical_motifs  Canonical_%")
    ranked = sorted(heaps[site], reverse=True)
    for offset in OFFSETS:
        evaluable = canonical = 0
        for _, name, q in ranked:
            p = q + offset
            if p < 1 or p > len(fasta[name]):
                continue
            evaluable += 1
            anchor = p + 1 if site == "Donor" else p - 1
            canonical += int(motif(fasta[name], site, anchor))
        pct = 100 * canonical / evaluable if evaluable else 0
        print(f"{offset:+d}\t{evaluable}\t{canonical}\t{pct:.2f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", default="BC_GFP.fasta")
    parser.add_argument("--raw", default="scores_first_6138.csv.gz")
    parser.add_argument("--donor-grid", default="Don.combined_output.tsv")
    parser.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    parser.add_argument("--top-n", type=int, default=1000)
    args = parser.parse_args()
    fasta_path = Path(args.fasta)
    fasta = read_fasta(fasta_path)
    lengths = {}
    for seq in fasta.values():
        lengths[len(seq)] = lengths.get(len(seq), 0) + 1
    print(f"FASTA sequences: {len(fasta)}; bases: {sum(map(len, fasta.values()))}; SHA-256: {sha256(fasta_path)}")
    print(f"Sequence lengths: {dict(sorted(lengths.items()))}")
    donor_active, donor_rows = read_grid(args.donor_grid, fasta, "Donor")
    acceptor_active, acceptor_rows = read_grid(args.acceptor_grid, fasta, "Acceptor")
    print(f"Donor grid: {donor_rows} complete unique rows; active sites: {sum(map(len, donor_active.values()))}")
    print(f"Acceptor grid: {acceptor_rows} complete unique rows; active sites: {sum(map(len, acceptor_active.values()))}")
    rows, heaps, minimum, maximum, assigned, assigned_usage = raw_audit(args.raw, fasta, args.top_n)
    print(f"Raw CSV: {rows} complete unique rows; expected: {sum(map(len, fasta.values()))}")
    print(f"RAW score ranges: Donor {minimum['Donor']:.9g}..{maximum['Donor']:.9g}; Acceptor {minimum['Acceptor']:.9g}..{maximum['Acceptor']:.9g}")
    print(f"Method-A assignment counts at original Pos: {assigned}")
    print(f"Method-A HeLa_usage_plus sums assigned to donor/acceptor; usage at ties excluded: {assigned_usage}")
    active_motif_audit(donor_active, fasta, "Donor")
    active_motif_audit(acceptor_active, fasta, "Acceptor")
    top_score_audit(heaps, fasta, "Donor")
    top_score_audit(heaps, fasta, "Acceptor")
    print("\nRead-only diagnostic: no files changed.")
    print("Offset formula tested: experimental Position = zero-based AlphaGenome Pos + offset.")
    print("Active-site audit: motif anchor = experimental Position + shift.")
    print("Canonical definitions: donor GT begins at anchor; acceptor AG ends at anchor.")


if __name__ == "__main__":
    main()
