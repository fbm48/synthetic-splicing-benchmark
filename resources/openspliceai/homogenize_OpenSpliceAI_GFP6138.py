#!/usr/bin/env python3
"""Harmonize OpenSpliceAI GFP6138 BED predictions to experimental positions.

Coordinate formulas are supported by the GFP6138 diagnostic:
  donor:    experimental Position = donor BED column 2 + 1
  acceptor: experimental Position = acceptor BED column 3 + 2

The script leaves experimental rows, values, coordinates, and order unchanged.
Original BED score tokens are retained. Missing predictions are written as NA.
"""
import argparse
import hashlib
import json
import math
import os
import sqlite3
import tempfile
from collections import Counter


def read_fasta(path):
    seqs = {}
    name = None
    parts = []
    with open(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in seqs:
                        raise ValueError("Duplicate FASTA ID: " + name)
                    seqs[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise ValueError("Sequence before first FASTA header")
                parts.append("".join(line.split()))
    if name is not None:
        if name in seqs:
            raise ValueError("Duplicate FASTA ID: " + name)
        seqs[name] = "".join(parts).upper()
    if not seqs:
        raise ValueError("No FASTA records found")
    return seqs


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_grid(path, seqs):
    counts = Counter()
    last_position = {}
    seen = {seq_id: bytearray(len(seq) + 1) for seq_id, seq in seqs.items()}
    active_count = 0
    row_count = 0
    with open(path) as handle:
        for line_no, raw in enumerate(handle, 1):
            fields = raw.split()
            if not fields:
                continue
            if len(fields) != 3:
                raise ValueError("{}:{}: expected 3 fields".format(path, line_no))
            seq_id = fields[0]
            if seq_id not in seqs:
                raise ValueError("{}:{}: unknown FASTA ID {}".format(path, line_no, seq_id))
            try:
                pos = int(fields[1])
                usage = float(fields[2])
            except ValueError as exc:
                raise ValueError("{}:{}: invalid position/usage".format(path, line_no)) from exc
            if not math.isfinite(usage):
                raise ValueError("{}:{}: non-finite usage".format(path, line_no))
            if pos < 1 or pos > len(seqs[seq_id]):
                raise ValueError("{}:{}: position outside FASTA".format(path, line_no))
            if seen[seq_id][pos]:
                raise ValueError("{}:{}: duplicate sequence/position".format(path, line_no))
            seen[seq_id][pos] = 1
            counts[seq_id] += 1
            last_position[seq_id] = pos
            row_count += 1
            if usage > 0:
                active_count += 1

    if set(counts) != set(seqs):
        raise ValueError("{}: grid IDs differ from FASTA".format(path))
    for seq_id, seq in seqs.items():
        if counts[seq_id] != len(seq):
            raise ValueError("{}: {} rows for {}, expected {}".format(
                path, counts[seq_id], seq_id, len(seq)))
        if any(value == 0 for value in seen[seq_id][1:]):
            raise ValueError("{}: incomplete position coverage for {}".format(path, seq_id))
    return {"rows": row_count, "active_sites": active_count}


def load_scores_to_sqlite(path, coord_col, offset, seqs, db_path):
    db = sqlite3.connect(db_path)
    db.execute("PRAGMA journal_mode=OFF")
    db.execute("PRAGMA synchronous=OFF")
    db.execute("PRAGMA temp_store=MEMORY")
    db.execute("PRAGMA cache_size=-65536")
    db.execute(
        "CREATE TABLE scores (seq_id TEXT NOT NULL, pos INTEGER NOT NULL, "
        "score TEXT NOT NULL, PRIMARY KEY(seq_id, pos)) WITHOUT ROWID"
    )
    rows = outside = 0
    per_id = Counter()
    batch = []
    try:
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
                if seq_id not in seqs:
                    raise ValueError("{}:{}: unknown FASTA ID {}".format(path, line_no, seq_id))
                try:
                    bed_coord = int(fields[coord_col - 1])
                    score_value = float(fields[4])
                except ValueError as exc:
                    raise ValueError("{}:{}: invalid coordinate/score".format(path, line_no)) from exc
                if not math.isfinite(score_value) or not 0 <= score_value <= 1:
                    raise ValueError("{}:{}: score must be finite in [0,1]".format(path, line_no))
                pos = bed_coord + offset
                rows += 1
                per_id[seq_id] += 1
                if not 1 <= pos <= len(seqs[seq_id]):
                    outside += 1
                    continue
                batch.append((seq_id, pos, fields[4]))
                if len(batch) >= 50000:
                    try:
                        db.executemany("INSERT INTO scores VALUES (?, ?, ?)", batch)
                    except sqlite3.IntegrityError as exc:
                        raise ValueError("{}: duplicate mapped score key".format(path)) from exc
                    db.commit()
                    batch.clear()
        if batch:
            try:
                db.executemany("INSERT INTO scores VALUES (?, ?, ?)", batch)
            except sqlite3.IntegrityError as exc:
                raise ValueError("{}: duplicate mapped score key".format(path)) from exc
            db.commit()
        if set(per_id) != set(seqs):
            raise ValueError("{}: BED IDs differ from FASTA".format(path))
    except Exception:
        db.close()
        raise
    return db, rows, outside, sum(per_id.values()), len(per_id)


def merge_grid(grid_path, output_path, db, score_column, site):
    matched = missing = active_sites = active_positive = active_missing = 0
    matched_zero = 0
    missing_by_position = Counter()
    with open(grid_path) as source, open(output_path, "w") as target:
        target.write("Sequence_ID\tPosition\tSplicing\t{}_score\n".format(site))
        for line_no, raw in enumerate(source, 1):
            fields = raw.split()
            if not fields:
                continue
            seq_id, pos_token, usage = fields
            pos = int(pos_token)
            row = db.execute(
                "SELECT score FROM scores WHERE seq_id=? AND pos=?", (seq_id, pos)
            ).fetchone()
            if row is None:
                score = "NA"
                missing += 1
                missing_by_position[pos] += 1
                if float(usage) > 0:
                    active_missing += 1
            else:
                score = row[0]
                matched += 1
                if float(score) == 0:
                    matched_zero += 1
                if float(usage) > 0:
                    active_positive += int(float(score) > 0)
            active_sites += int(float(usage) > 0)
            target.write("{}\t{}\t{}\t{}\n".format(seq_id, pos_token, usage, score))
    return {
        "Rows": matched + missing,
        "Matched_scores": matched,
        "Missing_scores": missing,
        "Missing_score_locations": dict(sorted(missing_by_position.items())),
        "Active_sites": active_sites,
        "Missing_at_active_sites": active_missing,
        "Active_sites_with_positive_score": active_positive,
        "Matched_scores_equal_zero": matched_zero,
        "Output": output_path,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", default="BC_GFP.fasta")
    ap.add_argument("--donor-grid", default="Don.combined_output.tsv")
    ap.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    ap.add_argument("--donor-bed", default="donor_predictions.bed")
    ap.add_argument("--acceptor-bed", default="acceptor_predictions.bed")
    ap.add_argument("--outdir", default="OpenSpliceAI_GFP6138_harmonized")
    args = ap.parse_args()

    if os.path.exists(args.outdir):
        raise FileExistsError("Output directory exists; choose a new --outdir: " + args.outdir)
    os.makedirs(args.outdir)

    seqs = read_fasta(args.fasta)
    expected_bases = sum(map(len, seqs.values()))
    donor_grid = validate_grid(args.donor_grid, seqs)
    acceptor_grid = validate_grid(args.acceptor_grid, seqs)
    if donor_grid["rows"] != acceptor_grid["rows"]:
        raise ValueError("Donor and acceptor experimental grids have different row counts")

    coordinate_diagnostic = {
        "Top_1000_motif_percent": {
            "Donor": {"BED_column": 2, "Offset": 1, "GT_beginning": 80.8},
            "Acceptor": {"BED_column": 3, "Offset": 2, "AG_ending": 100.0},
        },
        "Experimental_active_site_motif_audit": {
            "Donor_best_shift": 1,
            "Donor_GT_active_sites": 3549,
            "Donor_GT_activity_weighted_percent": 96.92,
            "Acceptor_best_shift": -1,
            "Acceptor_AG_active_sites": 4358,
            "Acceptor_AG_activity_weighted_percent": 96.99,
        },
        "Shift_definition": "Top-score audit: BED coordinate + offset = experimental Position; active-site audit: motif anchor = experimental Position + shift",
    }

    tables = []
    jobs = [
        ("Donor", args.donor_grid, args.donor_bed, 2, 1, "Donor_splicing_OpenspliceAI_Splicing.tsv"),
        ("Acceptor", args.acceptor_grid, args.acceptor_bed, 3, 2, "Acceptor_splicing_OpenspliceAI_Splicing.tsv"),
    ]
    for site, grid, bed, coord_col, offset, filename in jobs:
        fd, db_path = tempfile.mkstemp(prefix="openspliceai_gfp_", suffix=".sqlite")
        os.close(fd)
        try:
            db, bed_rows, outside, id_rows, bed_ids = load_scores_to_sqlite(
                bed, coord_col, offset, seqs, db_path
            )
            output_path = os.path.join(args.outdir, filename)
            table = merge_grid(grid, output_path, db, "score", site)
            table.update({
                "Site": site,
                "Score_input": bed,
                "Experimental_input": grid,
                "BED_rows": bed_rows,
                "BED_sequences": bed_ids,
                "BED_score_rows_outside_experimental_grid": outside,
                "BED_coordinate_column": coord_col,
                "Coordinate_formula": "Experimental Position = BED column {} + {}".format(
                    coord_col, offset),
            })
            if table["Rows"] != expected_bases:
                raise ValueError("{} output rows do not equal FASTA bases".format(site))
            if table["Missing_at_active_sites"] != 0:
                raise ValueError("{} has active sites without mapped scores".format(site))
            tables.append(table)
            db.close()
        finally:
            if os.path.exists(db_path):
                os.unlink(db_path)

    summary = {
        "Dataset": "GFP6138",
        "FASTA": args.fasta,
        "FASTA_sha256": sha256(args.fasta),
        "Sequences": len(seqs),
        "Reference_bases": expected_bases,
        "Coordinate_mapping": {
            "Donor": "Experimental Position = donor BED column 2 + 1",
            "Acceptor": "Experimental Position = acceptor BED column 3 + 2",
            "Basis": "GFP6138 top-score canonical motif audit and independent experimental active-site motif audit",
        },
        "Coordinate_diagnostic": coordinate_diagnostic,
        "Score_precision": "Original BED score tokens retained; no rounding",
        "Experimental_usage": "Original values, positions, and row order retained",
        "NA_policy": "No score maps to that experimental position after coordinate conversion; never replaced by zero",
        "Experimental_grids": {
            "Donor_rows": donor_grid["rows"],
            "Donor_active_sites": donor_grid["active_sites"],
            "Acceptor_rows": acceptor_grid["rows"],
            "Acceptor_active_sites": acceptor_grid["active_sites"],
        },
        "Tables": tables,
    }
    summary_path = os.path.join(args.outdir, "OpenSpliceAI_GFP6138_merge_summary.json")
    with open(summary_path, "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(json.dumps(summary, indent=2))
    print("COMPLETE: outputs and summary written to {}".format(args.outdir))


if __name__ == "__main__":
    main()

