#!/usr/bin/env python3
"""Harmonize full-precision Spliceator GFP6138 scores to experimental positions.

GFP6138 motif audit supports:
  Donor:    experimental Position = original Spliceator Position - 1
  Acceptor: experimental Position = original Spliceator Position + 2

Experimental values, positions, and row order are retained. Original score
tokens are preserved. Scores that map outside the experimental grid remain NA.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import sqlite3
import tempfile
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
                    raise ValueError("Sequence before first FASTA header")
                parts.append("".join(line.split()))
    if name is not None:
        if name in sequences:
            raise ValueError("Duplicate FASTA ID: " + name)
        sequences[name] = "".join(parts).upper()
    if not sequences:
        raise ValueError("No FASTA records found")
    return sequences


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_grid(path, sequences):
    counts = Counter()
    seen = {seq_id: bytearray(len(seq) + 1) for seq_id, seq in sequences.items()}
    active_sites = 0
    rows = 0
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
            if not 1 <= pos <= len(sequences[seq_id]):
                raise ValueError("{}:{}: position outside reference".format(path, line_no))
            if seen[seq_id][pos]:
                raise ValueError("{}:{}: duplicate ID/position".format(path, line_no))
            seen[seq_id][pos] = 1
            counts[seq_id] += 1
            active_sites += int(usage > 0)
            rows += 1

    if set(counts) != set(sequences):
        raise ValueError("{}: grid and FASTA ID sets differ".format(path))
    for seq_id, seq in sequences.items():
        if counts[seq_id] != len(seq) or any(v == 0 for v in seen[seq_id][1:]):
            raise ValueError("{}: incomplete 1..L grid for {}".format(path, seq_id))
    return {"rows": rows, "active_sites": active_sites}


def load_site_scores(csv_path, site, offset, sequences, db_path):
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
    score_min = math.inf
    score_max = -math.inf
    seen = {seq_id: bytearray(len(seq) + 1) for seq_id, seq in sequences.items()}
    batch = []

    try:
        with open(csv_path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter=";")
            required = {"ID", "SS_type", "Position", "Score"}
            if not reader.fieldnames or not required.issubset(reader.fieldnames):
                raise ValueError("{}: expected CSV fields {}".format(csv_path, sorted(required)))
            for line_no, row in enumerate(reader, 2):
                if row["SS_type"] != site:
                    continue
                seq_id = row["ID"]
                if seq_id not in sequences:
                    raise ValueError("{}:{}: unknown FASTA ID {}".format(csv_path, line_no, seq_id))
                try:
                    original_pos = int(row["Position"])
                    score_value = float(row["Score"])
                except (ValueError, TypeError) as exc:
                    raise ValueError("{}:{}: invalid position/score".format(csv_path, line_no)) from exc
                if not math.isfinite(score_value) or not 0 <= score_value <= 1:
                    raise ValueError("{}:{}: score must be finite in [0,1]".format(csv_path, line_no))
                if not 1 <= original_pos <= len(sequences[seq_id]):
                    raise ValueError("{}:{}: score position outside FASTA".format(csv_path, line_no))
                if seen[seq_id][original_pos]:
                    raise ValueError("{}:{}: duplicate {} ID/position".format(
                        csv_path, line_no, site))
                seen[seq_id][original_pos] = 1

                rows += 1
                per_id[seq_id] += 1
                score_min = min(score_min, score_value)
                score_max = max(score_max, score_value)
                mapped_pos = original_pos + offset
                if not 1 <= mapped_pos <= len(sequences[seq_id]):
                    outside += 1
                    continue
                batch.append((seq_id, mapped_pos, row["Score"]))
                if len(batch) >= 50000:
                    try:
                        db.executemany("INSERT INTO scores VALUES (?, ?, ?)", batch)
                    except sqlite3.IntegrityError as exc:
                        raise ValueError("{}: duplicate mapped {} key".format(csv_path, site)) from exc
                    db.commit()
                    batch.clear()

        if batch:
            try:
                db.executemany("INSERT INTO scores VALUES (?, ?, ?)", batch)
            except sqlite3.IntegrityError as exc:
                raise ValueError("{}: duplicate mapped {} key".format(csv_path, site)) from exc
            db.commit()

        if set(per_id) != set(sequences):
            raise ValueError("{}: score IDs differ from FASTA".format(site))
        for seq_id, seq in sequences.items():
            if per_id[seq_id] != len(seq) or any(v == 0 for v in seen[seq_id][1:]):
                raise ValueError("{}: incomplete original score positions for {}".format(site, seq_id))
    except Exception:
        db.close()
        raise

    return db, {
        "Original_score_rows": rows,
        "Score_sequences": len(per_id),
        "Original_score_positions_per_sequence": {
            "minimum": min(per_id.values()),
            "maximum": max(per_id.values()),
        },
        "Original_score_minimum": score_min,
        "Original_score_maximum": score_max,
        "Shifted_score_rows_outside_experimental_grid": outside,
    }


def merge_grid(grid_path, output_path, db, site):
    matched = missing = active_sites = active_missing = active_positive = 0
    matched_zero = 0
    missing_by_position = Counter()
    with open(grid_path) as source, open(output_path, "w") as target:
        target.write("Sequence_ID\tPosition\tSplicing\t{}_score\n".format(site))
        for line_no, raw in enumerate(source, 1):
            fields = raw.split()
            if not fields:
                continue
            seq_id, pos_token, usage_token = fields
            pos = int(pos_token)
            usage = float(usage_token)
            active = usage > 0
            active_sites += int(active)
            found = db.execute(
                "SELECT score FROM scores WHERE seq_id=? AND pos=?",
                (seq_id, pos)
            ).fetchone()
            if found is None:
                score = "NA"
                missing += 1
                missing_by_position[pos] += 1
                active_missing += int(active)
            else:
                score = found[0]
                matched += 1
                value = float(score)
                matched_zero += int(value == 0)
                active_positive += int(active and value > 0)
            target.write("{}\t{}\t{}\t{}\n".format(
                seq_id, pos_token, usage_token, score))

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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", default="BC_GFP.fasta")
    parser.add_argument("--donor-grid", default="Don.combined_output.tsv")
    parser.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    parser.add_argument("--scores", default="Spliceator_all_scores_GFP6138.csv")
    parser.add_argument("--outdir", default="Spliceator_GFP6138_harmonized")
    args = parser.parse_args()

    if os.path.exists(args.outdir):
        raise FileExistsError("Output directory exists; choose a new --outdir: " + args.outdir)
    os.makedirs(args.outdir)

    sequences = read_fasta(args.fasta)
    reference_bases = sum(len(seq) for seq in sequences.values())
    donor_grid = validate_grid(args.donor_grid, sequences)
    acceptor_grid = validate_grid(args.acceptor_grid, sequences)
    if donor_grid["rows"] != acceptor_grid["rows"]:
        raise ValueError("Donor and acceptor grid row counts differ")

    audit = {
        "Experimental_active_site_motif_audit": {
            "Donor": {
                "Best_shift": 1,
                "GT_active_sites": 3549,
                "Active_sites": 4454,
                "Activity_weighted_canonical_percent": 96.92,
            },
            "Acceptor": {
                "Best_shift": -1,
                "AG_active_sites": 4358,
                "Active_sites": 5242,
                "Activity_weighted_canonical_percent": 96.99,
            },
        },
        "Top_1000_score_motif_audit": {
            "Donor": {"Best_score_shift": -1, "GT_beginning_percent": 100.0},
            "Acceptor": {"Best_score_shift": 2, "AG_ending_percent": 94.3},
        },
        "Score_shift_definition": "Experimental Position = original Spliceator Position + shift",
        "Experimental_motif_shift_definition": "Motif anchor = experimental Position + shift",
    }

    jobs = [
        ("Donor", args.donor_grid, -1, "Donor_Spliceator_Splicing.tsv"),
        ("Acceptor", args.acceptor_grid, 2, "Acceptor_Spliceator_Splicing.tsv"),
    ]
    tables = []
    for site, grid_path, offset, filename in jobs:
        fd, db_path = tempfile.mkstemp(prefix="spliceator_gfp_", suffix=".sqlite")
        os.close(fd)
        try:
            db, score_stats = load_site_scores(
                args.scores, site, offset, sequences, db_path
            )
            output_path = os.path.join(args.outdir, filename)
            table = merge_grid(grid_path, output_path, db, site)
            table.update(score_stats)
            table.update({
                "Site": site,
                "Score_input": args.scores,
                "Experimental_input": grid_path,
                "Coordinate_formula": "Experimental Position = original Spliceator Position {:+d}".format(offset),
            })
            if table["Rows"] != reference_bases:
                raise ValueError("{} output row count differs from FASTA bases".format(site))
            tables.append(table)
            db.close()
        finally:
            if os.path.exists(db_path):
                os.unlink(db_path)

    summary = {
        "Dataset": "GFP6138",
        "FASTA": args.fasta,
        "FASTA_sha256": sha256(args.fasta),
        "Sequences": len(sequences),
        "Reference_bases": reference_bases,
        "Coordinate_mapping": {
            "Donor": "Experimental Position = original Spliceator Position - 1",
            "Acceptor": "Experimental Position = original Spliceator Position + 2",
            "Basis": "GFP6138 top-score canonical motif diagnostic and independent experimental active-site motif audit",
        },
        "Coordinate_diagnostic": audit,
        "Score_precision": "Original Spliceator score tokens retained without rounding",
        "Experimental_usage": "Original values, positions, and row order retained",
        "NA_policy": "No score maps to the experimental position after coordinate conversion; never replaced by zero",
        "Experimental_grids": {
            "Donor_rows": donor_grid["rows"],
            "Donor_active_sites": donor_grid["active_sites"],
            "Acceptor_rows": acceptor_grid["rows"],
            "Acceptor_active_sites": acceptor_grid["active_sites"],
        },
        "Tables": tables,
    }

    summary_path = os.path.join(args.outdir, "Spliceator_GFP6138_merge_summary.json")
    with open(summary_path, "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    print(json.dumps(summary, indent=2))
    print("COMPLETE: outputs and summary written to {}".format(args.outdir))


if __name__ == "__main__":
    main()

