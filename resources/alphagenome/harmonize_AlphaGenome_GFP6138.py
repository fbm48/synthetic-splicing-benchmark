#!/usr/bin/env python3
"""Harmonize AlphaGenome GFP6138 RAW and method-A USAGE tracks.

All inputs are read-only. The script requires the raw AlphaGenome CSV and
both experimental grids to have the same Gene/position row order; it checks
this explicitly before committing complete outputs.
"""
import argparse
import csv
import hashlib
import json
import math
import os
import sys
from pathlib import Path

EXPECTED_HEADER = [
    "Gene", "Pos", "Donor_raw_plus", "Acceptor_raw_plus",
    "Donor_raw_minus", "Acceptor_raw_minus",
    "HeLa_usage_plus", "HeLa_usage_minus",
]
OFFSET = 1


def read_fasta(path):
    records = {}
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        raise ValueError(f"Duplicate FASTA ID: {name}")
                    records[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                if name is None:
                    raise ValueError("Sequence found before FASTA header")
                chunks.append("".join(line.split()))
    if name is not None:
        if name in records:
            raise ValueError(f"Duplicate FASTA ID: {name}")
        records[name] = "".join(chunks).upper()
    if not records:
        raise ValueError("No FASTA records found")
    return records


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def grid_rows(path, label):
    with open(path) as handle:
        for line_no, line in enumerate(handle, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 3:
                raise ValueError(f"{path}:{line_no}: expected ID, Position, Splicing")
            name, pos_text, splicing = fields
            try:
                pos = int(pos_text)
                value = float(splicing)
            except ValueError as exc:
                raise ValueError(f"{path}:{line_no}: invalid position/value") from exc
            if not math.isfinite(value) or value < 0 or value > 1:
                raise ValueError(f"{path}:{line_no}: Splicing outside [0,1]")
            yield name, pos, splicing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", default="BC_GFP.fasta")
    parser.add_argument("--raw", default="scores_first_6138.csv.gz")
    parser.add_argument("--donor-grid", default="Don.combined_output.tsv")
    parser.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    parser.add_argument("--outdir", default="AlphaGenome_GFP6138_harmonized")
    args = parser.parse_args()

    paths = {key: Path(value) for key, value in {
        "fasta": args.fasta, "raw": args.raw,
        "donor_grid": args.donor_grid, "acceptor_grid": args.acceptor_grid,
    }.items()}
    for label, path in paths.items():
        if not path.is_file():
            raise FileNotFoundError(f"{label} input not found: {path}")

    fasta = read_fasta(paths["fasta"])
    lengths = {name: len(seq) for name, seq in fasta.items()}
    expected_rows = sum(lengths.values())
    fasta_hash = sha256(paths["fasta"])
    output_dir = Path(args.outdir)
    output_dir.mkdir(parents=True, exist_ok=False)

    names = {
        (site, mode): f"{site}_splicing_Alphagenome_{mode}_Splicing.tsv"
        for site in ("Donor", "Acceptor")
        for mode in ("RAW", "USAGE")
    }
    score_columns = {"Donor": "Donor_score", "Acceptor": "Acceptor_score"}
    partials = {key: output_dir / (name + ".partial") for key, name in names.items()}
    finals = {key: output_dir / name for key, name in names.items()}
    rows = {site: 0 for site in ("Donor", "Acceptor")}
    active = {site: 0 for site in rows}
    positive = {(site, mode): 0 for site in rows for mode in ("RAW", "USAGE")}
    zeros = {(site, mode): 0 for site in rows for mode in ("RAW", "USAGE")}
    assignment = {"donor": 0, "acceptor": 0, "tie_unassigned": 0}
    usage_sum = {"donor": 0.0, "acceptor": 0.0, "tie_unassigned": 0.0}
    seen = {name: bytearray(length) for name, length in lengths.items()}

    try:
        with open(paths["donor_grid"]) as donor_handle, \
             open(paths["acceptor_grid"]) as acceptor_handle, \
             open(partials[("Donor", "RAW")], "w") as d_raw, \
             open(partials[("Donor", "USAGE")], "w") as d_usage, \
             open(partials[("Acceptor", "RAW")], "w") as a_raw, \
             open(partials[("Acceptor", "USAGE")], "w") as a_usage, \
             __import__("gzip").open(paths["raw"], "rt", newline="") as raw_handle:
            writers = {
                ("Donor", "RAW"): d_raw,
                ("Donor", "USAGE"): d_usage,
                ("Acceptor", "RAW"): a_raw,
                ("Acceptor", "USAGE"): a_usage,
            }
            for (site, mode), handle in writers.items():
                handle.write(f"Sequence_ID\tPosition\tSplicing\t{score_columns[site]}\n")

            reader = csv.reader(raw_handle)
            header = next(reader, None)
            if header != EXPECTED_HEADER:
                raise ValueError(f"Unexpected AlphaGenome header: {header}")
            donor_iter = grid_rows(paths["donor_grid"], "Donor")
            acceptor_iter = grid_rows(paths["acceptor_grid"], "Acceptor")

            for line_no, row in enumerate(reader, 2):
                if len(row) != len(EXPECTED_HEADER):
                    raise ValueError(f"{paths['raw']}:{line_no}: expected 8 CSV fields")
                gene = row[0]
                if gene not in fasta:
                    raise ValueError(f"{paths['raw']}:{line_no}: unknown Gene {gene}")
                q = int(row[1])
                if q < 0 or q >= lengths[gene]:
                    raise ValueError(f"{paths['raw']}:{line_no}: Pos out of range: {q}")
                if seen[gene][q]:
                    raise ValueError(f"{paths['raw']}:{line_no}: duplicate Gene/Pos {gene}:{q}")
                seen[gene][q] = 1
                pos = q + OFFSET

                try:
                    donor_score = float(row[2])
                    acceptor_score = float(row[3])
                    usage_value = float(row[6])
                except ValueError as exc:
                    raise ValueError(f"{paths['raw']}:{line_no}: invalid score token") from exc
                if not all(math.isfinite(x) and x >= 0 for x in
                           (donor_score, acceptor_score, usage_value)):
                    raise ValueError(f"{paths['raw']}:{line_no}: nonfinite/negative score")
                if not 0 <= usage_value <= 1:
                    raise ValueError(f"{paths['raw']}:{line_no}: HeLa usage outside [0,1]")

                try:
                    drow = next(donor_iter)
                    arow = next(acceptor_iter)
                except StopIteration as exc:
                    raise ValueError("Experimental grid ended before the raw score file") from exc
                expected = (gene, pos)
                if drow[:2] != expected:
                    raise ValueError(
                        f"Donor grid order/key mismatch at raw row {line_no}: "
                        f"expected {expected}, found {drow[:2]}"
                    )
                if arow[:2] != expected:
                    raise ValueError(
                        f"Acceptor grid order/key mismatch at raw row {line_no}: "
                        f"expected {expected}, found {arow[:2]}"
                    )

                if donor_score > acceptor_score:
                    donor_usage, acceptor_usage = row[6], "0"
                    assignment["donor"] += 1
                    usage_sum["donor"] += usage_value
                elif acceptor_score > donor_score:
                    donor_usage, acceptor_usage = "0", row[6]
                    assignment["acceptor"] += 1
                    usage_sum["acceptor"] += usage_value
                else:
                    donor_usage = acceptor_usage = "0"
                    assignment["tie_unassigned"] += 1
                    usage_sum["tie_unassigned"] += usage_value

                d_splicing, a_splicing = drow[2], arow[2]
                if float(d_splicing) > 0:
                    active["Donor"] += 1
                if float(a_splicing) > 0:
                    active["Acceptor"] += 1
                values = {
                    ("Donor", "RAW"): row[2],
                    ("Donor", "USAGE"): donor_usage,
                    ("Acceptor", "RAW"): row[3],
                    ("Acceptor", "USAGE"): acceptor_usage,
                }
                splicing_values = {"Donor": d_splicing, "Acceptor": a_splicing}
                for key, handle in writers.items():
                    site, mode = key
                    score_token = values[key]
                    handle.write(f"{gene}\t{pos}\t{splicing_values[site]}\t{score_token}\n")
                    if float(score_token) > 0:
                        positive[key] += 1
                    elif float(score_token) == 0:
                        zeros[key] += 1
                    rows[site] += 1 if mode == "RAW" else 0

            try:
                extra_d = next(donor_iter)
            except StopIteration:
                extra_d = None
            try:
                extra_a = next(acceptor_iter)
            except StopIteration:
                extra_a = None
            if extra_d is not None or extra_a is not None:
                raise ValueError("Experimental grids contain rows after the raw score file ended")

        if sum(rows.values()) != expected_rows * 2:
            raise ValueError(f"Unexpected output row count: {rows}")
        incomplete = [(gene, sum(1 for x in seen[gene] if not x), lengths[gene])
                      for gene in fasta if not all(seen[gene])]
        if incomplete:
            raise ValueError(f"Raw AlphaGenome positions incomplete: {incomplete[:5]}")
        if rows["Donor"] != expected_rows or rows["Acceptor"] != expected_rows:
            raise ValueError(f"Unexpected rows per site: {rows}")

        for key, partial in partials.items():
            os.replace(partial, finals[key])

        summary = {
            "Dataset": "GFP6138",
            "FASTA": str(paths["fasta"]),
            "FASTA_sha256": fasta_hash,
            "Sequences": len(fasta),
            "Reference_bases": expected_rows,
            "Raw_input": str(paths["raw"]),
            "Raw_rows_validated": expected_rows,
            "Experimental_inputs": {
                "Donor": str(paths["donor_grid"]),
                "Acceptor": str(paths["acceptor_grid"]),
            },
            "Coordinate_mapping": {
                "Donor": "Experimental Position = zero-based AlphaGenome Pos + 1",
                "Acceptor": "Experimental Position = zero-based AlphaGenome Pos + 1",
                "Basis": "GFP6138 raw top-score canonical motif audit; donor GT begins at experimental Position + 1 and acceptor AG ends at experimental Position - 1",
            },
            "Method_A_assignment": {
                "Rule": "At each original Gene/Pos, assign HeLa_usage_plus to the larger of Donor_raw_plus and Acceptor_raw_plus; the non-winning role is zero; exact ties assign zero to both",
                "Assignment_counts": assignment,
                "HeLa_usage_plus_sums": usage_sum,
                "Assignment_before_coordinate_conversion": True,
            },
            "Score_precision": "Original AlphaGenome score tokens retained; no rounding",
            "Experimental_usage": "Original Splicing tokens, positions, and row order retained",
            "NA_policy": "No NA expected: Pos+1 maps the complete 0..1046 score grid to experimental positions 1..1047",
            "Rows_per_output": expected_rows,
            "Tables": [
                {
                    "Site": site,
                    "Mode": mode,
                    "Rows": rows[site],
                    "Active_sites": active[site],
                    "Scores_positive": positive[(site, mode)],
                    "Scores_equal_zero": zeros[(site, mode)],
                    "Output": str(finals[(site, mode)]),
                }
                for site in ("Donor", "Acceptor") for mode in ("RAW", "USAGE")
            ],
        }
        summary_path = output_dir / "AlphaGenome_GFP6138_merge_summary.json"
        summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary, indent=2))
        print(f"COMPLETE: four outputs and summary written to {output_dir}")
    except Exception:
        for partial in partials.values():
            try:
                partial.unlink()
            except FileNotFoundError:
                pass
        try:
            output_dir.rmdir()
        except OSError:
            pass
        raise


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
