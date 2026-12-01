#!/usr/bin/env python3
"""Harmonize per-position SpliceFinder scores with GFP6138 experimental grids.

Coordinates are converted from the score's canonical motif anchor to the
experimental-grid coordinate using offsets supported by active-site motif audit:
    donor experimental Position   = score Position - 1
    acceptor experimental Position = score Position + 1
"""
import argparse
import json
import math
from pathlib import Path


def read_fasta(path):
    records = []
    seen = set()
    name = None
    chunks = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                if not name or name in seen:
                    raise ValueError(f"Empty or duplicate FASTA ID: {name!r}")
                seen.add(name)
                chunks = []
            else:
                if name is None:
                    raise ValueError("Sequence encountered before FASTA header")
                chunks.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    if not records:
        raise ValueError(f"No FASTA records in {path}")
    return records


def next_data_line(handle, path, line_number):
    line = handle.readline()
    if line == "":
        raise ValueError(f"{path}: ended before expected row {line_number}")
    fields = line.split()
    if not fields:
        raise ValueError(f"{path}:{line_number}: blank row")
    return fields


def main():
    parser = argparse.ArgumentParser(
        description="Validate and harmonize GFP6138 SpliceFinder scores."
    )
    parser.add_argument("--fasta", default="BC_GFP.fasta")
    parser.add_argument("--scores", default="SpliceFinder_per_position_scores.tsv")
    parser.add_argument("--donor-grid", default="Don.combined_output.tsv")
    parser.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    parser.add_argument("--outdir", default="SpliceFinder_GFP6138_harmonized")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    if outdir.exists():
        raise FileExistsError(
            f"Output directory already exists: {outdir}; choose a new --outdir"
        )

    refs = read_fasta(args.fasta)
    expected_rows = sum(len(seq) for _, seq in refs)
    outdir.mkdir(parents=True)
    donor_tmp = outdir / "Donor_Splicefinder_Splicing.tsv.partial"
    acceptor_tmp = outdir / "Acceptor_Splicefinder_Splicing.tsv.partial"

    donor_stats = {
        "Score_rows": 0, "Matched_scores": 0, "Missing_scores": 0,
        "Shifted_scores_outside_experimental_grid": 0, "Active_sites": 0,
        "Active_sites_with_score": 0, "Active_sites_missing_score": 0,
        "Active_sites_with_positive_score": 0, "Scores_equal_zero": 0,
    }
    acceptor_stats = dict(donor_stats)

    with open(args.scores) as score_in, \
         open(args.donor_grid) as donor_in, \
         open(args.acceptor_grid) as acceptor_in, \
         open(donor_tmp, "w") as donor_out, \
         open(acceptor_tmp, "w") as acceptor_out:

        header = score_in.readline().split()
        required = ["Sequence_ID", "Position", "Donor_score", "Acceptor_score"]
        if header != required:
            raise ValueError(f"Unexpected score header: {header!r}; expected {required!r}")

        donor_out.write("Sequence_ID\tPosition\tSplicing\tDonor_score\n")
        acceptor_out.write("Sequence_ID\tPosition\tSplicing\tAcceptor_score\n")

        score_line = 1
        donor_line = 0
        acceptor_line = 0

        for seq_id, seq in refs:
            length = len(seq)
            donor_by_position = {}
            acceptor_by_position = {}

            for score_pos in range(1, length + 1):
                score_line += 1
                fields = next_data_line(score_in, args.scores, score_line)
                if len(fields) != 4:
                    raise ValueError(f"{args.scores}:{score_line}: expected 4 columns")
                row_id, pos_text, donor_text, acceptor_text = fields
                if row_id != seq_id or int(pos_text) != score_pos:
                    raise ValueError(
                        f"{args.scores}:{score_line}: expected {seq_id} position "
                        f"{score_pos}; found {row_id} position {pos_text}"
                    )
                donor_score = float(donor_text)
                acceptor_score = float(acceptor_text)
                if (not math.isfinite(donor_score) or not 0 <= donor_score <= 1
                        or not math.isfinite(acceptor_score)
                        or not 0 <= acceptor_score <= 1):
                    raise ValueError(f"{args.scores}:{score_line}: invalid score")

                donor_stats["Score_rows"] += 1
                acceptor_stats["Score_rows"] += 1

                donor_target = score_pos - 1
                if 1 <= donor_target <= length:
                    donor_by_position[donor_target] = donor_text
                else:
                    donor_stats["Shifted_scores_outside_experimental_grid"] += 1

                acceptor_target = score_pos + 1
                if 1 <= acceptor_target <= length:
                    acceptor_by_position[acceptor_target] = acceptor_text
                else:
                    acceptor_stats["Shifted_scores_outside_experimental_grid"] += 1

            for position in range(1, length + 1):
                donor_line += 1
                donor_fields = next_data_line(donor_in, args.donor_grid, donor_line)
                if len(donor_fields) != 3:
                    raise ValueError(f"{args.donor_grid}:{donor_line}: expected 3 columns")
                donor_id, donor_pos_text, donor_usage = donor_fields
                if donor_id != seq_id or int(donor_pos_text) != position:
                    raise ValueError(
                        f"{args.donor_grid}:{donor_line}: expected {seq_id} position "
                        f"{position}; found {donor_id} position {donor_pos_text}"
                    )

                acceptor_line += 1
                acceptor_fields = next_data_line(
                    acceptor_in, args.acceptor_grid, acceptor_line
                )
                if len(acceptor_fields) != 3:
                    raise ValueError(
                        f"{args.acceptor_grid}:{acceptor_line}: expected 3 columns"
                    )
                acceptor_id, acceptor_pos_text, acceptor_usage = acceptor_fields
                if acceptor_id != seq_id or int(acceptor_pos_text) != position:
                    raise ValueError(
                        f"{args.acceptor_grid}:{acceptor_line}: expected {seq_id} "
                        f"position {position}; found {acceptor_id} position "
                        f"{acceptor_pos_text}"
                    )

                try:
                    donor_active = float(donor_usage) > 0
                    acceptor_active = float(acceptor_usage) > 0
                except ValueError as exc:
                    raise ValueError("Invalid experimental usage value") from exc

                donor_score = donor_by_position.get(position, "NA")
                if donor_score == "NA":
                    donor_stats["Missing_scores"] += 1
                    if donor_active:
                        donor_stats["Active_sites"] += 1
                        donor_stats["Active_sites_missing_score"] += 1
                else:
                    donor_stats["Matched_scores"] += 1
                    if float(donor_score) == 0:
                        donor_stats["Scores_equal_zero"] += 1
                    if donor_active:
                        donor_stats["Active_sites"] += 1
                        donor_stats["Active_sites_with_score"] += 1
                        if float(donor_score) > 0:
                            donor_stats["Active_sites_with_positive_score"] += 1
                donor_out.write(
                    f"{seq_id}\t{donor_pos_text}\t{donor_usage}\t{donor_score}\n"
                )

                acceptor_score = acceptor_by_position.get(position, "NA")
                if acceptor_score == "NA":
                    acceptor_stats["Missing_scores"] += 1
                    if acceptor_active:
                        acceptor_stats["Active_sites"] += 1
                        acceptor_stats["Active_sites_missing_score"] += 1
                else:
                    acceptor_stats["Matched_scores"] += 1
                    if float(acceptor_score) == 0:
                        acceptor_stats["Scores_equal_zero"] += 1
                    if acceptor_active:
                        acceptor_stats["Active_sites"] += 1
                        acceptor_stats["Active_sites_with_score"] += 1
                        if float(acceptor_score) > 0:
                            acceptor_stats["Active_sites_with_positive_score"] += 1
                acceptor_out.write(
                    f"{seq_id}\t{acceptor_pos_text}\t{acceptor_usage}\t{acceptor_score}\n"
                )

        for handle, path in (
            (score_in, args.scores),
            (donor_in, args.donor_grid),
            (acceptor_in, args.acceptor_grid),
        ):
            if handle.readline() != "":
                raise ValueError(f"{path}: contains rows beyond FASTA coverage")

    for site, stats in (("Donor", donor_stats), ("Acceptor", acceptor_stats)):
        if stats["Score_rows"] != expected_rows:
            raise ValueError(f"{site}: score row count differs from FASTA base count")
        if stats["Matched_scores"] + stats["Missing_scores"] != expected_rows:
            raise ValueError(f"{site}: output grid accounting does not sum to expected rows")

    summary = {
        "Dataset": "GFP6138",
        "FASTA": args.fasta,
        "Sequences": len(refs),
        "Reference_bases": expected_rows,
        "Coordinate_mapping": {
            "Donor": "Experimental Position = score Position - 1",
            "Acceptor": "Experimental Position = score Position + 1",
            "Basis": (
                "Active-site motif audit: GT begins at experimental Position + 1 "
                "(96.92% of active-site usage); AG ends at experimental Position - 1 "
                "(96.99% of active-site usage). SpliceFinder score Position is the "
                "GT beginning for donor and AG ending for acceptor."
            ),
        },
        "Score_precision": "Original score tokens retained; no rounding",
        "Experimental_usage": "Original values and row order retained",
        "NA_policy": "No score maps to that experimental position after coordinate conversion",
        "Tables": [
            {
                "Site": "Donor",
                "Score_input": args.scores,
                "Experimental_input": args.donor_grid,
                "Output": "Donor_Splicefinder_Splicing.tsv",
                **donor_stats,
            },
            {
                "Site": "Acceptor",
                "Score_input": args.scores,
                "Experimental_input": args.acceptor_grid,
                "Output": "Acceptor_Splicefinder_Splicing.tsv",
                **acceptor_stats,
            },
        ],
    }
    summary_path = outdir / "SpliceFinder_GFP6138_merge_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    donor_tmp.replace(outdir / "Donor_Splicefinder_Splicing.tsv")
    acceptor_tmp.replace(outdir / "Acceptor_Splicefinder_Splicing.tsv")
    print(json.dumps(summary, indent=2))
    print(f"COMPLETE: outputs and summary written to {outdir}")


if __name__ == "__main__":
    main()
