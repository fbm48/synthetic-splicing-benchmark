#!/usr/bin/env python3
"""Harmonize full-length SpliceAI predictions with GFP6138 experimental grids.

Coordinate conversion established by the sequence-motif diagnostic:
  donor:    final Position = original SpliceAI Position
  acceptor: final Position = original SpliceAI Position

The script preserves experimental row order and usage tokens, and score tokens
without rounding. It requires each input table to contain contiguous blocks by
sequence ID; sequence blocks may appear in different orders in different files.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path


EXPECTED_SCORE_HEADER = [
    "Sequence_ID", "Position", "Nucleotide",
    "Acceptor_Probability", "Donor_Probability",
]
SITE_CONFIG = {
    "Donor": {
        "grid_default": "Don.combined_output.tsv",
        "score_column": 4,
        "offset": 0,
        "output": "Donor_SpliceAI_Splicing.tsv",
    },
    "Acceptor": {
        "grid_default": "Acc.combined_output.tsv",
        "score_column": 3,
        "offset": 0,
        "output": "Acceptor_SpliceAI_Splicing.tsv",
    },
}


def read_fasta(path):
    refs = {}
    name = None
    parts = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in refs:
                        raise ValueError(f"Duplicate FASTA ID: {name}")
                    refs[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise ValueError("Sequence found before FASTA header")
                parts.append("".join(line.split()))
    if name is not None:
        if name in refs:
            raise ValueError(f"Duplicate FASTA ID: {name}")
        refs[name] = "".join(parts).upper()
    if not refs or any(not seq for seq in refs.values()):
        raise ValueError("FASTA is empty or contains an empty sequence")
    return refs


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_score_row(line, line_no, refs):
    fields = line.split()
    if len(fields) != 5:
        raise ValueError(f"Scores line {line_no}: expected 5 columns")
    seq_id = fields[0]
    if seq_id not in refs:
        raise ValueError(f"Scores line {line_no}: unknown sequence ID {seq_id}")
    try:
        pos = int(fields[1])
        acceptor = float(fields[3])
        donor = float(fields[4])
    except ValueError as exc:
        raise ValueError(f"Scores line {line_no}: invalid numeric field") from exc
    if not 1 <= pos <= len(refs[seq_id]):
        raise ValueError(f"Scores line {line_no}: position outside FASTA")
    if not all(math.isfinite(x) and 0 <= x <= 1 for x in (acceptor, donor)):
        raise ValueError(f"Scores line {line_no}: probability outside [0,1]")
    nucleotide = fields[2].upper()
    if nucleotide != refs[seq_id][pos - 1]:
        raise ValueError(
            f"Scores line {line_no}: nucleotide mismatch at {seq_id}:{pos}"
        )
    return seq_id, pos, fields


def index_score_blocks(path, refs):
    """Validate score coverage and record byte offsets for each sequence block."""
    offsets = {}
    rows = 0
    current_id = None
    expected_pos = 1
    seen_ids = set()

    with open(path, "r") as handle:
        header = handle.readline().split()
        if header != EXPECTED_SCORE_HEADER:
            raise ValueError(f"Unexpected score header: {header}")

        line_no = 1
        while True:
            byte_offset = handle.tell()
            line = handle.readline()
            if not line:
                break
            line_no += 1
            seq_id, pos, fields = parse_score_row(line, line_no, refs)

            if seq_id != current_id:
                if current_id is not None:
                    expected_len = len(refs[current_id])
                    if expected_pos != expected_len + 1:
                        raise ValueError(
                            f"Incomplete score block for {current_id}: "
                            f"{expected_pos - 1}/{expected_len} positions"
                        )
                if seq_id in seen_ids:
                    raise ValueError(
                        f"Score rows for {seq_id} are split across non-contiguous blocks"
                    )
                if pos != 1:
                    raise ValueError(
                        f"Score block for {seq_id} starts at Position {pos}, expected 1"
                    )
                if len(seen_ids) >= len(refs):
                    raise ValueError(f"Unexpected extra score block: {seq_id}")
                seen_ids.add(seq_id)
                offsets[seq_id] = byte_offset
                current_id = seq_id
                expected_pos = 1

            if pos != expected_pos:
                raise ValueError(
                    f"Scores line {line_no}: expected {current_id} Position "
                    f"{expected_pos}; found {seq_id} Position {pos}"
                )
            expected_pos += 1
            rows += 1

    if current_id is not None and expected_pos != len(refs[current_id]) + 1:
        raise ValueError(
            f"Incomplete score block for {current_id}: "
            f"{expected_pos - 1}/{len(refs[current_id])} positions"
        )
    missing_ids = set(refs) - seen_ids
    if missing_ids:
        raise ValueError(f"FASTA sequences absent from scores: {len(missing_ids)}")
    expected_rows = sum(map(len, refs.values()))
    if rows != expected_rows:
        raise ValueError(f"Expected {expected_rows} score rows; found {rows}")
    return offsets, rows


def load_one_score_block(path, offset, seq_id, length, score_column):
    """Read one validated sequence block, returning original score tokens by q."""
    values = []
    with open(path, "r") as handle:
        handle.seek(offset)
        for i in range(length):
            line = handle.readline()
            if not line:
                raise ValueError(f"Unexpected end of scores within {seq_id}")
            fields = line.split()
            if (
                len(fields) != 5
                or fields[0] != seq_id
                or int(fields[1]) != i + 1
            ):
                raise ValueError(f"Score block changed or malformed for {seq_id}")
            values.append(fields[score_column])
    return values


def finish_grid_block(seq_id, seen, expected_length, path):
    if seq_id is None:
        return
    if len(seen) != expected_length:
        raise ValueError(
            f"{path}: incomplete positions for {seq_id}: "
            f"{len(seen)}/{expected_length}"
        )


def merge_grid(site, grid_path, score_path, refs, score_offsets, out_path):
    config = SITE_CONFIG[site]
    offset = config["offset"]
    score_column = config["score_column"]
    seen_ids = set()
    current_id = None
    current_seen = set()
    current_scores = None
    rows = matched = missing = shifted_outside = 0
    active = active_with_score = active_missing = active_positive = 0
    scores_equal_zero = 0

    with open(grid_path, "r") as source, open(out_path, "w") as out:
        out.write(f"Sequence_ID\tPosition\tSplicing\t{site}_Probability\n")
        for line_no, line in enumerate(source, start=1):
            fields = line.split()
            if len(fields) != 3:
                raise ValueError(f"{grid_path}:{line_no}: expected 3 columns")
            seq_id = fields[0]
            try:
                pos = int(fields[1])
                usage = float(fields[2])
            except ValueError as exc:
                raise ValueError(f"{grid_path}:{line_no}: invalid numeric field") from exc
            if seq_id not in refs:
                raise ValueError(f"{grid_path}:{line_no}: unknown sequence ID {seq_id}")
            length = len(refs[seq_id])
            if not 1 <= pos <= length:
                raise ValueError(f"{grid_path}:{line_no}: position outside FASTA")
            if not math.isfinite(usage) or usage < 0:
                raise ValueError(f"{grid_path}:{line_no}: invalid experimental usage")

            if seq_id != current_id:
                finish_grid_block(current_id, current_seen, len(refs[current_id]) if current_id else 0, grid_path)
                if seq_id in seen_ids:
                    raise ValueError(
                        f"{grid_path}:{line_no}: sequence {seq_id} appears in "
                        "multiple non-contiguous blocks"
                    )
                seen_ids.add(seq_id)
                current_id = seq_id
                current_seen = set()
                current_scores = load_one_score_block(
                    score_path, score_offsets[seq_id], seq_id, length, score_column
                )

            if pos in current_seen:
                raise ValueError(f"{grid_path}:{line_no}: duplicate {seq_id}:{pos}")
            current_seen.add(pos)

            score_pos = pos - offset
            score_token = "NA"
            if 1 <= score_pos <= length:
                score_token = current_scores[score_pos - 1]
                matched += 1
                if float(score_token) == 0:
                    scores_equal_zero += 1
            else:
                missing += 1

            if usage > 0:
                active += 1
                if score_token == "NA":
                    active_missing += 1
                else:
                    active_with_score += 1
                    if float(score_token) > 0:
                        active_positive += 1

            out.write(f"{seq_id}\t{pos}\t{fields[2]}\t{score_token}\n")
            rows += 1

    finish_grid_block(current_id, current_seen, len(refs[current_id]) if current_id else 0, grid_path)
    missing_ids = set(refs) - seen_ids
    if missing_ids:
        raise ValueError(f"{grid_path}: FASTA sequences absent from grid: {len(missing_ids)}")
    expected_rows = sum(map(len, refs.values()))
    if rows != expected_rows:
        raise ValueError(f"{grid_path}: expected {expected_rows} rows; found {rows}")

    if missing or matched != expected_rows:
        raise ValueError(f"{site}: expected a score at every position")
    return {
        "Site": site,
        "Experimental_input": str(grid_path),
        "Score_input": str(score_path),
        "Coordinate_formula": f"Experimental Position = original SpliceAI Position {offset:+d}",
        "Rows": rows,
        "Matched_scores": matched,
        "Missing_scores": missing,
        "Missing_score_location": None,
        "Shifted_scores_outside_experimental_grid": 0,
        "Active_sites": active,
        "Active_sites_with_score": active_with_score,
        "Active_sites_missing_score": active_missing,
        "Active_sites_with_positive_score": active_positive,
        "Matched_scores_equal_zero": scores_equal_zero,
        "Output": out_path.name.replace(".partial", ""),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Harmonize SpliceAI per-base predictions for GFP6138."
    )
    parser.add_argument("--fasta", default="BC_GFP.fasta")
    parser.add_argument("--scores", default="GFP_6138_seqs.nt11047.out")
    parser.add_argument("--donor-grid", default="Don.combined_output.tsv")
    parser.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    parser.add_argument("--outdir", default="SpliceAI_GFP6138_harmonized_q0")
    args = parser.parse_args()

    fasta_path = Path(args.fasta)
    score_path = Path(args.scores)
    donor_grid = Path(args.donor_grid)
    acceptor_grid = Path(args.acceptor_grid)
    outdir = Path(args.outdir)

    for path in (fasta_path, score_path, donor_grid, acceptor_grid):
        if not path.is_file():
            raise FileNotFoundError(path)
    if outdir.exists():
        raise FileExistsError(f"Output directory already exists: {outdir}")

    refs = read_fasta(fasta_path)
    score_offsets, score_rows = index_score_blocks(score_path, refs)
    outdir.mkdir(parents=True)

    donor_partial = outdir / "Donor_SpliceAI_Splicing.tsv.partial"
    acceptor_partial = outdir / "Acceptor_SpliceAI_Splicing.tsv.partial"

    donor_summary = merge_grid(
        "Donor", donor_grid, score_path, refs, score_offsets, donor_partial
    )
    acceptor_summary = merge_grid(
        "Acceptor", acceptor_grid, score_path, refs, score_offsets, acceptor_partial
    )

    donor_final = outdir / "Donor_SpliceAI_Splicing.tsv"
    acceptor_final = outdir / "Acceptor_SpliceAI_Splicing.tsv"
    donor_partial.replace(donor_final)
    acceptor_partial.replace(acceptor_final)

    summary = {
        "Dataset": "GFP6138",
        "FASTA": str(fasta_path),
        "Sequences": len(refs),
        "Reference_bases": sum(map(len, refs.values())),
        "FASTA_sha256": sha256(fasta_path),
        "Score_input": str(score_path),
        "Score_rows_validated": score_rows,
        "Score_validation": "One score per reference base; all IDs and positions validated; all output nucleotides match FASTA; all probabilities finite and within [0,1].",
        "Coordinate_diagnostic_top_1000": {
            "Donor": {
                "motif_offset_from_q": 1,
                "GT_beginning_percent_at_best_shift": 99.4,
            },
            "Acceptor": {
                "motif_offset_from_q": -1,
                "AG_ending_percent_at_best_shift": 100.0,
            },
            "Shift_definition": "Motif coordinates relative to original score position q. Experimental Position = q in both channels.",
        },
        "Active_site_offset_audit": {
            "Donor": {"N": 4454, "Pearson_q0": 0.672945, "Pearson_previous": -0.006858},
            "Acceptor": {"N": 5242, "Pearson_q0": 0.661562, "Pearson_previous": -0.013639},
        },
        "Score_precision": "Original probability tokens retained without rounding",
        "Experimental_usage": "Original usage strings, positions, and row order retained",
        "NA_policy": "Complete score coverage required at offset zero",
        "Tables": [donor_summary, acceptor_summary],
    }

    summary_path = outdir / "SpliceAI_GFP6138_merge_summary.json"
    summary_tmp = outdir / "SpliceAI_GFP6138_merge_summary.json.partial"
    summary_tmp.write_text(json.dumps(summary, indent=2) + "\n")
    summary_tmp.replace(summary_path)

    print(json.dumps(summary, indent=2))
    print(f"COMPLETE: outputs and summary written to {outdir}")


if __name__ == "__main__":
    main()
