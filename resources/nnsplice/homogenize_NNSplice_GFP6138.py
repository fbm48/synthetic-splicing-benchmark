#!/usr/bin/env python3
"""Harmonize NNSplice raw predictions with GFP6138 experimental position grids."""

import argparse
import json
import math
import re
from collections import Counter
from pathlib import Path


HEADER_RE = re.compile(r"^Prediction for (.+) \((\d+) bases\):$")
HIT_RE = re.compile(
    r"^Hit \d+: position: (\d+) \.\. (\d+), (exon end|exon start) = (\d+)$"
)
PATTERN_RE = re.compile(r"^Pattern:\s+([ACGTN]+)$", re.IGNORECASE)
SCORE_RE = re.compile(
    r"^Prediction:\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
)


def read_fasta(path):
    refs = {}
    name = None
    parts = []

    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in refs:
                        raise ValueError(f"{path}:{line_number}: duplicate FASTA ID {name}")
                    refs[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            else:
                if name is None:
                    raise ValueError(f"{path}:{line_number}: sequence before FASTA header")
                parts.append("".join(line.split()))

    if name is not None:
        if name in refs:
            raise ValueError(f"{path}: duplicate FASTA ID {name}")
        refs[name] = "".join(parts).upper()

    if not refs:
        raise ValueError(f"{path}: no FASTA records found")
    return refs


def parse_raw(path, site, refs):
    width = 15 if site == "Donor" else 41
    sections = []
    declared_length_deltas = Counter()
    scores = {}
    pending = None
    current_id = None
    hit_count = 0

    with open(path) as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            header = HEADER_RE.match(line)
            if header:
                if pending is not None:
                    raise ValueError(f"{path}:{line_number}: unfinished Hit before next sequence")
                current_id = header.group(1)
                declared_length = int(header.group(2))
                if current_id not in refs:
                    raise ValueError(f"{path}:{line_number}: unknown raw ID {current_id}")
                sections.append(current_id)
                declared_length_deltas[declared_length - len(refs[current_id])] += 1
                continue

            hit = HIT_RE.match(line)
            if hit:
                if current_id is None:
                    raise ValueError(f"{path}:{line_number}: Hit before sequence header")
                if pending is not None:
                    raise ValueError(f"{path}:{line_number}: previous Hit is incomplete")
                start, end, boundary_name, boundary = hit.groups()
                pending = {
                    "line": line_number,
                    "seq_id": current_id,
                    "start": int(start),
                    "end": int(end),
                    "boundary_name": boundary_name,
                    "boundary": int(boundary),
                    "pattern": None,
                }
                continue

            pattern = PATTERN_RE.match(line)
            if pattern:
                if pending is None:
                    raise ValueError(f"{path}:{line_number}: Pattern without Hit")
                pending["pattern"] = pattern.group(1).upper()
                continue

            score_match = SCORE_RE.match(line)
            if score_match and pending is not None:
                if pending["pattern"] is None:
                    raise ValueError(f"{path}:{line_number}: Prediction without Pattern")
                seq_id = pending["seq_id"]
                start = pending["start"]
                end = pending["end"]
                boundary = pending["boundary"]
                sequence = refs[seq_id]
                motif_window = pending["pattern"]
                score_text = score_match.group(1)
                score = float(score_text)

                if not math.isfinite(score) or not 0.0 <= score <= 1.0:
                    raise ValueError(f"{path}:{line_number}: invalid NNSplice score {score_text}")
                if end - start + 1 != width or len(motif_window) != width:
                    raise ValueError(
                        f"{path}:{pending['line']}: expected a {width}-base {site} window"
                    )
                if start < 1 or end > len(sequence):
                    raise ValueError(
                        f"{path}:{pending['line']}: Hit window outside FASTA sequence"
                    )
                if sequence[start - 1:end] != motif_window:
                    raise ValueError(
                        f"{path}:{pending['line']}: reported Pattern differs from FASTA"
                    )

                if site == "Donor":
                    # GFP experimental grids place donor usage on the last
                    # exonic base. The donor GT starts one base downstream.
                    position = start + 6
                    motif_position = start + 7
                    expected_boundary_name = "exon end"
                    expected_boundary = start + 6
                    canonical = sequence[motif_position - 1:motif_position + 1] == "GT"
                else:
                    # GFP experimental grids place acceptor usage on the first
                    # exonic base. The acceptor AG ends one base upstream.
                    position = start + 21
                    motif_position = start + 20
                    expected_boundary_name = "exon start"
                    expected_boundary = start + 21
                    canonical = sequence[motif_position - 2:motif_position] == "AG"

                if pending["boundary_name"] != expected_boundary_name:
                    raise ValueError(
                        f"{path}:{pending['line']}: unexpected boundary field for {site}"
                    )
                if boundary != expected_boundary:
                    raise ValueError(
                        f"{path}:{pending['line']}: exon boundary does not match window Start"
                    )
                if not canonical:
                    raise ValueError(
                        f"{path}:{pending['line']}: expected canonical motif at {site} Position {position}"
                    )

                evaluable_first = 7 if site == "Donor" else 22
                evaluable_last = len(sequence) - (8 if site == "Donor" else 19)
                if not evaluable_first <= position <= evaluable_last:
                    raise ValueError(
                        f"{path}:{pending['line']}: score falls outside complete-window region"
                    )

                key = (seq_id, position)
                if key in scores:
                    raise ValueError(f"{path}:{pending['line']}: duplicate score at {key}")
                scores[key] = score_text
                hit_count += 1
                pending = None

    if pending is not None:
        raise ValueError(f"{path}: incomplete final Hit")
    if len(sections) != len(set(sections)):
        raise ValueError(f"{path}: duplicate raw sequence sections")
    if set(sections) != set(refs):
        missing = sorted(set(refs) - set(sections))[:5]
        extra = sorted(set(sections) - set(refs))[:5]
        raise ValueError(f"{path}: raw/FASTA ID mismatch; missing={missing}, extra={extra}")
    if declared_length_deltas != Counter({1: len(refs)}):
        raise ValueError(
            f"{path}: expected the validated raw header length offset +1 for every FASTA record; "
            f"observed {dict(declared_length_deltas)}"
        )

    return scores, {
        "Raw_sections": len(sections),
        "Unique_raw_IDs": len(set(sections)),
        "Reported_hits": hit_count,
        "Raw_reported_length_minus_FASTA_length": dict(declared_length_deltas),
        "All_patterns_match_FASTA": True,
        "All_exon_boundaries_match": True,
        "All_reported_sites_have_canonical_motifs": True,
    }


def validate_grid(path, refs):
    sequences_seen = set()
    current_id = None
    expected_position = 1
    rows = 0

    def finish_sequence(seq_id, next_position):
        expected_rows = len(refs[seq_id])
        if next_position != expected_rows + 1:
            raise ValueError(
                f"{path}: {seq_id} has {next_position - 1} rows; expected {expected_rows}"
            )

    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 3:
                raise ValueError(f"{path}:{line_number}: expected 3 columns")
            seq_id, position_text, usage = fields
            if seq_id not in refs:
                raise ValueError(f"{path}:{line_number}: unknown experimental ID {seq_id}")
            try:
                position = int(position_text)
                float(usage)
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: invalid Position or Splicing") from exc

            if seq_id != current_id:
                if current_id is not None:
                    finish_sequence(current_id, expected_position)
                if seq_id in sequences_seen:
                    raise ValueError(f"{path}:{line_number}: non-contiguous repeated ID {seq_id}")
                sequences_seen.add(seq_id)
                current_id = seq_id
                expected_position = 1

            if position != expected_position:
                raise ValueError(
                    f"{path}:{line_number}: expected {seq_id} Position {expected_position}, "
                    f"found {position}"
                )
            expected_position += 1
            rows += 1

    if current_id is not None:
        finish_sequence(current_id, expected_position)
    if sequences_seen != set(refs):
        missing = sorted(set(refs) - sequences_seen)[:5]
        extra = sorted(sequences_seen - set(refs))[:5]
        raise ValueError(f"{path}: grid/FASTA ID mismatch; missing={missing}, extra={extra}")
    return rows


def merge_grid(experimental_path, output_path, site, refs, scores):
    column = "Donor_score" if site == "Donor" else "Acceptor_score"
    eval_first = 7 if site == "Donor" else 22
    trim = 8 if site == "Donor" else 19
    rows = 0
    matched_scores = 0
    assigned_zero = 0
    na_count = 0
    active_sites = 0
    active_reported = 0
    active_zero = 0
    active_na = 0
    reported_zero_scores = 0

    with open(experimental_path) as source, open(output_path, "w") as output:
        output.write(f"Sequence_ID\tPosition\tSplicing\t{column}\n")
        for line_number, line in enumerate(source, 1):
            fields = line.split()
            if not fields:
                continue
            seq_id, position_text, usage_text = fields
            position = int(position_text)
            key = (seq_id, position)
            sequence_length = len(refs[seq_id])
            eval_last = sequence_length - trim

            if key in scores:
                if not eval_first <= position <= eval_last:
                    raise ValueError(
                        f"{experimental_path}:{line_number}: reported score outside evaluable region"
                    )
                score_text = scores[key]
                matched_scores += 1
                if float(score_text) == 0.0:
                    reported_zero_scores += 1
                score_state = "reported"
            elif eval_first <= position <= eval_last:
                score_text = "0"
                assigned_zero += 1
                score_state = "zero"
            else:
                score_text = "NA"
                na_count += 1
                score_state = "NA"

            try:
                active = float(usage_text) > 0.0
            except ValueError as exc:
                raise ValueError(
                    f"{experimental_path}:{line_number}: invalid Splicing value {usage_text}"
                ) from exc
            if active:
                active_sites += 1
                if score_state == "reported":
                    active_reported += 1
                elif score_state == "zero":
                    active_zero += 1
                else:
                    active_na += 1

            output.write(
                f"{seq_id}\t{position_text}\t{usage_text}\t{score_text}\n"
            )
            rows += 1

    if matched_scores != len(scores):
        raise ValueError(
            f"{site}: only {matched_scores} of {len(scores)} reported scores were matched"
        )

    return {
        "Site": site,
        "Experimental_input": str(experimental_path),
        "Score_rows": len(scores),
        "Rows": rows,
        "Matched_reported_scores": matched_scores,
        "Assigned_zero_no_prediction_inside_evaluable_region": assigned_zero,
        "NA_outside_evaluable_region": na_count,
        "Active_sites": active_sites,
        "Active_sites_with_reported_score": active_reported,
        "Active_sites_assigned_zero": active_zero,
        "Active_sites_at_NA_boundary": active_na,
        "Reported_scores_equal_zero": reported_zero_scores,
        "Evaluable_range_1based_per_sequence": f"{eval_first}..L-{trim}",
        "Output": str(output_path),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Validate and harmonize NNSplice GFP6138 raw outputs."
    )
    parser.add_argument("--fasta", default="BC_GFP.fasta")
    parser.add_argument("--donor-raw", default="donor.raw")
    parser.add_argument("--acceptor-raw", default="acceptor.raw")
    parser.add_argument("--donor-grid", default="Don.combined_output.tsv")
    parser.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    parser.add_argument("--outdir", default="NNSplice_GFP6138_harmonized")
    args = parser.parse_args()

    refs = read_fasta(args.fasta)
    expected_rows = sum(map(len, refs.values()))
    donor_grid_rows = validate_grid(args.donor_grid, refs)
    acceptor_grid_rows = validate_grid(args.acceptor_grid, refs)
    if donor_grid_rows != expected_rows or acceptor_grid_rows != expected_rows:
        raise ValueError("Experimental grid row totals do not match FASTA base total")

    donor_scores, donor_raw_summary = parse_raw(args.donor_raw, "Donor", refs)
    acceptor_scores, acceptor_raw_summary = parse_raw(args.acceptor_raw, "Acceptor", refs)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    donor_result = merge_grid(
        Path(args.donor_grid), outdir / "Donor_NNSplice_Splicing.tsv",
        "Donor", refs, donor_scores
    )
    acceptor_result = merge_grid(
        Path(args.acceptor_grid), outdir / "Acceptor_NNSplice_Splicing.tsv",
        "Acceptor", refs, acceptor_scores
    )

    summary = {
        "Dataset": "GFP6138",
        "FASTA": args.fasta,
        "Sequences": len(refs),
        "Reference_bases": expected_rows,
        "Experimental_grid_rows": {
            "Donor": donor_grid_rows,
            "Acceptor": acceptor_grid_rows,
        },
        "Score_extraction": "Original Hit scores parsed from donor.raw and acceptor.raw",
        "Score_precision": "Original score tokens retained",
        "Coordinate_mapping": {
            "Donor": "Experimental Position = 1-based Hit window Start + 6 (exon end; GT begins at Position + 1)",
            "Acceptor": "Experimental Position = 1-based Hit window Start + 21 (exon start; AG ends at Position - 1)",
            "Placement_basis": "GFP experimental-grid GT/AG motif audit; raw windows and exon boundaries validated against FASTA",
        },
        "Zero_policy": "No reported prediction inside the complete-window evaluable region",
        "NA_policy": "Outside the complete-window evaluable region, based on FASTA length",
        "Experimental_values": "Original Splicing tokens, coordinates, and row order retained",
        "Raw_validation": {
            "Donor": donor_raw_summary,
            "Acceptor": acceptor_raw_summary,
        },
        "Tables": [donor_result, acceptor_result],
    }
    summary_path = outdir / "NNSplice_GFP6138_merge_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"COMPLETE: outputs and summary written to {outdir}")


if __name__ == "__main__":
    main()
