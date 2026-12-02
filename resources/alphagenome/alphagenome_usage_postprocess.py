#!/usr/bin/env python3
"""Derive and compare donor/acceptor AlphaGenome usage scores.

Method A assigns the native positive-strand HeLa-S3 usage value according to
the larger positive-strand SPLICE_SITES probability. Exact RAW ties are left
unassigned.

Method B assigns the same native usage value using canonical motifs and the
coordinate convention validated for AlphaGenome outputs:
  donor at output position p:   sequence[p + 1:p + 3] == "GT"
  acceptor at output position p: sequence[p - 2:p]     == "AG"

The input prediction file is never modified.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd


CONTEXTS = (16384, 131072, 524288, 1048576)
REQUIRED_COLUMNS = (
    "Gene",
    "Pos",
    "Donor_raw_plus",
    "Acceptor_raw_plus",
    "HeLa_usage_plus",
)
USAGE_THRESHOLDS = (0.0, 1e-5, 1e-4, 1e-3, 1e-2, 5e-2)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create and compare RAW-typed and motif-typed usage scores."
    )
    parser.add_argument("--context", type=int, required=True, choices=CONTEXTS)
    parser.add_argument(
        "--fasta", type=Path, default=Path("inputs/BC_GFP_6138_1047nt.fasta")
    )
    parser.add_argument("--results-root", type=Path, default=Path("results/alphagenome"))
    parser.add_argument("--chunksize", type=int, default=200_000)
    parser.add_argument("--expected-genes", type=int, default=6138)
    return parser.parse_args()


def read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []

    with opener(path, "rt") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        raise ValueError(f"Duplicate FASTA identifier: {name}")
                    records[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                if not name:
                    raise ValueError("Empty FASTA identifier")
                chunks = []
            else:
                if name is None:
                    raise ValueError("Sequence encountered before first FASTA header")
                chunks.append(line)

        if name is not None:
            if name in records:
                raise ValueError(f"Duplicate FASTA identifier: {name}")
            records[name] = "".join(chunks).upper()

    if not records:
        raise ValueError(f"No FASTA records found in {path}")
    invalid = {
        gene: sorted(set(seq) - set("ACGTN"))
        for gene, seq in records.items()
        if set(seq) - set("ACGTN")
    }
    if invalid:
        first = next(iter(invalid.items()))
        raise ValueError(f"Invalid FASTA characters, first example: {first}")
    return records


def safe_ratio(numerator: float, denominator: float) -> float | None:
    return numerator / denominator if denominator else None


def initialise_threshold_stats() -> dict[str, dict[str, float]]:
    stats: dict[str, dict[str, float]] = {}
    for threshold in USAGE_THRESHOLDS:
        stats[f"{threshold:.8g}"] = {
            "donor_total": 0,
            "donor_concordant": 0,
            "donor_discordant": 0,
            "donor_tie": 0,
            "acceptor_total": 0,
            "acceptor_concordant": 0,
            "acceptor_discordant": 0,
            "acceptor_tie": 0,
        }
    return stats


def main() -> None:
    args = parse_args()
    if args.chunksize < 1:
        raise ValueError("--chunksize must be positive")

    sequences = read_fasta(args.fasta)
    if len(sequences) != args.expected_genes:
        raise ValueError(
            f"Expected {args.expected_genes} FASTA records, found {len(sequences)}"
        )

    outdir = args.results_root / str(args.context) / "hela_s3"
    input_csv = outdir / "scores_first_6138.csv.gz"
    output_csv = outdir / "usage_typed_AB.csv.gz"
    discrepancies_csv = outdir / "usage_AB_discrepancies.csv.gz"
    summary_json = outdir / "usage_AB_summary.json"

    if not input_csv.is_file():
        raise FileNotFoundError(input_csv)

    output_tmp = output_csv.with_name(output_csv.name + ".tmp")
    discrepancies_tmp = discrepancies_csv.with_name(discrepancies_csv.name + ".tmp")
    summary_tmp = summary_json.with_name(summary_json.name + ".tmp")

    for path in (output_tmp, discrepancies_tmp, summary_tmp):
        if path.exists():
            path.unlink()

    rows_per_gene: Counter[str] = Counter()
    total_rows = 0
    missing_values = 0
    out_of_bounds = 0

    counts = Counter()
    weights = Counter()
    threshold_stats = initialise_threshold_stats()

    output_columns = [
        "Gene",
        "Pos",
        "Donor_raw_plus",
        "Acceptor_raw_plus",
        "HeLa_usage_plus",
        "Donor_usage_A_rawtype",
        "Acceptor_usage_A_rawtype",
        "Donor_usage_B_GT",
        "Acceptor_usage_B_AG",
    ]
    discrepancy_columns = [
        "Gene",
        "Pos",
        "canonical_type_B",
        "type_A",
        "Donor_raw_plus",
        "Acceptor_raw_plus",
        "HeLa_usage_plus",
        "local_sequence_p_minus_2_to_p_plus_2",
    ]

    first_output = True
    first_discrepancy = True

    with gzip.open(output_tmp, "wt", newline="") as output_handle, gzip.open(
        discrepancies_tmp, "wt", newline=""
    ) as discrepancy_handle:
        reader = pd.read_csv(input_csv, compression="gzip", chunksize=args.chunksize)

        for chunk_number, chunk in enumerate(reader, start=1):
            missing_columns = [c for c in REQUIRED_COLUMNS if c not in chunk.columns]
            if missing_columns:
                raise ValueError(f"Missing input columns: {missing_columns}")

            chunk = chunk.loc[:, REQUIRED_COLUMNS].copy()
            chunk["Pos"] = pd.to_numeric(chunk["Pos"], errors="coerce")
            numeric_columns = [
                "Donor_raw_plus",
                "Acceptor_raw_plus",
                "HeLa_usage_plus",
            ]
            for column in numeric_columns:
                chunk[column] = pd.to_numeric(chunk[column], errors="coerce")

            bad = chunk[list(REQUIRED_COLUMNS)].isna().any(axis=1)
            bad |= ~np.isfinite(chunk[numeric_columns]).all(axis=1)
            if bad.any():
                missing_values += int(bad.sum())
                examples = chunk.loc[bad].head(3).to_dict("records")
                raise ValueError(f"Missing/non-finite input values, examples: {examples}")

            chunk["Pos"] = chunk["Pos"].astype(np.int64)
            unknown_genes = sorted(set(chunk["Gene"]) - set(sequences))
            if unknown_genes:
                raise ValueError(f"CSV genes absent from FASTA, examples: {unknown_genes[:3]}")

            gene_array = chunk["Gene"].to_numpy()
            pos = chunk["Pos"].to_numpy(dtype=np.int64)
            donor_raw = chunk["Donor_raw_plus"].to_numpy(dtype=np.float64)
            acceptor_raw = chunk["Acceptor_raw_plus"].to_numpy(dtype=np.float64)
            usage = chunk["HeLa_usage_plus"].to_numpy(dtype=np.float64)

            donor_motif = np.zeros(len(chunk), dtype=bool)
            acceptor_motif = np.zeros(len(chunk), dtype=bool)
            local_sequences = np.empty(len(chunk), dtype=object)

            for row_index, (gene, p) in enumerate(zip(gene_array, pos)):
                seq = sequences[gene]
                if p < 0 or p >= len(seq):
                    out_of_bounds += 1
                    raise ValueError(f"Out-of-bounds position: Gene={gene}, Pos={p}")
                donor_motif[row_index] = seq[p + 1 : p + 3] == "GT"
                acceptor_motif[row_index] = seq[p - 2 : p] == "AG" if p >= 2 else False
                local_sequences[row_index] = seq[max(0, p - 2) : min(len(seq), p + 3)]

            a_donor = donor_raw > acceptor_raw
            a_acceptor = acceptor_raw > donor_raw
            a_tie = donor_raw == acceptor_raw

            donor_concordant = donor_motif & a_donor
            donor_discordant = donor_motif & a_acceptor
            donor_tie = donor_motif & a_tie
            acceptor_concordant = acceptor_motif & a_acceptor
            acceptor_discordant = acceptor_motif & a_donor
            acceptor_tie = acceptor_motif & a_tie

            counts.update(
                {
                    "rawtype_donor": int(a_donor.sum()),
                    "rawtype_acceptor": int(a_acceptor.sum()),
                    "rawtype_tie": int(a_tie.sum()),
                    "canonical_donor_GT": int(donor_motif.sum()),
                    "canonical_acceptor_AG": int(acceptor_motif.sum()),
                    "canonical_both": int((donor_motif & acceptor_motif).sum()),
                    "donor_concordant": int(donor_concordant.sum()),
                    "donor_discordant": int(donor_discordant.sum()),
                    "donor_tie": int(donor_tie.sum()),
                    "acceptor_concordant": int(acceptor_concordant.sum()),
                    "acceptor_discordant": int(acceptor_discordant.sum()),
                    "acceptor_tie": int(acceptor_tie.sum()),
                }
            )

            weights.update(
                {
                    "donor_total_usage": float(usage[donor_motif].sum()),
                    "donor_concordant_usage": float(usage[donor_concordant].sum()),
                    "donor_discordant_usage": float(usage[donor_discordant].sum()),
                    "donor_tie_usage": float(usage[donor_tie].sum()),
                    "acceptor_total_usage": float(usage[acceptor_motif].sum()),
                    "acceptor_concordant_usage": float(usage[acceptor_concordant].sum()),
                    "acceptor_discordant_usage": float(usage[acceptor_discordant].sum()),
                    "acceptor_tie_usage": float(usage[acceptor_tie].sum()),
                }
            )

            for threshold in USAGE_THRESHOLDS:
                key = f"{threshold:.8g}"
                eligible = usage > threshold if threshold == 0.0 else usage >= threshold
                masks = {
                    "donor_total": donor_motif & eligible,
                    "donor_concordant": donor_concordant & eligible,
                    "donor_discordant": donor_discordant & eligible,
                    "donor_tie": donor_tie & eligible,
                    "acceptor_total": acceptor_motif & eligible,
                    "acceptor_concordant": acceptor_concordant & eligible,
                    "acceptor_discordant": acceptor_discordant & eligible,
                    "acceptor_tie": acceptor_tie & eligible,
                }
                for name, mask in masks.items():
                    threshold_stats[key][name] += int(mask.sum())

            chunk["Donor_usage_A_rawtype"] = np.where(a_donor, usage, 0.0)
            chunk["Acceptor_usage_A_rawtype"] = np.where(a_acceptor, usage, 0.0)
            chunk["Donor_usage_B_GT"] = np.where(donor_motif, usage, 0.0)
            chunk["Acceptor_usage_B_AG"] = np.where(acceptor_motif, usage, 0.0)
            chunk.to_csv(
                output_handle,
                index=False,
                header=first_output,
                columns=output_columns,
            )
            first_output = False

            mismatch_donor = donor_motif & ~a_donor
            mismatch_acceptor = acceptor_motif & ~a_acceptor

            discrepancy_frames = []
            for canonical_type, mask in (
                ("donor_GT", mismatch_donor),
                ("acceptor_AG", mismatch_acceptor),
            ):
                if not mask.any():
                    continue
                indices = np.flatnonzero(mask)
                type_a = np.where(
                    a_tie[indices],
                    "tie_unassigned",
                    np.where(a_donor[indices], "donor", "acceptor"),
                )
                discrepancy_frames.append(
                    pd.DataFrame(
                        {
                            "Gene": gene_array[indices],
                            "Pos": pos[indices],
                            "canonical_type_B": canonical_type,
                            "type_A": type_a,
                            "Donor_raw_plus": donor_raw[indices],
                            "Acceptor_raw_plus": acceptor_raw[indices],
                            "HeLa_usage_plus": usage[indices],
                            "local_sequence_p_minus_2_to_p_plus_2": local_sequences[indices],
                        }
                    )
                )

            if discrepancy_frames:
                discrepancy_chunk = pd.concat(discrepancy_frames, ignore_index=True)
                discrepancy_chunk.to_csv(
                    discrepancy_handle,
                    index=False,
                    header=first_discrepancy,
                    columns=discrepancy_columns,
                )
                first_discrepancy = False

            rows_per_gene.update(gene_array.tolist())
            total_rows += len(chunk)
            print(
                f"context={args.context} chunk={chunk_number} rows={total_rows}",
                flush=True,
            )

        if first_discrepancy:
            pd.DataFrame(columns=discrepancy_columns).to_csv(
                discrepancy_handle, index=False, header=True
            )

    fasta_ids = set(sequences)
    csv_ids = set(rows_per_gene)
    if csv_ids != fasta_ids:
        missing = sorted(fasta_ids - csv_ids)[:3]
        extra = sorted(csv_ids - fasta_ids)[:3]
        raise ValueError(f"FASTA/CSV ID mismatch; missing={missing}, extra={extra}")

    incorrect_lengths = {
        gene: rows_per_gene[gene]
        for gene, seq in sequences.items()
        if rows_per_gene[gene] != len(seq)
    }
    if incorrect_lengths:
        examples = list(incorrect_lengths.items())[:3]
        raise ValueError(f"Rows do not equal FASTA length, examples: {examples}")

    expected_rows = sum(map(len, sequences.values()))
    if total_rows != expected_rows:
        raise ValueError(f"Expected {expected_rows} rows, processed {total_rows}")

    for values in threshold_stats.values():
        values["donor_concordance_fraction"] = safe_ratio(
            values["donor_concordant"], values["donor_total"]
        )
        values["acceptor_concordance_fraction"] = safe_ratio(
            values["acceptor_concordant"], values["acceptor_total"]
        )

    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "context": args.context,
        "input_csv": str(input_csv),
        "fasta": str(args.fasta),
        "output_csv": str(output_csv),
        "discrepancies_csv": str(discrepancies_csv),
        "genes": len(sequences),
        "rows": total_rows,
        "coordinate_convention": {
            "donor_GT": "sequence[p+1:p+3] == 'GT'",
            "acceptor_AG": "sequence[p-2:p] == 'AG'",
            "position_indexing": "p is zero-based within original unpadded FASTA sequence",
        },
        "method_A": {
            "donor": "U if Donor_raw_plus > Acceptor_raw_plus else 0",
            "acceptor": "U if Acceptor_raw_plus > Donor_raw_plus else 0",
            "exact_RAW_ties": "both zero (unassigned)",
        },
        "method_B": {
            "donor": "U at canonical GT donor boundaries, otherwise 0",
            "acceptor": "U at canonical AG acceptor boundaries, otherwise 0",
        },
        "counts": dict(counts),
        "usage_weighted": {
            **dict(weights),
            "donor_concordance_fraction": safe_ratio(
                weights["donor_concordant_usage"], weights["donor_total_usage"]
            ),
            "acceptor_concordance_fraction": safe_ratio(
                weights["acceptor_concordant_usage"], weights["acceptor_total_usage"]
            ),
        },
        "by_usage_threshold": threshold_stats,
        "validation": {
            "missing_or_nonfinite_values": missing_values,
            "out_of_bounds_positions": out_of_bounds,
            "all_fasta_ids_present_once_per_position": True,
            "rows_equal_sum_of_fasta_lengths": True,
        },
    }

    with open(summary_tmp, "w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")

    os.replace(output_tmp, output_csv)
    os.replace(discrepancies_tmp, discrepancies_csv)
    os.replace(summary_tmp, summary_json)

    print(f"COMPLETE context={args.context}")
    print(f"  {output_csv}")
    print(f"  {discrepancies_csv}")
    print(f"  {summary_json}")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise

