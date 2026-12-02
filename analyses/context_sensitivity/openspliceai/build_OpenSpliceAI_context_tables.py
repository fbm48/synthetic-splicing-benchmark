#!/usr/bin/env python3
"""Build validated OpenSpliceAI context-sensitivity tables.

Run from the results_all_GFP_all directory, or provide explicit paths.
The canonical donor/acceptor tables from the paper remain unchanged. Scores
from the four official OpenSpliceAI context models are joined by
(Sample, Position), with extensive consistency checks.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Dict, Iterable

import numpy as np
import pandas as pd


CONTEXTS = (80, 400, 2000, 10000)
EXPECTED_ROWS = {"DONOR": 147_014, "ACCEPTOR": 229_387}
EXPECTED_CONSTRUCTS = 3_125


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path.cwd(),
        help="results_all_GFP_all directory (default: current directory)",
    )
    parser.add_argument(
        "--analysis-dir",
        type=Path,
        default=None,
        help="POSITION_BASED_ANALYSIS_NNSpliceGitHub_OpenSpliceAI10000 directory",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory (default: ROOT/OPEN_SPLICEAI_CONTEXT_SENSITIVITY)",
    )
    parser.add_argument("--chunksize", type=int, default=500_000)
    return parser.parse_args()


def resolve_paths(args: argparse.Namespace):
    root = args.root.resolve()
    analysis = (
        args.analysis_dir.resolve()
        if args.analysis_dir is not None
        else (
            root
            / "../../POSITION_BASED_ANALYSIS_NNSpliceGitHub_OpenSpliceAI10000"
        ).resolve()
    )
    output = (
        args.output_dir.resolve()
        if args.output_dir is not None
        else (root / "OPEN_SPLICEAI_CONTEXT_SENSITIVITY").resolve()
    )

    main = {
        "DONOR": analysis
        / "POSITION_DON_ACC_ACTIVITY_CORR/DONOR/"
        "Donor_merged_splicing_with_donor_GT_compatibility.NA_0s."
        "BESTBC_ONLYGT_RELEVANT_DONOR_20_986_READS_reads50.tsv",
        "ACCEPTOR": analysis
        / "POSITION_DON_ACC_ACTIVITY_CORR/ACCEPTOR/"
        "Acceptor_merged_splicing_with_acceptor_AG_compatibility.NA_0s_"
        "BESTBC_ONLYAG_RELEVANT_ACCEPTOR_71_READS_50reads.tsv",
    }
    folds = (
        analysis
        / "CV_CALIBRATION_5FOLD_80_20_BFGS_FINAL/CV_fold_assignments.tsv"
    )

    def context_file(site: str, context: int) -> Path:
        prefix = "Donor" if site == "DONOR" else "Acceptor"
        filename = f"{prefix}_splicing_OpenspliceAI_Splicing.tsv"
        if context == 10000:
            base = root / "results_all_6138GFP_used_for_final/SpliceAI_5000_10000"
        else:
            base = root / f"results_all_6138GFP_{context}/SpliceAI_5000_{context}"
        return base / "PER_POSITION" / filename

    context_paths = {
        site: {ctx: context_file(site, ctx) for ctx in CONTEXTS}
        for site in ("DONOR", "ACCEPTOR")
    }
    return root, analysis, output, main, folds, context_paths


def require_files(paths: Iterable[Path]) -> None:
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError("Missing required files:\n" + "\n".join(missing))


def finite_numeric(series: pd.Series, label: str) -> pd.Series:
    x = pd.to_numeric(series, errors="coerce")
    if x.isna().any() or not np.isfinite(x.to_numpy()).all():
        raise ValueError(f"{label} contains missing or non-finite values")
    return x


def extract_context_rows(
    path: Path,
    site: str,
    context: int,
    canonical_index: pd.MultiIndex,
    chunksize: int,
) -> pd.DataFrame:
    raw_score = "Donor_score" if site == "DONOR" else "Acceptor_score"
    output_score = f"{site.title()}_OpenSpliceAI_{context}nt"
    parts = []

    reader = pd.read_csv(
        path,
        sep="\t",
        usecols=["Sequence_ID", "Position", "Splicing", raw_score],
        chunksize=chunksize,
        dtype={"Sequence_ID": "string", "Position": "int32"},
    )
    for chunk in reader:
        chunk = chunk.rename(columns={"Sequence_ID": "Sample", raw_score: output_score})
        idx = pd.MultiIndex.from_frame(chunk[["Sample", "Position"]])
        hit = chunk.loc[idx.isin(canonical_index)]
        if not hit.empty:
            parts.append(hit)

    if not parts:
        raise ValueError(f"No canonical keys recovered from {path}")
    out = pd.concat(parts, ignore_index=True)
    if out.duplicated(["Sample", "Position"]).any():
        raise ValueError(f"Duplicate keys recovered from {path}")
    if len(out) != len(canonical_index):
        raise ValueError(
            f"Key recovery failure for {site} {context} nt: "
            f"expected {len(canonical_index):,}, observed {len(out):,}"
        )
    out["Splicing"] = finite_numeric(out["Splicing"], f"{site} {context} Splicing")
    out[output_score] = finite_numeric(out[output_score], output_score)
    return out


def build_site(
    site: str,
    canonical_path: Path,
    context_paths: Dict[int, Path],
    fold_samples: set[str],
    output: Path,
    chunksize: int,
) -> list[dict]:
    prefix = site.title()
    original_score = f"{prefix}_OpenspliceAI"
    canonical = pd.read_csv(canonical_path, sep="\t", low_memory=False)

    required = {"Sample", "Position", "Splicing", original_score}
    absent = required.difference(canonical.columns)
    if absent:
        raise ValueError(f"{site} canonical table lacks columns: {sorted(absent)}")
    if len(canonical) != EXPECTED_ROWS[site]:
        raise ValueError(
            f"Unexpected {site} row count: {len(canonical):,}; "
            f"expected {EXPECTED_ROWS[site]:,}"
        )
    if canonical.duplicated(["Sample", "Position"]).any():
        raise ValueError(f"Duplicate keys in canonical {site} table")
    samples = set(canonical["Sample"].astype(str))
    if len(samples) != EXPECTED_CONSTRUCTS:
        raise ValueError(f"Unexpected number of {site} constructs: {len(samples):,}")
    if samples != fold_samples:
        raise ValueError(f"{site} sample set differs from final CV fold assignments")

    canonical["Position"] = pd.to_numeric(canonical["Position"], errors="raise").astype("int32")
    canonical["Splicing"] = finite_numeric(canonical["Splicing"], f"{site} Splicing")
    canonical[original_score] = finite_numeric(canonical[original_score], original_score)
    canonical_index = pd.MultiIndex.from_frame(canonical[["Sample", "Position"]])

    audit = []
    for context in CONTEXTS:
        extracted = extract_context_rows(
            context_paths[context], site, context, canonical_index, chunksize
        )
        score_col = f"{prefix}_OpenSpliceAI_{context}nt"
        extracted = extracted.rename(columns={"Splicing": f"Splicing_{context}nt"})
        canonical = canonical.merge(
            extracted,
            on=["Sample", "Position"],
            how="left",
            validate="one_to_one",
        )
        if canonical[score_col].isna().any():
            raise ValueError(f"Missing joined scores for {site} {context} nt")
        sp_diff = np.abs(
            canonical["Splicing"].to_numpy()
            - canonical[f"Splicing_{context}nt"].to_numpy()
        )
        max_splicing_difference = float(sp_diff.max(initial=0.0))
        if max_splicing_difference > 1e-12:
            raise ValueError(
                f"Experimental splicing mismatch for {site} {context} nt: "
                f"max difference {max_splicing_difference}"
            )
        canonical = canonical.drop(columns=[f"Splicing_{context}nt"])

        original_difference = math.nan
        if context == 10000:
            score_diff = np.abs(
                canonical[original_score].to_numpy() - canonical[score_col].to_numpy()
            )
            original_difference = float(score_diff.max(initial=0.0))
            if original_difference > 1e-12:
                raise ValueError(
                    f"Canonical {site} OpenSpliceAI scores do not match the "
                    f"10,000-nt processed output (max difference {original_difference})"
                )

        audit.append(
            {
                "site_type": site,
                "context_nt": context,
                "canonical_rows": len(canonical),
                "unique_constructs": canonical["Sample"].nunique(),
                "duplicate_keys": int(canonical.duplicated(["Sample", "Position"]).sum()),
                "missing_context_scores": int(canonical[score_col].isna().sum()),
                "max_splicing_difference": max_splicing_difference,
                "max_difference_from_canonical_10000_score": original_difference,
                "input_file": str(context_paths[context]),
            }
        )

    output_path = output / f"OpenSpliceAI_context_sensitivity_{site}.tsv"
    canonical.to_csv(output_path, sep="\t", index=False, na_rep="NA")
    print(
        f"PASS {site}: {len(canonical):,} rows, "
        f"{canonical['Sample'].nunique():,} constructs -> {output_path}"
    )
    return audit


def main() -> None:
    args = parse_args()
    root, analysis, output, main_paths, folds_path, context_paths = resolve_paths(args)
    required = list(main_paths.values()) + [folds_path]
    required += [p for site_paths in context_paths.values() for p in site_paths.values()]
    require_files(required)
    output.mkdir(parents=True, exist_ok=True)

    folds = pd.read_csv(folds_path, sep="\t", dtype={"Sample": "string"})
    if "Sample" not in folds or folds["Sample"].duplicated().any():
        raise ValueError("Final fold assignments do not contain unique Sample values")
    fold_samples = set(folds["Sample"].astype(str))
    if len(fold_samples) != EXPECTED_CONSTRUCTS:
        raise ValueError(f"Expected 3,125 fold samples; observed {len(fold_samples):,}")

    audit = []
    for site in ("DONOR", "ACCEPTOR"):
        audit.extend(
            build_site(
                site,
                main_paths[site],
                context_paths[site],
                fold_samples,
                output,
                args.chunksize,
            )
        )

    audit_path = output / "OpenSpliceAI_context_table_build_audit.tsv"
    pd.DataFrame(audit).to_csv(audit_path, sep="\t", index=False, na_rep="NA")
    print(f"PASS: canonical 10,000-nt scores reproduced exactly")
    print(f"Audit: {audit_path}")
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
