#!/usr/bin/env python3
"""Extract and validate the paper's position-level AlphaGenome evaluation set.

The original AlphaGenome grids are never modified. Experimental Position is
1-based, while AlphaGenome Pos is 0-based; the validated mapping is:

    Experimental Position = AlphaGenome Pos + 1

Donor motif geometry:   seq[p+1:p+3] == "GT"
Acceptor motif geometry: seq[p-2:p] == "AG"
where p is AlphaGenome Pos.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED_SCORE_COLUMNS = [
    "Gene",
    "Pos",
    "Donor_raw_plus",
    "Acceptor_raw_plus",
    "HeLa_usage_plus",
    "Donor_usage_A_rawtype",
    "Acceptor_usage_A_rawtype",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--context", required=True, type=int)
    p.add_argument("--scores", required=True, type=Path)
    p.add_argument("--donor-universe", required=True, type=Path)
    p.add_argument("--acceptor-universe", required=True, type=Path)
    p.add_argument("--fasta", required=True, type=Path)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--chunksize", type=int, default=250_000)
    return p.parse_args()


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in seqs:
                        raise ValueError(f"Duplicate FASTA ID: {name}")
                    seqs[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                if name is None:
                    raise ValueError("FASTA sequence encountered before first header")
                chunks.append(line)
    if name is not None:
        if name in seqs:
            raise ValueError(f"Duplicate FASTA ID: {name}")
        seqs[name] = "".join(chunks).upper()
    if not seqs:
        raise ValueError("No sequences found in FASTA")
    return seqs


def read_universe(path: Path, site_type: str) -> pd.DataFrame:
    df = pd.read_csv(
        path,
        sep="\t",
        usecols=["Sample", "Position", "Splicing"],
        dtype={"Sample": "string", "Position": "int64", "Splicing": "float64"},
    ).rename(columns={"Sample": "Gene", "Position": "Experimental_Position"})
    if df.empty:
        raise ValueError(f"Empty {site_type} universe: {path}")
    if df[["Gene", "Experimental_Position"]].duplicated().any():
        examples = df.loc[
            df[["Gene", "Experimental_Position"]].duplicated(False),
            ["Gene", "Experimental_Position"],
        ].head()
        raise ValueError(f"Duplicate {site_type} keys:\n{examples}")
    if not np.isfinite(df["Splicing"]).all():
        raise ValueError(f"Non-finite Splicing values in {site_type} universe")
    if not df["Splicing"].between(0, 1).all():
        raise ValueError(f"Splicing outside [0,1] in {site_type} universe")
    df["Pos"] = df["Experimental_Position"] - 1
    df["Site_type"] = site_type
    return df


def validate_motifs(df: pd.DataFrame, seqs: dict[str, str], site_type: str) -> None:
    missing_ids = sorted(set(df["Gene"].astype(str)) - set(seqs))
    if missing_ids:
        raise ValueError(f"{len(missing_ids)} {site_type} IDs absent from FASTA; first={missing_ids[:3]}")

    bad: list[tuple[str, int, int, str]] = []
    for gene, exp_pos, p in df[["Gene", "Experimental_Position", "Pos"]].itertuples(index=False, name=None):
        seq = seqs[str(gene)]
        if p < 0 or p >= len(seq):
            motif = "OUT_OF_RANGE"
        elif site_type == "donor":
            motif = seq[p + 1 : p + 3]
        else:
            motif = seq[p - 2 : p]
        expected = "GT" if site_type == "donor" else "AG"
        if motif != expected:
            bad.append((str(gene), int(exp_pos), int(p), motif))
            if len(bad) >= 10:
                break
    if bad:
        raise ValueError(
            f"Motif/coordinate validation failed for {site_type}; "
            f"expected {'GT' if site_type == 'donor' else 'AG'}; examples={bad}"
        )


def validate_usage_a(df: pd.DataFrame) -> None:
    d = df["Donor_raw_plus"].to_numpy()
    a = df["Acceptor_raw_plus"].to_numpy()
    u = df["HeLa_usage_plus"].to_numpy()
    du = df["Donor_usage_A_rawtype"].to_numpy()
    au = df["Acceptor_usage_A_rawtype"].to_numpy()
    ok = np.where(
        d > a,
        (du == u) & (au == 0),
        np.where(a > d, (au == u) & (du == 0), (du == 0) & (au == 0)),
    )
    if not ok.all():
        raise ValueError(f"USAGE-A assignment failed for {(~ok).sum()} extracted rows")


def main() -> None:
    args = parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    for path in [args.scores, args.donor_universe, args.acceptor_universe, args.fasta]:
        if not path.is_file():
            raise FileNotFoundError(path)

    seqs = read_fasta(args.fasta)
    donor = read_universe(args.donor_universe, "donor")
    acceptor = read_universe(args.acceptor_universe, "acceptor")
    validate_motifs(donor, seqs, "donor")
    validate_motifs(acceptor, seqs, "acceptor")

    targets = pd.concat([donor, acceptor], ignore_index=True)
    expected = {"donor": len(donor), "acceptor": len(acceptor)}
    pieces: list[pd.DataFrame] = []

    for chunk in pd.read_csv(
        args.scores,
        compression="gzip",
        usecols=REQUIRED_SCORE_COLUMNS,
        dtype={"Gene": "string", "Pos": "int64"},
        chunksize=args.chunksize,
    ):
        hit = targets.merge(chunk, on=["Gene", "Pos"], how="inner", validate="many_to_one")
        if not hit.empty:
            pieces.append(hit)

    if not pieces:
        raise ValueError("No score rows matched the experimental universe")
    joined = pd.concat(pieces, ignore_index=True)
    if joined[["Gene", "Experimental_Position", "Site_type"]].duplicated().any():
        raise ValueError("Duplicated rows after score/universe join")

    observed = joined.groupby("Site_type").size().to_dict()
    if observed != expected:
        raise ValueError(f"Incomplete join: expected={expected}, observed={observed}")
    if not np.isfinite(joined[REQUIRED_SCORE_COLUMNS[2:]].to_numpy()).all():
        raise ValueError("Non-finite AlphaGenome values in extracted rows")
    validate_usage_a(joined)

    output_paths = {}
    summary = {
        "context_nt": args.context,
        "coordinate_mapping": "Experimental_Position = AlphaGenome_Pos + 1",
        "usage_method": "A: native plus-strand usage assigned by larger plus-strand RAW type; exact RAW ties unassigned",
        "source_scores": str(args.scores.resolve()),
        "fasta": str(args.fasta.resolve()),
        "n_fasta_sequences": len(seqs),
        "sites": {},
    }
    for site_type in ["donor", "acceptor"]:
        part = joined.loc[joined["Site_type"] == site_type].copy()
        if site_type == "donor":
            part["Raw"] = part["Donor_raw_plus"]
            part["Usage_A"] = part["Donor_usage_A_rawtype"]
        else:
            part["Raw"] = part["Acceptor_raw_plus"]
            part["Usage_A"] = part["Acceptor_usage_A_rawtype"]
        part = part[
            ["Gene", "Experimental_Position", "Pos", "Splicing", "Raw", "Usage_A"]
        ].sort_values(["Gene", "Experimental_Position"])
        out = args.outdir / f"{site_type}_aligned_context_{args.context}.tsv.gz"
        part.to_csv(out, sep="\t", index=False, compression="gzip", float_format="%.17g")
        output_paths[site_type] = out
        summary["sites"][site_type] = {
            "universe": str((args.donor_universe if site_type == "donor" else args.acceptor_universe).resolve()),
            "rows": len(part),
            "genes": int(part["Gene"].nunique()),
            "experimental_position_min": int(part["Experimental_Position"].min()),
            "experimental_position_max": int(part["Experimental_Position"].max()),
            "splicing_positive_gt_0": int((part["Splicing"] > 0).sum()),
            "output": str(out.resolve()),
        }

    manifest = args.outdir / f"validation_context_{args.context}.json"
    manifest.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    print(f"Wrote: {output_paths['donor']}")
    print(f"Wrote: {output_paths['acceptor']}")
    print(f"Wrote: {manifest}")


if __name__ == "__main__":
    main()
