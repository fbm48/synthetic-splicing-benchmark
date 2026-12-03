#!/usr/bin/env python3
"""Merge the final position tables for GFP6138, DoE or ORFeome."""

import argparse
from contextlib import ExitStack
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import tempfile

# Column label, predictor directory, GFP6138 final directory,
# DoE final directory, and source basename after the site prefix.
SOURCES = [
    ("NNSplice", "NNSplice", "NNSplice_GFP6138_harmonized_corrected", "NNSplice_DoE_harmonized", "NNSplice"),
    ("Alphagenome-RAW", "AlphaGenome", "AlphaGenome_GFP6138_harmonized", "AlphaGenome_DoE_harmonized", "splicing_Alphagenome_RAW"),
    ("Alphagenome-USAGE", "AlphaGenome", "AlphaGenome_GFP6138_harmonized", "AlphaGenome_DoE_harmonized", "splicing_Alphagenome_USAGE"),
    ("GeneSplicer", "GeneSplicer", "GeneSplicer_GFP_harmonized", "GeneSplicer_DoE_harmonized", "GeneSplicer"),
    ("MaxEntScan", "MaxEntScan", "MaxEntScan_GFP_harmonized", "MaxEntScan_DoE_harmonized", "MaxEntScan"),
    ("OpenspliceAI", "openspliceai", "OpenSpliceAI_GFP6138_harmonized", "OpenSpliceAI_DoE_harmonized", "splicing_OpenspliceAI"),
    ("PSSM", "PSSM", "PSSM_GFP_harmonized", "PSSM_DoE_harmonized", "PSSM"),
    ("SpliceAI", "SpliceAI", "SpliceAI_GFP6138_harmonized", "SpliceAI_DoE_harmonized_corrected", "SpliceAI"),
    ("Spliceator", "Spliceator", "Spliceator_GFP6138_harmonized", "Spliceator_DoE_harmonized", "Spliceator"),
    ("Splicefinder", "SpliceFinder", "SpliceFinder_GFP6138_harmonized", "SpliceFinder_DoE_harmonized", "Splicefinder"),
    ("Splicetransformer", "SpliceTransformer", "SpliceTransformer_GFP6138_harmonized", "SpliceTransformer_DoE_harmonized", "Splicetransformer"),
    ("Pangolin-RAW", "Pangolin", "Pangolin_GFP6138_harmonized", "Pangolin_DoE_harmonized", "Pangolin_RAW"),
    ("Pangolin-USAGE", "Pangolin", "Pangolin_GFP6138_harmonized", "Pangolin_DoE_harmonized", "Pangolin_USAGE"),
]
REFERENCES = {
    "GFP6138": ("BC_GFP.fasta", 6138, "a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4"),
    "DoE": ("MOH195.fa", 195, "7c1dde8e4342703f5b58f79e82b41bd11680d1c493f515bb049a84b600ed21cf"),
    "ORFeome": ("689ORF_CONTEXT_5ORF3bfbc.fasta", 689, "126183af57531306776673f331fac1b1d81fc0d23c5c7f314473cb64c8b6ae7b"),
}
SITES = {"Donor": "Don.combined_output.tsv", "Acceptor": "Acc.combined_output.tsv"}
MISSING = {b"", b"NA", b"NaN", b"nan"}


def reference_ids(path, count, digest, orfeome=False):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"Unexpected FASTA SHA-256: {path}")
    lengths = {}
    sample = None
    for line in raw.splitlines():
        if line.startswith(b">"):
            sample = line[1:].split()[0]
            if sample in lengths:
                raise ValueError(f"Duplicate FASTA ID: {sample!r}")
            lengths[sample] = 0
        elif line.strip():
            lengths[sample] += len(b"".join(line.split()))
    dimensions_ok = (sum(lengths.values()) == 758965 and all(lengths.values())
                     if orfeome else set(lengths.values()) == {1047})
    if len(lengths) != count or not dimensions_ok:
        raise ValueError(f"Unexpected FASTA dimensions: {path}")
    return lengths


def check_header(handle, path, site):
    fields = handle.readline().rstrip(b"\r\n").split(b"\t")
    if (len(fields) != 4 or fields[0] not in (b"Sequence_ID", b"Sample", b"BC")
            or fields[1:3] != [b"Position", b"Splicing"]
            or fields[3] not in {(site + suffix).encode() for suffix in ("_score", "_Probability")}):
        raise ValueError(f"{path}: unexpected header {fields!r}")


def index_blocks(handle, path, lengths):
    """Index contiguous stretches of rows so inputs can have different ID orders."""
    blocks = {}
    previous = None
    offset = handle.tell()
    for line in handle:
        sample = line.split(None, 1)[0] if line.strip() else None
        if sample != previous or not blocks:
            if sample not in lengths:
                raise ValueError(f"{path}: invalid sequence ID at byte {offset}: {sample!r}")
            blocks.setdefault(sample, []).append(offset)
            previous = sample
        offset += len(line)
    if blocks.keys() != lengths.keys():
        raise ValueError(f"{path}: missing FASTA IDs: {list(lengths.keys() - blocks.keys())[:5]!r}")
    return blocks


def rows_for(handle, offsets, path, sample, length, scored):
    rows = {}
    for offset in offsets:
        handle.seek(offset)
        for line in handle:
            fields = line.rstrip(b"\r\n").split(b"\t") if scored else line.split()
            if not fields or fields[0] != sample:
                break
            if len(fields) != (4 if scored else 3):
                raise ValueError(f"{path}: invalid row {line[:160]!r}")
            pos = int(fields[1])
            if not 1 <= pos <= length or pos in rows:
                raise ValueError(f"{path}: duplicate or invalid key {sample!r}:{pos}")
            rows[pos] = fields[2:]
    if len(rows) != length:
        raise ValueError(f"{path}: incomplete construct {sample!r}: {len(rows)}/{length}")
    return rows


def merge_site(site, grid_path, sources, lengths, stage):
    output = stage / f"{site}_merged_splicing.tsv"
    stats = {name: {"missing": 0, "zeros": 0, "missing_at_active": 0}
             for name, _ in sources}
    rows_written = active_sites = 0
    with ExitStack() as stack:
        grid = stack.enter_context(grid_path.open("rb"))
        grid_blocks = index_blocks(grid, grid_path, lengths)
        if any(len(offsets) != 1 for offsets in grid_blocks.values()):
            raise ValueError(f"{grid_path}: experimental rows must be grouped by construct")
        inputs = []
        for name, path in sources:
            handle = stack.enter_context(path.open("rb"))
            check_header(handle, path, site)
            inputs.append((name, path, handle, index_blocks(handle, path, lengths)))
        target = stack.enter_context(output.open("wb"))
        target.write(("\t".join(["Sample", "Position", "Splicing"] +
                               [f"{site}_{name}" for name, _ in sources]) + "\n").encode())
        for sample, offsets in grid_blocks.items():
            length = lengths[sample]
            reference = rows_for(grid, offsets, grid_path, sample, length, False)
            predictors = [
                rows_for(handle, blocks[sample], path, sample, length, True)
                for _, path, handle, blocks in inputs
            ]
            for pos, (usage,) in reference.items():
                value = float(usage)
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"{grid_path}: invalid Splicing at {sample!r}:{pos}")
                active = value > 0
                active_sites += active
                merged = [sample, str(pos).encode(), usage]
                for (name, path), predictor in zip(sources, predictors):
                    reported, score = predictor[pos]
                    if reported != usage and Decimal(reported.decode()) != Decimal(usage.decode()):
                        raise ValueError(f"{path}: Splicing mismatch at {sample!r}:{pos}: "
                                         f"{reported!r} versus {usage!r}")
                    if score in MISSING:
                        stats[name]["missing"] += 1
                        stats[name]["missing_at_active"] += active
                        score = b"NA"
                    else:
                        number = float(score)
                        if not math.isfinite(number):
                            raise ValueError(f"{path}: invalid score at {sample!r}:{pos}: {score!r}")
                        stats[name]["zeros"] += number == 0
                    merged.append(score)
                target.write(b"\t".join(merged) + b"\n")
                rows_written += 1
    if rows_written != sum(lengths.values()):
        raise ValueError(f"{site}: unexpected row count {rows_written}")
    return {"output": output.name, "grid": str(grid_path), "rows": rows_written,
            "active_sites": active_sites,
            "predictors": {name: {"source": str(path), **stats[name]} for name, path in sources}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", required=True, choices=REFERENCES)
    parser.add_argument("--root", required=True, type=Path, help="REAL_HOMOGENEIZATION directory")
    parser.add_argument("--outdir", type=Path, help="New directory for both merged TSVs")
    parser.add_argument("--inventory", action="store_true", help="Check the expected paths and headers only")
    args = parser.parse_args()
    root = args.root.resolve()
    fasta_name, count, digest = REFERENCES[args.dataset]
    orfeome = args.dataset == "ORFeome"
    reference_dir = root / "SpliceTransformer"
    fasta = (root / "SpliceAI" if orfeome else reference_dir) / fasta_name
    lengths = reference_ids(fasta, count, digest, orfeome)
    plan = {}
    for site, grid_name in SITES.items():
        grid = (root / "PER_POSITION_D_A" / grid_name.replace(".tsv", "_ORF12.tsv")
                if orfeome else reference_dir / grid_name)
        if not grid.is_file():
            raise FileNotFoundError(grid)
        sources = []
        for name, folder, gfp_dir, doe_dir, basename in SOURCES:
            directory = gfp_dir if args.dataset == "GFP6138" else doe_dir
            if orfeome:
                basename = "splicing_MaxEntScan" if name == "MaxEntScan" else basename
                path = root / folder / f"{site}_{basename}_Splicing.tsv"
            else:
                path = root / folder / directory / f"{site}_{basename}_Splicing.tsv"
            sources.append((name, path))
        plan[site] = (grid, sources)
    problems = []
    for site, (_, sources) in plan.items():
        for _, path in sources:
            try:
                with path.open("rb") as handle:
                    check_header(handle, path, site)
            except (OSError, ValueError) as exc:
                problems.append(str(exc))
    if problems:
        raise SystemExit("Input inventory failed:\n" + "\n".join(problems))
    print(f"{args.dataset}: 26 predictor TSVs and both reference grids located; headers passed.", flush=True)
    if args.inventory:
        return
    destination = (args.outdir or root / "MERGED_PREDICTORS").resolve()
    if destination.exists():
        raise FileExistsError(f"Choose a new output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".predictor_merge_", dir=destination.parent) as temporary:
        stage = Path(temporary) / "output"
        stage.mkdir()
        report = {"dataset": args.dataset, "fasta": str(fasta), "fasta_sha256": digest,
                  "constructs": count, "tables": {}}
        if orfeome:
            report["reference_positions"] = sum(lengths.values())
            report["positions_per_construct_range"] = [min(lengths.values()), max(lengths.values())]
        else:
            report["positions_per_construct"] = 1047
        for site, (grid, sources) in plan.items():
            print(f"Merging {site} ...", flush=True)
            report["tables"][site] = merge_site(site, grid, sources, lengths, stage)
        (stage / "merge_summary.json").write_text(json.dumps(report, indent=2) + "\n")
        stage.rename(destination)
    print(f"Complete: {destination}")


if __name__ == "__main__":
    main()
