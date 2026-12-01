#!/usr/bin/env python3
"""Extract GFP6138 SpliceTransformer donor/acceptor scores from tissue NPZs.

Uses channel 1 for acceptor and channel 2 for donor. For GFP6138, zero-based
NPZ index q maps to experimental Position q+1 for both roles. No model is run,
no .agg.npz file is read, and score tokens are exported without rounding.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile

import numpy as np


def fasta_records(path):
    records = {}
    name = None
    parts = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError("Duplicate FASTA ID: " + name)
                parts = []
            else:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                parts.append("".join(line.split()))
        if name is not None:
            records[name] = "".join(parts).upper()
    if not records or any(not sequence for sequence in records.values()):
        raise ValueError("Empty FASTA or sequence")
    return records


def write_table(site, channel_index, grid_path, output_path, sequences, tracks, seq_index):
    seen = np.zeros((len(seq_index), max(map(len, sequences.values()))), dtype=np.bool_)
    rows = active = positive = zero = 0
    score_min = math.inf
    score_max = -math.inf
    with grid_path.open() as source, output_path.open("w", newline="") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow(["Sequence_ID", "Position", "Splicing", site + "_score"])
        for line_no, line in enumerate(source, 1):
            fields = line.split()
            if len(fields) != 3:
                raise ValueError(f"{grid_path}:{line_no}: expected 3 columns")
            gene, position_text, usage = fields
            if gene not in seq_index:
                raise ValueError(f"{grid_path}:{line_no}: unknown FASTA ID {gene}")
            position = int(position_text)
            length = len(sequences[gene])
            if not 1 <= position <= length:
                raise ValueError(f"{grid_path}:{line_no}: invalid position {position}")
            activity = float(usage)
            if not math.isfinite(activity) or not 0 <= activity <= 1:
                raise ValueError(f"{grid_path}:{line_no}: invalid activity {usage}")
            gi = seq_index[gene]
            if seen[gi, position - 1]:
                raise ValueError(f"{grid_path}:{line_no}: duplicate {gene}:{position}")
            seen[gi, position - 1] = True

            # NPZ index q is zero-based and maps to experimental Position q+1.
            score = float(tracks[gene][channel_index, position - 1])
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError(f"Invalid {site} score at {gene}:{position}")
            score_min = min(score_min, score)
            score_max = max(score_max, score)
            rows += 1
            active += activity > 0
            positive += (activity > 0 and score > 0)
            zero += score == 0
            writer.writerow([gene, position_text, usage, repr(score)])

    expected_rows = sum(map(len, sequences.values()))
    if rows != expected_rows:
        raise ValueError(f"{grid_path}: expected {expected_rows} rows, found {rows}")
    for gene, gi in seq_index.items():
        length = len(sequences[gene])
        if not seen[gi, :length].all():
            raise ValueError(f"{grid_path}: incomplete positions for {gene}")
    return {
        "Site": site,
        "Experimental_input": grid_path.name,
        "Rows": rows,
        "Active_sites": int(active),
        "Scores_positive": int(positive),
        "Scores_equal_zero": int(zero),
        "Score_minimum": score_min,
        "Score_maximum": score_max,
        "Output": output_path.name,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--npz-dir", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, default=Path("BC_GFP.fasta"))
    parser.add_argument("--donor-grid", type=Path, default=Path("Don.combined_output.tsv"))
    parser.add_argument("--acceptor-grid", type=Path, default=Path("Acc.combined_output.tsv"))
    parser.add_argument("--outdir", type=Path, default=Path("SpliceTransformer_GFP6138_harmonized"))
    parser.add_argument("--force", action="store_true", help="replace existing outputs in outdir")
    args = parser.parse_args()

    sequences = fasta_records(args.fasta)
    seq_index = {gene: i for i, gene in enumerate(sequences)}
    total_bases = sum(map(len, sequences.values()))
    expected_hash = "a715d5059e8f0bf3fe5e70ce6532381e01a075a2071e286470a5df0336b22bf4"
    fasta_hash = hashlib.sha256(args.fasta.read_bytes()).hexdigest()
    if len(sequences) != 6138 or total_bases != 6426486 or fasta_hash != expected_hash:
        raise ValueError("FASTA does not match the validated GFP6138 reference")

    files = sorted(args.npz_dir.glob("*.tissue.npz"))
    if len(files) != len(sequences):
        raise ValueError(f"Expected {len(sequences)} tissue NPZs; found {len(files)}")

    tracks = {}
    maximum_softmax_error = 0.0
    channel_min = math.inf
    channel_max = -math.inf
    for path in files:
        with np.load(str(path), allow_pickle=False) as archive:
            gene = str(archive["seq_id"].item())
            scores = archive["scores"]
            if gene not in sequences or gene in tracks or path.name != gene + ".tissue.npz":
                raise ValueError("Unknown/duplicate ID or filename mismatch: " + str(path))
            if scores.shape != (18, len(sequences[gene])) or scores.dtype != np.float32:
                raise ValueError(f"Expected float32 (18,L) scores for {gene}")
            if not np.isfinite(scores).all() or (scores < 0).any() or (scores > 1).any():
                raise ValueError(f"Invalid probability in {path}")
            softmax_error = float(np.max(np.abs(scores[:3].sum(axis=0) - 1.0)))
            maximum_softmax_error = max(maximum_softmax_error, softmax_error)
            if softmax_error > 1e-3:
                raise ValueError(f"First three channels do not sum to one for {gene}")
            selected = scores[1:3].copy()  # [acceptor channel 1, donor channel 2]
            channel_min = min(channel_min, float(selected.min()))
            channel_max = max(channel_max, float(selected.max()))
            tracks[gene] = selected

    if set(tracks) != set(sequences):
        raise ValueError("NPZ IDs do not cover exactly the FASTA IDs")

    args.outdir.mkdir(parents=True, exist_ok=True)
    names = ["Donor_Splicetransformer_Splicing.tsv",
             "Acceptor_Splicetransformer_Splicing.tsv",
             "SpliceTransformer_GFP6138_merge_summary.json"]
    existing = [args.outdir / name for name in names if (args.outdir / name).exists()]
    if existing and not args.force:
        raise FileExistsError("Output(s) already exist; choose a new --outdir or use --force: "
                              + ", ".join(str(p) for p in existing))

    with tempfile.TemporaryDirectory(prefix=".splicetransformer_merge_", dir=str(args.outdir)) as temp:
        temp = Path(temp)
        tables = []
        for site, channel_index, grid in (
            ("Donor", 1, args.donor_grid),       # original channel 2
            ("Acceptor", 0, args.acceptor_grid), # original channel 1
        ):
            output = site + "_Splicetransformer_Splicing.tsv"
            tables.append(write_table(site, channel_index, grid, temp / output,
                                      sequences, tracks, seq_index))
        report = {
            "Dataset": "GFP6138",
            "FASTA": str(args.fasta),
            "FASTA_sha256": fasta_hash,
            "Sequences": len(sequences),
            "Reference_bases": total_bases,
            "NPZ_directory": str(args.npz_dir.resolve()),
            "NPZ_files_validated": len(files),
            "NPZ_shape_dtype": "(18,L), float32",
            "Maximum_softmax_sum_error_channels_0_to_2": maximum_softmax_error,
            "Extraction": "channel 1 acceptor; channel 2 donor; *.tissue.npz only; no model inference or aggregation",
            "Coordinate_mapping": {
                "Donor": "Experimental Position = zero-based NPZ index q + 1",
                "Acceptor": "Experimental Position = zero-based NPZ index q + 1",
                "Basis": "Top-1000 canonical motif audit: donor 94.3%; acceptor 100%; independent GFP active-site motif audit supports GT at Position+1 and AG ending at Position-1",
            },
            "Score_precision": "Original float32 probabilities exported as Python float repr; no rounding",
            "Selected_channel_score_range": {"minimum": channel_min, "maximum": channel_max},
            "Experimental_usage": "Original Splicing tokens, positions, and each grid's row order retained",
            "Filtering": "None",
            "Tables": tables,
        }
        (temp / names[2]).write_text(json.dumps(report, indent=2) + "\n")
        for name in names:
            (temp / name).replace(args.outdir / name)

    print(json.dumps(report, indent=2))
    print("COMPLETE: two full-precision GFP6138 SpliceTransformer tables written to " + str(args.outdir))


if __name__ == "__main__":
    main()
