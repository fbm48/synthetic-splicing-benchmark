#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pangolin per-base scoring for custom FASTA (no thresholds).

For each sequence in the input FASTA:
- Pad with 5,000 Ns on both sides (so model returns exactly L outputs)
- Run selected Pangolin heads (ensemble of 5 per head)
- Write a gzipped CSV with one row per base (0..L-1) and one column per head

Heads (model_nums):
  0 = Heart, P(splice)
  1 = Heart, usage
  2 = Liver, P(splice)
  3 = Liver, usage
  4 = Brain, P(splice)
  5 = Brain, usage
  6 = Testis, P(splice)
  7 = Testis, usage
"""

import argparse, gzip, os, re
import numpy as np
import torch
from pkg_resources import resource_filename
# imports Pangolin(), and constants L, W, AR used by the reference script
from pangolin.model import *  # noqa: F401,F403

IN_MAP = np.asarray([[0, 0, 0, 0],
                     [1, 0, 0, 0],
                     [0, 1, 0, 0],
                     [0, 0, 1, 0],
                     [0, 0, 0, 1]], dtype=np.float32)

# Maps "head id" -> channel index in model(seq) output (as used in scripts/custom_usage.py)
INDEX_MAP = {0:1, 1:2, 2:4, 3:5, 4:7, 5:8, 6:10, 7:11}

HEAD_LABEL = {
    0: "heart_psplice",
    1: "heart_usage",
    2: "liver_psplice",
    3: "liver_usage",
    4: "brain_psplice",
    5: "brain_usage",
    6: "testis_psplice",
    7: "testis_usage",
}

def parse_fasta(path):
    """Minimal FASTA reader (supports .gz)."""
    op = gzip.open if path.endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                if name:
                    yield name, "".join(seq).upper()
                name = line[1:].strip().split()[0]
                seq = []
            else:
                seq.append(line.strip())
        if name:
            yield name, "".join(seq).upper()

def safename(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s)[:120]

def one_hot_encode(seq, strand="+"):
    """Same logic as scripts/custom_usage.py (including reverse-complement)."""
    seq = seq.upper().replace("A","1").replace("C","2").replace("G","3").replace("T","4").replace("N","0")
    if strand == "+":
        seq = np.asarray(list(map(int, seq)), dtype=np.int8)
    elif strand == "-":
        seq = np.asarray(list(map(int, seq[::-1])), dtype=np.int8)
        seq = (5 - seq) % 5  # reverse complement
    else:
        raise ValueError("strand must be '+' or '-'")
    return IN_MAP[seq]  # shape (L, 4) one-hot rows

def load_ensembles(model_nums):
    """Load 5-model ensemble for each requested head."""
    ensembles = {}
    use_cuda = torch.cuda.is_available()
    device = torch.device("cuda") if use_cuda else torch.device("cpu")
    for head in model_nums:
        models = []
        for j in range(1, 6):
            net = Pangolin(L, W, AR)
            if use_cuda:
                net = net.to(device)
                weights = torch.load(resource_filename("pangolin", f"models/final.{j}.{head}.3"))
            else:
                weights = torch.load(resource_filename("pangolin", f"models/final.{j}.{head}.3"),
                                     map_location=device)
            net.load_state_dict(weights)
            net.eval()
            models.append(net)
        ensembles[head] = models
    return ensembles, device

def score_sequence(core_seq, strand, ensembles, device, pad=5000):
    """
    Returns dict: head_id -> np.array length=len(core_seq) with mean ensemble score.
    Pangolin returns the middle N-10000 positions. With pad=5000 on both sides,
    output length == len(core_seq).
    """
    seq_pad = ("N"*pad) + core_seq + ("N"*pad)
    X = one_hot_encode(seq_pad, strand=strand).T  # (4, L_total)
    X = torch.from_numpy(np.expand_dims(X, axis=0)).float().to(device)  # (1, 4, L_total)

    out = {}
    with torch.no_grad():
        for head, nets in ensembles.items():
            chan = INDEX_MAP[head]
            scores = []
            for net in nets:
                y = net(X)[0][chan, :].detach().cpu().numpy()  # length L_total-10000
                scores.append(y)
            mean_track = np.mean(scores, axis=0)
            # With pad=5000, Pangolin already trimmed to middle -> length == len(core_seq)
            out[head] = mean_track.astype(np.float32)
    return out

def main():
    ap = argparse.ArgumentParser(description="Per-base Pangolin scores from FASTA (no thresholds).")
    ap.add_argument("-i","--fasta", required=True, help="Input FASTA (can be .gz)")
    ap.add_argument("-o","--out_dir", default="pangolin_perbase", help="Output directory (default: pangolin_perbase)")
    ap.add_argument("--models", default="0,2,4,6",
                    help="Comma-separated head IDs to score (default: 0,2,4,6 = P(splice) for Heart/Liver/Brain/Testis). "
                         "Use 1,3,5,7 for usage.")
    ap.add_argument("--strand", choices=["+","-"], default="+", help="Strand to score (default: +)")
    ap.add_argument("--pad", type=int, default=5000, help="N padding on both sides (default: 5000)")
    args = ap.parse_args()

    heads = [int(x) for x in args.models.split(",") if x.strip()!=""]
    os.makedirs(args.out_dir, exist_ok=True)
    ensembles, device = load_ensembles(heads)

    # Write a small manifest (useful for later provenance)
    with open(os.path.join(args.out_dir, "run_manifest.txt"), "w") as mf:
        mf.write(f"fasta={args.fasta}\nmodels={heads}\nstrand={args.strand}\npad={args.pad}\n")

    n = 0
    for seq_id, seq in parse_fasta(args.fasta):
        n += 1
        tracks = score_sequence(seq, args.strand, ensembles, device, pad=args.pad)

        # Build header dynamically in the provided order
        cols = ["pos"] + [HEAD_LABEL[h] for h in heads]
        out_path = os.path.join(args.out_dir, f"{safename(seq_id)}.pangolin_perbase.csv.gz")
        with gzip.open(out_path, "wt") as out:
            out.write(",".join(cols) + "\n")
            L = len(seq)
            for pos in range(L):
                row = [str(pos)] + [f"{float(tracks[h][pos]):.6f}" for h in heads]
                out.write(",".join(row) + "\n")

        if n % 50 == 0:
            print(f"[progress] {n} sequences written to {args.out_dir}", flush=True)
    print(f"[done] sequences processed: {n}, outputs in: {args.out_dir}")

if __name__ == "__main__":
    main()
