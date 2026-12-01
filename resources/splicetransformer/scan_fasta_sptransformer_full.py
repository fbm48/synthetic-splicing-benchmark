#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Score FASTA records with SpliceTransformer and export per-position scores.
The scanner supports gzip input, optional site calls, and per-channel or
aggregate scores in CSV or NPZ format. Use a SpliceTransformer checkout
with model/weights/SpTransformer_pytorch.ckpt available.
"""

import argparse, os, gzip, re, json
from pathlib import Path
import numpy as np
import torch

# ---------- FASTA ----------
def read_fasta(path):
    op = gzip.open if str(path).endswith((".gz",".gzip")) else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == ">":
                if name:
                    yield (name, "".join(seq).upper())
                name = line[1:].strip().split()[0]
                seq = []
            else:
                seq.append(line.strip())
        if name:
            yield (name, "".join(seq).upper())

# ---------- util ----------
_SAFE = re.compile(r"[^A-Za-z0-9._-]+")
def safename(s):
    s = _SAFE.sub("_", s)
    return s[:120]  # limit output filename length

def local_maxima(arr, w=5):
    assert w % 2 == 1 and w >= 3
    half, n = w//2, len(arr)
    peaks = []
    for i in range(half, n-half):
        win = arr[i-half:i+half+1]
        if arr[i] == win.max() and (win == arr[i]).sum() == 1:
            peaks.append(i)
    return peaks

def call_sites(seq_core, scores, thresh, peak_win=5):
    calls = []
    for pos in local_maxima(scores, w=peak_win):
        lab = None
        if seq_core[pos:pos+2] in ("GT","GC"):
            lab = "donor"
        elif pos-1 >= 0 and seq_core[pos-1:pos+1] == "AG":
            lab = "acceptor"
        if lab and scores[pos] >= thresh:
            calls.append((pos, lab, float(scores[pos])))
    return calls

def main():
    ap = argparse.ArgumentParser(description="SpliceTransformer FASTA scanner (full outputs)")
    ap.add_argument("-i","--fasta", required=True, help="Input FASTA, optionally gzip-compressed")
    ap.add_argument("-o","--out_prefix", required=True, help="Output prefix for site-call BED and CSV files")
    ap.add_argument("--out_dir", default="scores_out", help="Per-sequence score directory (default: scores_out)")
    ap.add_argument("--pad", type=int, default=4000, help="Number of Ns added at each end (default: 4000)")
    ap.add_argument("--thresh", type=float, default=0.0, help="Score threshold for site calls (default: 0.0)")
    ap.add_argument("--aggregate", choices=["max","mean"], default="max", help="Channel aggregation (default: max)")
    ap.add_argument("--peak_win", type=int, default=5, help="Odd window width for local peaks (default: 5)")
    ap.add_argument("--write_sites", action="store_true", help="Write motif-based site calls in BED and CSV format")
    ap.add_argument("--write_pos_agg", action="store_true", help="Write aggregated scores for each position")
    ap.add_argument("--write_pos_tissue", action="store_true", help="Write the full per-channel score matrix")
    ap.add_argument("--scores_format", choices=["csv","npz"], default="npz", help="Per-position score format (default: npz)")
    ap.add_argument("--compress_csv", action="store_true", help="Compress CSV files with gzip")
    ap.add_argument("--log_every", type=int, default=100, help="Report progress every N sequences (default: 100)")
    args = ap.parse_args()

    from sptransformer import Annotator
    annotator = Annotator()
    model = annotator.model
    device = getattr(model, "device", torch.device("cuda:0" if torch.cuda.is_available() else "cpu"))

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Optional site-call outputs
    bed_fh = csv_fh = None
    if args.write_sites:
        bed_fh = open(f"{args.out_prefix}.bed", "w")
        csv_fh = open(f"{args.out_prefix}.csv", "w")
        csv_fh.write("seq_id,pos,label,score\n")

    # Record the run configuration
    with open(out_dir / "run_config.json", "w") as cf:
        json.dump(vars(args), cf, indent=2)

    n_seq = n_calls = 0
    for seq_id, core in read_fasta(args.fasta):
        n_seq += 1
        core = core.upper()
        L = len(core)

        # padding
        seq_pad = ("N"*args.pad) + core + ("N"*args.pad)

        # Encode and score as in custom_usage.py
        oh = model.one_hot_encode(seq_pad)                 # (Lpad, 4)
        X  = torch.tensor(oh, dtype=torch.float32, device=device)
        X  = X.unsqueeze(0).transpose(1, 2)                # (1, 4, Lpad)
        with torch.no_grad():
            Y = model.step(X)                              # (1, T, L_out)
            if Y.ndim == 2:
                Y = Y.unsqueeze(0)
            Y_np = Y.squeeze(0).detach().cpu().numpy()     # (T, L_out)

        # Align the model output to the original sequence
        T, L_out = Y_np.shape
        if L_out != L:
            if L_out > L:
                start = (L_out - L) // 2
                Y_np = Y_np[:, start:start+L]
            else:
                raise RuntimeError(f"L_out={L_out} < L={L}; cannot align the model output")
        T, L_out = Y_np.shape  # output now covers the original sequence

        # Aggregate channels at each position
        pos_agg = Y_np.max(axis=0) if args.aggregate == "max" else Y_np.mean(axis=0)  # (L,)

        # 1) Write site calls if requested
        if args.write_sites:
            calls = call_sites(core, pos_agg, args.thresh, peak_win=args.peak_win)
            n_calls += len(calls)
            for pos, lab, s in calls:
                name = f"{lab};score={s:.4f}"
                bed_fh.write(f"{seq_id}\t{pos}\t{pos+1}\t{name}\t{int(round(s*1000))}\t+\n")
                csv_fh.write(f"{seq_id},{pos},{lab},{s:.6f}\n")

        # 2) Write per-position aggregate scores
        base = safename(seq_id)
        if args.write_pos_agg:
            if args.scores_format == "npz":
                np.savez_compressed(out_dir / f"{base}.agg.npz",
                                    seq_id=seq_id, agg=args.aggregate, scores=pos_agg.astype(np.float32))
            else:
                path = out_dir / f"{base}.agg.csv"
                if args.compress_csv:
                    with gzip.open(str(path)+".gz", "wt") as fh:
                        fh.write("pos,score\n")
                        for i, s in enumerate(pos_agg):
                            fh.write(f"{i},{s:.6f}\n")
                else:
                    with open(path, "w") as fh:
                        fh.write("pos,score\n")
                        for i, s in enumerate(pos_agg):
                            fh.write(f"{i},{s:.6f}\n")

        # 3) Write the full per-channel matrix if requested
        if args.write_pos_tissue:
            if args.scores_format == "npz":
                np.savez_compressed(out_dir / f"{base}.tissue.npz",
                                    seq_id=seq_id, scores=Y_np.astype(np.float32))  # shape (T, L)
            else:
                path = out_dir / f"{base}.tissue.csv"
                header = "pos," + ",".join([f"t{i}" for i in range(T)]) + "\n"
                if args.compress_csv:
                    with gzip.open(str(path)+".gz", "wt") as fh:
                        fh.write(header)
                        for i in range(L):
                            fh.write(str(i) + "," + ",".join(f"{Y_np[t,i]:.6f}" for t in range(T)) + "\n")
                else:
                    with open(path, "w") as fh:
                        fh.write(header)
                        for i in range(L):
                            fh.write(str(i) + "," + ",".join(f"{Y_np[t,i]:.6f}" for t in range(T)) + "\n")

        if args.log_every and n_seq % args.log_every == 0:
            print(f"[progress] sequences processed={n_seq}, calls={n_calls}", flush=True)

    if bed_fh: bed_fh.close()
    if csv_fh: csv_fh.close()
    print(f"Done: sequences={n_seq}, calls={n_calls}. "
          f"Per-position scores in: {args.out_dir}")
if __name__ == "__main__":
    main()
