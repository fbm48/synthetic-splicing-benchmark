#!/usr/bin/env python3

import numpy as np
import gzip
import glob
import os

def main():

    # Recursively find all *.tissue.npz files
    files = sorted(glob.glob("**/*.tissue.npz", recursive=True))
    print(f"[INFO] Found {len(files)} *.tissue.npz files (recursive)")

    processed = 0
    uniq_bc = set()
    skipped_no_scores, skipped_bad_T, skipped_load_error = [], [], []

    out_name = "donor_acceptor_all.tsv.gz"

    with gzip.open(out_name, "wt") as out:
        out.write("BC\tPosition\tscore_Donor\tscore_Acceptor\n")

        for i, f in enumerate(files, 1):
            try:
                z = np.load(f, allow_pickle=True)
            except Exception as e:
                print(f"[ERROR] Could not load {f}: {e}")
                skipped_load_error.append(f)
                continue

            if "scores" not in z.files:
                print(f"[WARN] {f}: missing 'scores' key. Skipped.")
                skipped_no_scores.append(f)
                continue

            M = z["scores"]  # (T, L)
            T, L = M.shape

            # Handle transposed layout
            if T not in (15, 18) and L in (15, 18):
                M = M.T
                T, L = M.shape
                print(f"[INFO] {f}: transposed -> (T={T}, L={L})")

            if T not in (15, 18):
                print(f"[WARN] {f}: unexpected channel count T={T}. Skipped.")
                skipped_bad_T.append(f)
                continue

            # ⚠️ FIXED CHANNEL ASSIGNMENT
            # Original assumption: M[1]=donor, M[2]=acceptor
            # Reality: inverted → M[1]=acceptor, M[2]=donor

            acceptor = M[1]
            donor    = M[2]

            bc = os.path.basename(f).replace(".tissue.npz", "")
            uniq_bc.add(bc)

            # Optional sanity check
            s = M[0] + acceptor + donor
            if float(np.max(np.abs(s - 1.0))) > 1e-3:
                print(f"[WARN] {f}: softmax sum deviates from 1.")

            for pos in range(L):
                out.write(f"{bc}\t{pos}\t{donor[pos]:.6f}\t{acceptor[pos]:.6f}\n")

            processed += 1

            if i % 500 == 0 or i == len(files):
                print(f"[{i}/{len(files)}] {f}")

    print(f"[DONE] Wrote {out_name}")
    print(f"[SUMMARY] found={len(files)}, processed={processed}, unique_BC={len(uniq_bc)}, "
          f"no_scores={len(skipped_no_scores)}, bad_T={len(skipped_bad_T)}, load_error={len(skipped_load_error)}")

    if skipped_no_scores:
        print("  - missing 'scores' (first 5):")
        print("\n    ".join(skipped_no_scores[:5]))

    if skipped_bad_T:
        print("  - bad T (first 5):")
        print("\n    ".join(skipped_bad_T[:5]))

    if skipped_load_error:
        print("  - load errors (first 5):")
        print("\n    ".join(skipped_load_error[:5]))


if __name__ == "__main__":
    main()
