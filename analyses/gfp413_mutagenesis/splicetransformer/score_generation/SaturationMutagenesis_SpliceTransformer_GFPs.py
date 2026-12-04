#!/usr/bin/env python3

import sys
import os
import pandas as pd

###############################################################################
# ARGUMENTS
###############################################################################
if len(sys.argv) != 3:
    print("Usage: SaturationMutagenesis_SpliceTransformer_GFPs.py <wt_file> <mut_file>")
    sys.exit(1)

wt_file = sys.argv[1]
mut_file = sys.argv[2]

###############################################################################
# LOAD DATA
###############################################################################
wt  = pd.read_csv(wt_file, sep="\t")
mut = pd.read_csv(mut_file, sep="\t")

###############################################################################
# GET GFP NAME (robust)
###############################################################################
if "BC" in wt.columns:
    GFP_name = wt["BC"].iloc[0]
else:
    # fallback from filename
    GFP_name = os.path.basename(wt_file).split("_")[0]

###############################################################################
# WT REFERENCE VALUES
###############################################################################
wt_Max_Donor = wt["score_Donor"].max()
wt_Max_Acceptor = wt["score_Acceptor"].max()

def safe_get(df, pos, col):
    vals = df.loc[df["Position"] == pos, col].values
    return vals[0] if len(vals) > 0 else float("nan")

wt_Donor_236 = safe_get(wt, 236, "score_Donor")
wt_Acceptor_455 = safe_get(wt, 455, "score_Acceptor")

###############################################################################
# GROUP + COMPUTE
###############################################################################
grouped = mut.groupby(["BC", "Mutated_Pos", "Mutated_base"])

rows = []

for (bc, pos, base), df in grouped:

    Max_Donor = df["score_Donor"].max()
    Max_Acceptor = df["score_Acceptor"].max()

    Donor_236 = safe_get(df, 236, "score_Donor")
    Acceptor_455 = safe_get(df, 455, "score_Acceptor")

    rows.append({
        "BC": bc,
        "Mutated_Pos": pos,
        "Mutated_base": base,
        "Max_Donor": Max_Donor,
        "Max_Acceptor": Max_Acceptor,
        "Donor_Position_236": Donor_236,
        "Acceptor_Position_455": Acceptor_455,
        "diff_wt_Max_Donor": Max_Donor - wt_Max_Donor,
        "diff_wt_Max_Acceptor": Max_Acceptor - wt_Max_Acceptor,
        "diff_wt_Donor_Position_236": Donor_236 - wt_Donor_236,
        "diff_wt_Acceptor_Position_455": Acceptor_455 - wt_Acceptor_455
    })

result = pd.DataFrame(rows)

###############################################################################
# OUTPUT
###############################################################################
out_file = f"{GFP_name}_splicingScores_change.txt"
result.to_csv(out_file, sep="\t", index=False)

print(f"[INFO] Output written to: {out_file}")
print(f"[INFO] Total mutations processed: {len(result)}")
