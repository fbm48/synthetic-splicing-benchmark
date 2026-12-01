#!/usr/bin/env python3
"""
Combine Pangolin per-base *usage* files into a single summary table.

Each input file has columns:
    pos, heart_usage, liver_usage, brain_usage, testis_usage

Example filename:
    GFP895.pangolin_perbase.csv

Output file:
    Pangolin_USAGE_splicing_score.txt

Output columns:
    Sample   Position   Score
"""

import pandas as pd
import glob
import os

# === INPUT / OUTPUT SETTINGS ===
input_pattern = "*.pangolin_perbase.csv"              # pattern for all input files
output_file = "Pangolin_USAGE_splicing_score.txt"     # name of the combined output file

# === PROCESSING ===
rows = []

# Loop through all matching input files
for path in sorted(glob.glob(input_pattern)):
    sample_name = os.path.basename(path).replace(".pangolin_perbase.csv", "")
    print(f"[INFO] Processing {sample_name} from {path}")

    # Read CSV (comma-separated)
    df = pd.read_csv(path)

    # Compute mean splicing *usage* score across 4 tissues
    df["Score"] = df[["heart_usage", "liver_usage", "brain_usage", "testis_usage"]].mean(axis=1)

    # Keep relevant columns
    tmp = pd.DataFrame({
        "Sample": sample_name,
        "Position": df["pos"],
        "Score": df["Score"]
    })

    rows.append(tmp)

# Combine all samples
combined = pd.concat(rows, ignore_index=True)

# Sort by sample and position for consistency
combined = combined.sort_values(["Sample", "Position"], kind="mergesort")

# Write output as tab-separated
combined.to_csv(output_file, sep="\t", index=False)

print(f"[DONE] Written {output_file}")
print(combined.head(10))
