#!/usr/bin/env python3

import pandas as pd

###############################################################################
# INPUT FILES
###############################################################################
mut_file = "mutGFP413_scores.tsv"
wt_file  = "wtGFP413_scores.tsv"

###############################################################################
# LOAD
###############################################################################
mut = pd.read_csv(mut_file, sep="\t")
wt  = pd.read_csv(wt_file, sep="\t")

###############################################################################
# DEFINE BASES
###############################################################################
bases = ["A", "C", "G", "T"]

###############################################################################
# GENERIC FUNCTION
###############################################################################
def build_score_matrix(mut_df, wt_df, target_position, score_column, output_file):
    """
    Build a table:
        Mutated_Pos   A   C   G   T

    where for each Mutated_Pos:
    - 3 mutant bases come from mut_df
    - 1 WT base is inferred as the missing base
    - WT base score comes from wt_df at target_position
    """

    # Filter target position from mutant table
    sub_mut = mut_df.loc[mut_df["Position"] == target_position,
                         ["Mutated_Pos", "Mutated_base", score_column]].copy()

    if sub_mut.empty:
        raise ValueError(f"No rows found in mutant file for Position == {target_position}")

    # Extract WT score at target position
    wt_scores = wt_df.loc[wt_df["Position"] == target_position, score_column].values
    if len(wt_scores) == 0:
        raise ValueError(f"No WT row found for Position == {target_position} in column {score_column}")

    wt_score = wt_scores[0]

    # Get all positions present
    positions = sorted(sub_mut["Mutated_Pos"].unique())

    # Build rows
    rows = []

    for pos in positions:
        pos_sub = sub_mut[sub_mut["Mutated_Pos"] == pos]

        present_bases = set(pos_sub["Mutated_base"])
        missing_bases = list(set(bases) - present_bases)

        if len(missing_bases) != 1:
            raise ValueError(
                f"Position {pos}: expected exactly 3 mutant bases and 1 missing WT base, "
                f"but found mutant bases = {sorted(present_bases)}"
            )

        wt_base = missing_bases[0]

        row = {"Mutated_Pos": pos}

        # Fill mutant bases
        for _, r in pos_sub.iterrows():
            row[r["Mutated_base"]] = r[score_column]

        # Fill WT base
        row[wt_base] = wt_score

        # Ensure all bases exist
        for b in bases:
            if b not in row:
                row[b] = 0.0

        rows.append(row)

    # Final dataframe
    df = pd.DataFrame(rows)

    # Force column order
    df = df[["Mutated_Pos", "A", "C", "G", "T"]]

    # Sort positions
    df = df.sort_values("Mutated_Pos")

    # Save
    df.to_csv(output_file, sep="\t", index=False)

    print(f"Done! File saved as {output_file}")

    return df

###############################################################################
# BUILD DONOR 236
###############################################################################
build_score_matrix(
    mut_df=mut,
    wt_df=wt,
    target_position=236,
    score_column="score_Donor",
    output_file="summed_up_Donor_236_scores.tsv"
)

###############################################################################
# BUILD ACCEPTOR 455
###############################################################################
build_score_matrix(
    mut_df=mut,
    wt_df=wt,
    target_position=455,
    score_column="score_Acceptor",
    output_file="summed_up_Acceptor_455.tsv"
)
