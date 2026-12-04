# Figure 1B — GFP023 donor and acceptor predictor tracks

This README documents the GFP023 run in `FIG1B_SCORE_PER_GTAG` on Eddie. It generates separate donor and acceptor position-level plots, including Pangolin RAW and USAGE, and exports the per-predictor Pearson ranking. Both plots use the same panel order. These exports are the donor and acceptor components of Figure 1B. The region shading was added manually during final figure assembly.

## Inputs

The original Eddie run used the files below in `FIG1B_SCORE_PER_GTAG`.

| Role | File | Input selection |
| --- | --- | --- |
| Script | `GFP023_Pearson_WideRange_Pangolin.R` | Version that groups RAW and USAGE tracks by predictor family |
| Donor | `Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv` | GT sites, positions 21–977, ≥50 reads |
| Acceptor | `Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.tsv` | AG sites, positions 71–1027, ≥50 reads |

Both TSVs require `Sample`, `Position`, `Splicing`, and the 13 predictor columns with the appropriate `Donor_` or `Acceptor_` prefix. The Pangolin columns end in `Pangolin-RAW` and `Pangolin-USAGE`. The input TSVs already contain the filtered sites and shifted coordinates. The script uses their `Position` values directly.

## Reproduce and verify the tracks

Use Bash and R with tidyverse and readr. From the benchmark repository root,
pass the two original library-wide input tables and a new output directory:

```bash
run_dir=$(mktemp -d)
bash analyses/gfp023_score_tracks/reproduce_figure1b_tracks.sh \
  /path/to/Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv \
  /path/to/Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.tsv \
  "$run_dir/figure1b"
```

The launcher compares method identifiers, individual ranks and correlation
availability exactly to the archived ranking. It checks all Pearson
coefficients with an absolute tolerance of 1e-12. The library-wide tables
are used to set the GeneSplicer and MaxEntScan score ranges.

The script matches `Sample` exactly against `sample_id <- "GFP023"`. If it reports that the sample was not found, check the identifier in both TSVs. It warns if the selected sample has duplicated positions and retains those rows.

## Scores and correlations

- The x-axis covers positions 1–1047 in both figures. Each figure contains one observed splicing panel in red and 13 predictor panels in grey. Tracks use the finite values supplied for the sample in the corresponding TSV. The baseline y-range is 0–1 for observed splicing and most predictors. GeneSplicer and MaxEntScan use ranges based on finite scores from the corresponding input TSV.
- For each input TSV, if the minimum MaxEntScan score is negative, the script subtracts that minimum from all available MaxEntScan scores before selecting GFP023. The shifted values are used in the plot and in the correlation calculation.
- For Pearson correlation, the script completes the position vectors over 1–1047 and fills missing splicing and predictor values with zero. It correlates each predictor with observed splicing separately for donor and acceptor. The result is `NA` if fewer than three finite pairs are available or either vector is constant.
- `MeanPearson` is the arithmetic mean of donor and acceptor Pearson r when both are available. If only one is available, it supplies `MeanPearson`. The TSV ranks individual predictors by descending `MeanPearson`, then by descending donor and acceptor Pearson r to break ties.

These coefficients describe agreement across positions for GFP023 under the zero-filling convention. A shared dominant peak can produce a correlation close to one. The ranking describes this variant, and it can differ from a ranking across the full library.

## Shared panel order

Observed splicing is always first. Each predictor family takes the rank of its best individual member. Within a family, tracks follow their individual rank. Pangolin RAW and USAGE therefore appear together, as do AlphaGenome RAW and USAGE. The TSV retains the individual predictor ranking.

For the reported GFP023 ranking, the two figures use this order from top to bottom:

1. Observed splicing
2. Pangolin USAGE
3. Pangolin RAW
4. SpliceTransformer
5. OpenSpliceAI
6. AlphaGenome USAGE
7. AlphaGenome RAW
8. SpliceAI
9. GeneSplicer
10. NNSplice
11. SpliceFinder
12. Spliceator
13. MaxEntScan
14. PSSM

## Outputs

The launcher writes the generated files to the new output directory.

| Output | Filename |
| --- | --- |
| Donor figure | `GFP023_donor_tracks_sorted_by_mean_DA_Pearson_with_Pangolin.png` and `GFP023_donor_tracks_sorted_by_mean_DA_Pearson_with_Pangolin.tiff` |
| Acceptor figure | `GFP023_acceptor_tracks_sorted_by_mean_DA_Pearson_with_Pangolin.png` and `GFP023_acceptor_tracks_sorted_by_mean_DA_Pearson_with_Pangolin.tiff` |
| Individual predictor ranking | `GFP023_Donor_Acceptor_mean_Pearson_ranking_with_Pangolin.tsv` |

Figures are 14 × 7 inches. PNGs are exported at 300 dpi and TIFFs at 600 dpi with LZW compression. The ranking has 13 rows and the columns `RankNumber`, `Method`, `DonorPearson`, `AcceptorPearson`, `MeanPearson`, and `CorrelationsAvailable`.

GFP023 is from the GFP DoE library (MOH194 on Eddie). This panel uses the original 190-construct position tables at the 50-read cutoff.

## Reproduce from the archived inputs

From the repository root, extract the two original DoE position tables
and regenerate the tracks and ranking:

    run_dir=$(mktemp -d)
    mkdir "$run_dir/inputs"
    tar -xzf data/GFP_DOE/figure1b/gfp023_figure1b_inputs.tar.gz -C "$run_dir/inputs"
    bash analyses/gfp023_score_tracks/reproduce_figure1b_tracks.sh \
      "$run_dir/inputs/DONOR/Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv" \
      "$run_dir/inputs/ACCEPTOR/Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.tsv" \
      "$run_dir/figure1b"

On Eddie, the regenerated ranking matched all 13 predictors and all
39 Pearson coefficients exactly.
