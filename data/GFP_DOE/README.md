# GFP_DOE benchmark inputs

`GFP_DOE.fasta` contains the 195 reference records used in score
harmonization. The FASTA identifiers and sequence bytes are preserved.

`Don.combined_output.tsv.gz` and `Acc.combined_output.tsv.gz` contain the
experimental donor and acceptor splice-site usage grids. Each table
contains three columns without a header: sequence ID, 1-based position,
and measured splice-site usage.

From this directory, verify the files and decompress the experimental
tables while keeping the compressed copies:

    sha256sum -c SHA256SUMS.txt
    gzip -dk Don.combined_output.tsv.gz Acc.combined_output.tsv.gz

## Construct selection for GAM calibration

`BC_reads.tsv` records the read count for each construct. Of the 195
reference constructs, 190 had at least 50 reads. The five below this
threshold were `GFP02.01` (22), `GFP02.06` (47), `GFP825` (37),
`GFP845` (49), and `GFP861` (49). `GFP02.47` had 281 reads and was
excluded from the final GAM analysis, leaving 189 constructs.

The `gam_inputs/` directory contains the exact donor and acceptor
tables used by the final GAM, with 8,413 and 12,671 rows, respectively.
