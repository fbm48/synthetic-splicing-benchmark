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

The 189-construct GAM analysis uses a subset of this reference library.
