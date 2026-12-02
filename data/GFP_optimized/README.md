# GFP_optimized benchmark inputs

`BC_GFP.fasta` contains 6,138 barcode-labelled reference sequences of
1,047 nucleotides each. The donor and acceptor experimental usage tables
are gzip-compressed TSV files. Each table has three columns without a
header: sequence ID, 1-based position, and measured splice-site usage.

`Best_BC_per_GFP_nodups_BC.txt.txt` lists the representative barcode
selected for each distinct GFP variant. Applying the minimum read-count
threshold of 50 using `BC_reads.tsv` to those representatives yields the
3,125 constructs used in the filtered benchmark.

From this directory, verify the files and decompress the experimental
tables while keeping the compressed copies:

    sha256sum -c SHA256SUMS.txt
    gzip -dk Don.combined_output.tsv.gz Acc.combined_output.tsv.gz
    sha256sum -c SHA256SUMS_uncompressed.txt
