# ORFeome benchmark inputs

\`ORFeome.fasta\` contains the 689 curated reference sequences used for
score harmonization, including the sequence context for each ORF.

\`Don.combined_output_ORF12.tsv.gz\` and
\`Acc.combined_output_ORF12.tsv.gz\` contain the experimental donor and
acceptor splice-site usage grids. Each grid covers 758,965 reference
positions before coverage and motif filtering.

\`Reads_per_ORF_after_merging_more_20reads.txt\` records read counts for
692 ORFs. Of these, 615 had at least 50 reads. Intersecting those IDs
with the curated reference left 612 ORFs. The three IDs absent from
the reference are \`DQ890748.2\`, \`DQ893527.2\`, and \`EU831754.1\`.

From this directory, verify and decompress the experimental tables:

    sha256sum -c SHA256SUMS.txt
    gzip -dk Don.combined_output_ORF12.tsv.gz Acc.combined_output_ORF12.tsv.gz
