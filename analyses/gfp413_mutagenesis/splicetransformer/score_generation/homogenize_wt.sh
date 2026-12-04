#!/bin/bash

# Input file
INPUT="donor_acceptor_all.tsv.gz"

# 1. Unzip (keep original)
gzip -dk "$INPUT"

# Remove .gz extension
TSV="${INPUT%.gz}"

# Extract BC name (from first data line)
BC=$(awk 'NR==2 {print $1}' "$TSV")

# Output name
OUT="wt${BC}_scores.tsv"

# 2. Process file (add +1 to Position)
awk 'BEGIN{FS=OFS="\t"}
NR==1{
    print $0
    next
}
{
    $2 = $2 + 1
    print
}' "$TSV" > "$OUT"

echo "✅ Output written to: $OUT"
