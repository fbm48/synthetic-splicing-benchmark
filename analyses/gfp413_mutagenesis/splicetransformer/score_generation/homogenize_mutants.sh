#!/bin/bash

INPUT="donor_acceptor_all.tsv.gz"

# 1. Unzip (removes .gz)
gunzip "$INPUT"

TSV="${INPUT%.gz}"

# 2. Extract BC from first data row
BC=$(awk 'NR==2{split($1,a,"_"); print a[1]; exit}' "$TSV")

# 3. Process file
awk 'BEGIN{FS=OFS="\t"}
NR==1{
    print "BC","Mutated_Pos","Mutated_base","Position","score_Donor","score_Acceptor";
    next
}
{
    split($1,a,"_")

    BC = a[1]

    mut = a[2]
    Mutated_base = substr(mut, length(mut), 1)
    Mutated_Pos  = substr(mut, 1, length(mut)-1)

    Position = $2 + 1

    print BC, Mutated_Pos, Mutated_base, Position, $3, $4
}' "$TSV" > "mut${BC}_scores.tsv"

echo "✅ Output written to: mut${BC}_scores.tsv"
