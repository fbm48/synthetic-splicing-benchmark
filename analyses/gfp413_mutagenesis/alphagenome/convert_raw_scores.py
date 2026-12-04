import argparse
import csv
import gzip
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

###############################################################################
# SETTINGS
###############################################################################

parser = argparse.ArgumentParser(
    description="Convert archived GFP413 AlphaGenome Raw scores into all-position figure tables."
)
parser.add_argument("input_csv_gz", type=Path)
parser.add_argument("new_output_dir", type=Path)
args = parser.parse_args()
input_file = args.input_csv_gz
output_dir = args.new_output_dir
if not input_file.is_file():
    parser.error(f"Input file not found: {input_file}")

wt_gene = "GFP413"
donor_reference_position = 236
acceptor_reference_position = 455

expected_sequence_length = 1047
expected_mutants = 3141
expected_mutant_rows = expected_mutants * expected_sequence_length

mutation_pattern = re.compile(r"^GFP413_(\d+)([ACGT])$")
base_order = {"A": 0, "C": 1, "G": 2, "T": 3}
all_bases = {"A", "C", "G", "T"}

output_dir.mkdir(parents=True, exist_ok=False)

wt_output = output_dir / "wtGFP413_scores.tsv"
mut_output = output_dir / "mutGFP413_scores.tsv"
summary_output = output_dir / "GFP413_splicingScores_change.txt"

donor_matrix_output = output_dir / "summed_up_Donor_236_scores.tsv"
acceptor_matrix_output = output_dir / "summed_up_Acceptor_455.tsv"

# Historical duplicate name used by part of the old workflow.
legacy_donor_matrix_output = output_dir / "summed_up_scores.tsv"

###############################################################################
# HELPERS
###############################################################################

def format_number(value):
    """Write floating-point values with sufficient precision."""
    return format(value, ".17g")


def new_summary():
    return {
        "row_count": 0,
        "max_donor": -math.inf,
        "max_acceptor": -math.inf,
        "max_donor_position": None,
        "max_acceptor_position": None,
        "donor_236": None,
        "acceptor_455": None,
    }


###############################################################################
# READ ALPHAGENOME OUTPUT AND CREATE WT/MUTANT POSITION TABLES
###############################################################################

summaries = defaultdict(new_summary)
mutation_metadata = {}

wt_row_count = 0
mutant_row_count = 0

with (
    gzip.open(input_file, "rt", newline="") as input_handle,
    wt_output.open("w", newline="") as wt_handle,
    mut_output.open("w", newline="") as mut_handle,
):
    reader = csv.DictReader(input_handle)

    required_columns = {
        "Gene",
        "Pos",
        "Donor_raw_plus",
        "Acceptor_raw_plus",
    }

    missing_columns = required_columns - set(reader.fieldnames or [])
    if missing_columns:
        raise SystemExit(
            "FAIL: missing AlphaGenome columns: "
            + ", ".join(sorted(missing_columns))
        )

    wt_writer = csv.writer(
        wt_handle,
        delimiter="\t",
        lineterminator="\n",
    )

    mut_writer = csv.writer(
        mut_handle,
        delimiter="\t",
        lineterminator="\n",
    )

    wt_writer.writerow([
        "BC",
        "Position",
        "score_Donor",
        "score_Acceptor",
    ])

    mut_writer.writerow([
        "BC",
        "Mutated_Pos",
        "Mutated_base",
        "Position",
        "score_Donor",
        "score_Acceptor",
    ])

    for row in reader:
        gene = row["Gene"]
        position = int(row["Pos"]) + 1

        donor_text = row["Donor_raw_plus"]
        acceptor_text = row["Acceptor_raw_plus"]

        donor_score = float(donor_text)
        acceptor_score = float(acceptor_text)

        if not math.isfinite(donor_score):
            raise SystemExit(
                f"FAIL: non-finite donor score for {gene}, position {position}"
            )

        if not math.isfinite(acceptor_score):
            raise SystemExit(
                f"FAIL: non-finite acceptor score for {gene}, position {position}"
            )

        gene_summary = summaries[gene]
        gene_summary["row_count"] += 1

        # Using ">" rather than ">=" means that, in a tie, the lowest
        # position encountered is retained deterministically.
        if donor_score > gene_summary["max_donor"]:
            gene_summary["max_donor"] = donor_score
            gene_summary["max_donor_position"] = position

        if acceptor_score > gene_summary["max_acceptor"]:
            gene_summary["max_acceptor"] = acceptor_score
            gene_summary["max_acceptor_position"] = position

        if position == donor_reference_position:
            gene_summary["donor_236"] = donor_score

        if position == acceptor_reference_position:
            gene_summary["acceptor_455"] = acceptor_score

        if gene == wt_gene:
            wt_writer.writerow([
                wt_gene,
                position,
                donor_text,
                acceptor_text,
            ])
            wt_row_count += 1

        else:
            match = mutation_pattern.fullmatch(gene)

            if match is None:
                raise SystemExit(
                    f"FAIL: unexpected mutant identifier: {gene}"
                )

            mutated_position = int(match.group(1))
            mutated_base = match.group(2)

            mutation_metadata[gene] = (
                mutated_position,
                mutated_base,
            )

            mut_writer.writerow([
                wt_gene,
                mutated_position,
                mutated_base,
                position,
                donor_text,
                acceptor_text,
            ])

            mutant_row_count += 1

###############################################################################
# VALIDATE SEQUENCE-LEVEL CONTENT
###############################################################################

if wt_gene not in summaries:
    raise SystemExit("FAIL: WT GFP413 was not found")

if len(mutation_metadata) != expected_mutants:
    raise SystemExit(
        f"FAIL: expected {expected_mutants} mutants, "
        f"found {len(mutation_metadata)}"
    )

if wt_row_count != expected_sequence_length:
    raise SystemExit(
        f"FAIL: expected {expected_sequence_length} WT rows, "
        f"found {wt_row_count}"
    )

if mutant_row_count != expected_mutant_rows:
    raise SystemExit(
        f"FAIL: expected {expected_mutant_rows} mutant rows, "
        f"found {mutant_row_count}"
    )

for gene, gene_summary in summaries.items():
    if gene_summary["row_count"] != expected_sequence_length:
        raise SystemExit(
            f"FAIL: {gene} has {gene_summary['row_count']} rows; "
            f"expected {expected_sequence_length}"
        )

    if gene_summary["donor_236"] is None:
        raise SystemExit(
            f"FAIL: donor position 236 missing for {gene}"
        )

    if gene_summary["acceptor_455"] is None:
        raise SystemExit(
            f"FAIL: acceptor position 455 missing for {gene}"
        )

###############################################################################
# VALIDATE SATURATION-MUTAGENESIS IDENTIFIERS
###############################################################################

mutations_per_position = Counter()
bases_per_position = defaultdict(set)

for mutated_position, mutated_base in mutation_metadata.values():
    mutations_per_position[mutated_position] += 1
    bases_per_position[mutated_position].add(mutated_base)

expected_positions = set(range(1, expected_sequence_length + 1))
observed_positions = set(mutations_per_position)

if observed_positions != expected_positions:
    missing = sorted(expected_positions - observed_positions)
    unexpected = sorted(observed_positions - expected_positions)

    raise SystemExit(
        "FAIL: incorrect mutated-position coverage. "
        f"Missing={missing[:20]}; unexpected={unexpected[:20]}"
    )

for position in range(1, expected_sequence_length + 1):
    if mutations_per_position[position] != 3:
        raise SystemExit(
            f"FAIL: position {position} has "
            f"{mutations_per_position[position]} mutants; expected 3"
        )

    if len(bases_per_position[position]) != 3:
        raise SystemExit(
            f"FAIL: position {position} does not contain "
            "three distinct mutant bases"
        )

###############################################################################
# WT REFERENCE SCORES
###############################################################################

wt_summary = summaries[wt_gene]

wt_max_donor = wt_summary["max_donor"]
wt_max_acceptor = wt_summary["max_acceptor"]
wt_donor_236 = wt_summary["donor_236"]
wt_acceptor_455 = wt_summary["acceptor_455"]

if wt_summary["max_donor_position"] != donor_reference_position:
    raise SystemExit(
        "FAIL: WT maximum donor is not at position 236"
    )

if wt_summary["max_acceptor_position"] != acceptor_reference_position:
    raise SystemExit(
        "FAIL: WT maximum acceptor is not at position 455"
    )

###############################################################################
# CREATE CLASSIC GFP413_splicingScores_change.txt
###############################################################################

classic_columns = [
    "BC",
    "Mutated_Pos",
    "Mutated_base",
    "Max_Donor",
    "Max_Acceptor",
    "Donor_Position_236",
    "Acceptor_Position_455",
    "diff_wt_Max_Donor",
    "diff_wt_Max_Acceptor",
    "diff_wt_Donor_Position_236",
    "diff_wt_Acceptor_Position_455",
]

ordered_mutants = sorted(
    mutation_metadata,
    key=lambda gene: (
        mutation_metadata[gene][0],
        base_order[mutation_metadata[gene][1]],
    ),
)

with summary_output.open("w", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=classic_columns,
        delimiter="\t",
        lineterminator="\n",
    )

    writer.writeheader()

    for gene in ordered_mutants:
        mutated_position, mutated_base = mutation_metadata[gene]
        values = summaries[gene]

        writer.writerow({
            "BC": wt_gene,
            "Mutated_Pos": mutated_position,
            "Mutated_base": mutated_base,
            "Max_Donor": format_number(values["max_donor"]),
            "Max_Acceptor": format_number(values["max_acceptor"]),
            "Donor_Position_236": format_number(values["donor_236"]),
            "Acceptor_Position_455": format_number(values["acceptor_455"]),
            "diff_wt_Max_Donor": format_number(
                values["max_donor"] - wt_max_donor
            ),
            "diff_wt_Max_Acceptor": format_number(
                values["max_acceptor"] - wt_max_acceptor
            ),
            "diff_wt_Donor_Position_236": format_number(
                values["donor_236"] - wt_donor_236
            ),
            "diff_wt_Acceptor_Position_455": format_number(
                values["acceptor_455"] - wt_acceptor_455
            ),
        })

###############################################################################
# CREATE A/C/G/T MATRICES USED BY THE OLD R SCRIPT
###############################################################################

def write_score_matrix(score_key, output_path):
    values_by_position = defaultdict(dict)

    for gene, (mutated_position, mutated_base) in mutation_metadata.items():
        values_by_position[mutated_position][mutated_base] = (
            summaries[gene][score_key]
        )

    if score_key == "donor_236":
        wt_score = wt_donor_236
    elif score_key == "acceptor_455":
        wt_score = wt_acceptor_455
    else:
        raise ValueError(f"Unsupported score key: {score_key}")

    with output_path.open("w", newline="") as handle:
        writer = csv.writer(
            handle,
            delimiter="\t",
            lineterminator="\n",
        )

        writer.writerow(["Mutated_Pos", "A", "C", "G", "T"])

        for position in range(1, expected_sequence_length + 1):
            mutant_values = values_by_position[position]
            present_bases = set(mutant_values)
            missing_bases = all_bases - present_bases

            if len(present_bases) != 3 or len(missing_bases) != 1:
                raise SystemExit(
                    f"FAIL: cannot infer WT base at position {position}"
                )

            wt_base = next(iter(missing_bases))

            row = {"Mutated_Pos": position}

            for base in all_bases:
                if base == wt_base:
                    row[base] = wt_score
                else:
                    row[base] = mutant_values[base]

            writer.writerow([
                position,
                format_number(row["A"]),
                format_number(row["C"]),
                format_number(row["G"]),
                format_number(row["T"]),
            ])


write_score_matrix(
    "donor_236",
    donor_matrix_output,
)

write_score_matrix(
    "acceptor_455",
    acceptor_matrix_output,
)

# The historical summed_up_scores.tsv file contained the same donor-236 matrix.
legacy_donor_matrix_output.write_bytes(
    donor_matrix_output.read_bytes()
)

###############################################################################
# FINAL REPORT
###############################################################################

print("\nFINAL CONVERSION AUDIT: PASS")
print(f"Input:                   {input_file}")
print(f"Output directory:        {output_dir}")
print(f"WT position rows:        {wt_row_count}")
print(f"Mutants:                 {len(mutation_metadata)}")
print(f"Mutant position rows:    {mutant_row_count}")
print(
    "WT maximum donor:       "
    f"{format_number(wt_max_donor)} "
    f"at position {wt_summary['max_donor_position']}"
)
print(
    "WT maximum acceptor:    "
    f"{format_number(wt_max_acceptor)} "
    f"at position {wt_summary['max_acceptor_position']}"
)
print(f"WT donor position 236:   {format_number(wt_donor_236)}")
print(f"WT acceptor position 455:{format_number(wt_acceptor_455)}")

print("\nCreated files:")
for path in [
    wt_output,
    mut_output,
    summary_output,
    donor_matrix_output,
    acceptor_matrix_output,
    legacy_donor_matrix_output,
]:
    print(f" - {path} ({path.stat().st_size} bytes)")
