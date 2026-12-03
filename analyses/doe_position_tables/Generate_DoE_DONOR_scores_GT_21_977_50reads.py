#!/usr/bin/env python3
"""Build the DoE donor working table. Run from POSITION_DON_ACC_ACTIVITY_CORR/DONOR."""

import os
from pathlib import Path
from tempfile import NamedTemporaryFile


READS = Path("BC_reads.tsv")
MOTIFS = Path("MOH195_GT_AG_table.tsv")
MERGED = Path("../../MERGED_PREDICTORS/Donor_merged_splicing.tsv")
OUTPUT = Path("Donor_merged_splicing_with_donor_GT.ONLYGT_pos21-977_reads50_GTshift.tsv")

FIRST, LAST = 21, 977
GT_POSITION_OFFSET = 1
WIDTH = LAST - FIRST + 1
MIN_READS = 50


def select_barcodes():
    counts = {}
    with READS.open() as source:
        if next(source, "").split() != ["BC", "reads"]:
            raise ValueError(f"{READS}: unexpected header")
        for line_no, line in enumerate(source, 2):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 2 or not fields[1].isascii() or not fields[1].isdigit():
                raise ValueError(f"{READS}:{line_no}: invalid read count")
            bc, reads = fields
            if bc in counts:
                raise ValueError(f"{READS}:{line_no}: duplicate BC {bc}")
            counts[bc] = int(reads)

    selected = {bc for bc, reads in counts.items() if reads >= MIN_READS}
    if not selected:
        raise ValueError(f"{READS}: no constructs with >= {MIN_READS} reads")
    print(f"Constructs in {READS}: {len(counts)}. With >= {MIN_READS} reads: {len(selected)}", flush=True)
    return selected


def load_motifs(selected):
    # Each byte stores one position. 0 is absent, 1 is NO, and 2 is YES.
    motifs = {bc: bytearray(WIDTH) for bc in selected}
    with MOTIFS.open() as source:
        if next(source, "").split()[:3] != ["Sequence_ID", "Position", "Donor_GT"]:
            raise ValueError(f"{MOTIFS}: unexpected header")
        for line_no, line in enumerate(source, 2):
            fields = line.split()
            if not fields or fields[0] not in motifs:
                continue
            bc, position_text, gt, *_ = fields
            # The motif table labels the first base of GT. Donor positions
            # label the last exonic base immediately before GT.
            position = int(position_text) - GT_POSITION_OFFSET
            if not FIRST <= position <= LAST:
                continue
            index = position - FIRST
            if motifs[bc][index] or gt not in {"YES", "NO"}:
                raise ValueError(f"{MOTIFS}:{line_no}: duplicate position or invalid Donor_GT")
            motifs[bc][index] = 2 if gt == "YES" else 1

    for bc, track in motifs.items():
        if 0 in track:
            position = FIRST + track.index(0)
            raise ValueError(
                f"{MOTIFS}: missing GT position {position + GT_POSITION_OFFSET} "
                f"for {bc} at donor position {position}"
            )
    return motifs


def write_donor_table(destination, motifs):
    written = 0
    represented = set()
    with MERGED.open() as source:
        header = next(source, "").rstrip("\r\n").split("\t")
        if (header[:3] != ["Sample", "Position", "Splicing"]
                or len(header) != 16 or len(set(header)) != len(header)
                or any(not column.startswith("Donor_") for column in header[3:])):
            raise ValueError(f"{MERGED}: expected Sample, Position, Splicing and 13 donor scores")

        destination.write("\t".join(header[:3] + ["Donor_GT"] + header[3:]) + "\n")
        for line_no, line in enumerate(source, 2):
            bc, _, rest = line.partition("\t")
            if bc not in motifs:
                continue
            fields = rest.rstrip("\r\n").split("\t")
            position = int(fields[0])
            if not FIRST <= position <= LAST:
                continue
            index = position - FIRST
            status = motifs[bc][index]
            if len(fields) != len(header) - 1 or status == 0:
                raise ValueError(f"{MERGED}:{line_no}: invalid or duplicate row for {bc} at {position}")
            motifs[bc][index] = 0
            if status == 2:
                destination.write("\t".join([bc, *fields[:2], "YES", *fields[2:]]) + "\n")
                written += 1
                represented.add(bc)

    for bc, track in motifs.items():
        if any(track):
            index = next(index for index, status in enumerate(track) if status)
            raise ValueError(f"{MERGED}: missing position {FIRST + index} for {bc}")
    return written, len(represented)


def main():
    if OUTPUT.exists():
        raise FileExistsError(f"Output already exists: {OUTPUT}")

    selected = select_barcodes()
    motifs = load_motifs(selected)

    with NamedTemporaryFile(mode="w", dir=OUTPUT.parent, prefix=OUTPUT.name + ".",
                            suffix=".partial", delete=False) as destination:
        temporary = Path(destination.name)
    try:
        with temporary.open("w") as destination:
            written, represented = write_donor_table(destination, motifs)
        os.link(temporary, OUTPUT)
    finally:
        temporary.unlink()

    print(f"Positions checked: {len(selected) * WIDTH:,}")
    print(f"GT rows written: {written:,}. BCs represented: {represented:,}")
    print(f"Output: {OUTPUT}")


if __name__ == "__main__":
    main()
