#!/usr/bin/env python3
"""Build the DoE acceptor working table. Run from POSITION_DON_ACC_ACTIVITY_CORR/ACCEPTOR."""

import os
from pathlib import Path
from tempfile import NamedTemporaryFile


READS = Path("BC_reads.tsv")
MOTIFS = Path("MOH195_GT_AG_table.tsv")
MERGED = Path("../../MERGED_PREDICTORS/Acceptor_merged_splicing.tsv")
OUTPUT = Path("Acceptor_merged_splicing_with_acceptor_AG.ONLYAG_pos71-1027_reads50_AGshift.tsv")

FIRST, LAST = 71, 1027
MOTIF_OFFSETS = (-2, -1, 0)
FASTA = Path("../../SpliceTransformer/MOH195.fa")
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
    sequences = {}
    name = None
    with FASTA.open() as source:
        for line in source:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in selected:
                    if name in sequences:
                        raise ValueError(f"{FASTA}: duplicate BC {name}")
                    sequences[name] = []
            elif name in selected:
                sequences[name].append(line.upper())

    expected = {}
    for bc in selected:
        sequence = "".join(sequences.get(bc, ()))
        if len(sequence) != 1047:
            raise ValueError(f"{FASTA}: expected 1047 bases for {bc}, found {len(sequence)}")
        # At a 1-based acceptor position p, AG occupies bases p-2 and p-1.
        expected[bc] = bytes(2 if sequence[p-3:p-1] == "AG" else 1
                             for p in range(FIRST, LAST + 1))

    # Test motif labels at A, G, or the first exonic base against the FASTA.
    tracks = {offset: {bc: bytearray(WIDTH) for bc in selected}
              for offset in MOTIF_OFFSETS}
    with MOTIFS.open() as source:
        header = next(source, "").split()
        ag_name = "Acceptor_AG" if "Acceptor_AG" in header else "Donor_AG"
        if header[:2] != ["Sequence_ID", "Position"] or header.count(ag_name) != 1:
            raise ValueError(f"{MOTIFS}: unexpected header")
        ag_column = header.index(ag_name)
        for line_no, line in enumerate(source, 2):
            fields = line.split()
            if not fields or fields[0] not in selected:
                continue
            bc = fields[0]
            if len(fields) != len(header):
                raise ValueError(f"{MOTIFS}:{line_no}: unexpected column count")
            position = int(fields[1])
            ag = fields[ag_column]
            if ag not in {"YES", "NO"}:
                raise ValueError(f"{MOTIFS}:{line_no}: invalid Acceptor_AG")
            for offset, motifs in tracks.items():
                index = position - offset - FIRST
                if 0 <= index < WIDTH:
                    if motifs[bc][index]:
                        raise ValueError(f"{MOTIFS}:{line_no}: duplicate position for {bc}")
                    motifs[bc][index] = 2 if ag == "YES" else 1

    matches = [offset for offset, motifs in tracks.items()
               if all(motifs[bc] == expected[bc] for bc in selected)]
    if len(matches) != 1:
        raise ValueError(f"{MOTIFS}: expected one offset with complete FASTA agreement, found {matches}")
    offset = matches[0]
    print(f"Validated {ag_name} motif coordinate = acceptor Position {offset:+d} against {FASTA}", flush=True)
    return tracks[offset]


def write_acceptor_table(destination, motifs):
    written = 0
    represented = set()
    with MERGED.open() as source:
        header = next(source, "").rstrip("\r\n").split("\t")
        if (header[:3] != ["Sample", "Position", "Splicing"]
                or len(header) != 16 or len(set(header)) != len(header)
                or any(not column.startswith("Acceptor_") for column in header[3:])):
            raise ValueError(f"{MERGED}: expected Sample, Position, Splicing and 13 acceptor scores")

        destination.write("\t".join(header[:3] + ["Acceptor_AG"] + header[3:]) + "\n")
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
            written, represented = write_acceptor_table(destination, motifs)
        os.link(temporary, OUTPUT)
    finally:
        temporary.unlink()

    print(f"Positions checked: {len(selected) * WIDTH:,}")
    print(f"AG rows written: {written:,}. BCs represented: {represented:,}")
    print(f"Output: {OUTPUT}")


if __name__ == "__main__":
    main()
