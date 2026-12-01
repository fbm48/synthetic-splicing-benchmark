#!/usr/bin/env python3
"""Assign Pangolin GFP6138 scores exclusively to donor or acceptor roles.

The score coordinate q is zero-based. For this GFP experimental grid,
experimental Position P = q + 1 for both roles. A donor GT begins at P+1;
an acceptor AG ends at P-1. Inputs are streamed in lockstep and all keys are
validated before the staged output directory is published.
"""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
from collections import Counter
from pathlib import Path
import shutil
import tempfile


def read_fasta(path):
    sequences = {}
    name = None
    parts = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    sequences[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                if name in sequences:
                    raise ValueError("Duplicate FASTA ID: " + name)
                parts = []
            else:
                if name is None:
                    raise ValueError("Sequence before FASTA header")
                parts.append("".join(line.split()))
        if name is not None:
            sequences[name] = "".join(parts).upper()
    if not sequences or any(not seq for seq in sequences.values()):
        raise ValueError("Empty FASTA or sequence")
    return sequences


def finite(text, label, bounded=True):
    value = float(text)
    if not math.isfinite(value) or (bounded and not 0 <= value <= 1):
        raise ValueError("Invalid numeric value at {}: {}".format(label, text))
    return value


def score_rows(path, sequences):
    next_q = {}
    with open(path) as fh:
        header = next(fh, "").split()
        if header != ["Sample", "Position", "Score"]:
            raise ValueError("Unexpected score header in {}: {}".format(path, header))
        for line_no, line in enumerate(fh, 2):
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != 3:
                raise ValueError("{}:{}: expected three columns".format(path, line_no))
            name, q_text, score = fields
            if name not in sequences:
                raise ValueError("{}:{}: unknown sequence {}".format(path, line_no, name))
            q = int(q_text)
            expected = next_q.get(name, 0)
            if q != expected or q >= len(sequences[name]):
                raise ValueError("{}:{}: expected {} q={}, found q={}".format(
                    path, line_no, name, expected, q))
            finite(score, "{}:{}".format(path, line_no))
            next_q[name] = q + 1
            yield name, q, score
    missing = [name for name, seq in sequences.items()
               if next_q.get(name) != len(seq)]
    if missing or len(next_q) != len(sequences):
        raise ValueError("{}: incomplete score coverage; missing sequences={}".format(
            path, len(missing)))


def grid_rows(path, sequences):
    next_p = {}
    with open(path) as fh:
        for line_no, line in enumerate(fh, 1):
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != 3:
                raise ValueError("{}:{}: expected three columns".format(path, line_no))
            name, p_text, activity = fields
            if name not in sequences:
                raise ValueError("{}:{}: unknown sequence {}".format(path, line_no, name))
            p = int(p_text)
            expected = next_p.get(name, 1)
            if p != expected or p > len(sequences[name]):
                raise ValueError("{}:{}: expected {} Position {}, found {}".format(
                    path, line_no, name, expected, p))
            finite(activity, "{}:{} activity".format(path, line_no))
            next_p[name] = p + 1
            yield name, p, activity
    missing = [name for name, seq in sequences.items()
               if next_p.get(name) != len(seq) + 1]
    if missing or len(next_p) != len(sequences):
        raise ValueError("{}: incomplete experimental grid; missing sequences={}".format(
            path, len(missing)))


def pssm_rows(path, site, sequences):
    next_p = {}
    value_column = site + "_score"
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"Sequence_ID", "Position", "Splicing", value_column}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Unexpected PSSM header in {}: {}".format(path, reader.fieldnames))
        for line_no, row in enumerate(reader, 2):
            name = row["Sequence_ID"]
            if name not in sequences:
                raise ValueError("{}:{}: unknown sequence {}".format(path, line_no, name))
            p = int(row["Position"])
            expected = next_p.get(name, 1)
            if p != expected or p > len(sequences[name]):
                raise ValueError("{}:{}: expected {} Position {}, found {}".format(
                    path, line_no, name, expected, p))
            activity = row["Splicing"]
            finite(activity, "{}:{} PSSM Splicing".format(path, line_no))
            score = row[value_column]
            if score != "NA":
                finite(score, "{}:{} {}".format(path, line_no, value_column), bounded=False)
            next_p[name] = p + 1
            yield name, p, activity, score
    missing = [name for name, seq in sequences.items()
               if next_p.get(name) != len(seq) + 1]
    if missing or len(next_p) != len(sequences):
        raise ValueError("{}: incomplete PSSM grid; missing sequences={}".format(
            path, len(missing)))


def role_at(seq, p, donor_pssm, acceptor_pssm):
    # P is 1-based. GFP donor GT starts at P+1; acceptor AG ends at P-1.
    gt = p < len(seq) - 1 and seq[p:p+2] == "GT"
    ag = p >= 3 and seq[p-3:p-1] == "AG"
    if gt and ag:
        if donor_pssm == "NA" or acceptor_pssm == "NA":
            raise ValueError("Shared GT/AG candidate lacks a PSSM score at Position {}".format(p))
        d = finite(donor_pssm, "Donor_PSSM at Position {}".format(p), bounded=False)
        a = finite(acceptor_pssm, "Acceptor_PSSM at Position {}".format(p), bounded=False)
        if d == a:
            raise ValueError("Exact shared PSSM tie at Position {}".format(p))
        return ("donor" if d > a else "acceptor"), "shared_PSSM", gt, ag
    if gt:
        return "donor", "GT_only", gt, ag
    if ag:
        return "acceptor", "AG_only", gt, ag
    return "unassigned", "neither_motif", gt, ag


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", default="BC_GFP.fasta")
    ap.add_argument("--raw", default="Pangolin_RAW_splicing_score.txt")
    ap.add_argument("--usage", default="Pangolin_USAGE_splicing_score.txt")
    ap.add_argument("--donor-grid", default="Don.combined_output.tsv")
    ap.add_argument("--acceptor-grid", default="Acc.combined_output.tsv")
    ap.add_argument("--donor-pssm", default="Donor_PSSM_Splicing.tsv")
    ap.add_argument("--acceptor-pssm", default="Acceptor_PSSM_Splicing.tsv")
    ap.add_argument("--outdir", default="Pangolin_GFP6138_harmonized")
    args = ap.parse_args()

    paths = [Path(getattr(args, attr)) for attr in (
        "fasta", "raw", "usage", "donor_grid", "acceptor_grid", "donor_pssm", "acceptor_pssm")]
    for path in paths:
        if not path.is_file():
            raise FileNotFoundError(str(path))
    outdir = Path(args.outdir)
    if outdir.exists():
        raise FileExistsError("Output directory already exists: {}; choose a new --outdir".format(outdir))

    sequences = read_fasta(args.fasta)
    total_bases = sum(map(len, sequences.values()))
    if len(sequences) != 6138 or total_bases != 6426486:
        raise ValueError("Unexpected GFP6138 reference: sequences={}, bases={}".format(
            len(sequences), total_bases))

    # These iterators independently validate complete per-sequence grids.
    streams = [
        score_rows(args.raw, sequences), score_rows(args.usage, sequences),
        grid_rows(args.donor_grid, sequences), grid_rows(args.acceptor_grid, sequences),
        pssm_rows(args.donor_pssm, "Donor", sequences),
        pssm_rows(args.acceptor_pssm, "Acceptor", sequences),
    ]
    names = ["RAW", "USAGE", "Donor grid", "Acceptor grid", "Donor PSSM", "Acceptor PSSM"]
    counts = Counter()
    summary_tables = {}
    all_rows = 0
    staging = Path(tempfile.mkdtemp(prefix=".pangolin_gfp6138_", dir=str(outdir.parent or Path("."))))
    try:
        output_paths = {}
        handles = {}
        writers = {}
        for site in ("Donor", "Acceptor"):
            for mode in ("RAW", "USAGE"):
                filename = "{}_Pangolin_{}_Splicing.tsv".format(site, mode)
                path = staging / filename
                handle = path.open("w", newline="")
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(["Sequence_ID", "Position", "Splicing", site + "_score"])
                output_paths[(site, mode)] = filename
                handles[(site, mode)] = handle
                writers[(site, mode)] = writer

        audit_path = staging / "Pangolin_GFP6138_role_assignment_audit.tsv.gz"
        with gzip.open(audit_path, "wt", newline="") as audit_fh:
            audit = csv.writer(audit_fh, delimiter="\t", lineterminator="\n")
            audit.writerow(["Sequence_ID", "Pangolin_q_0based", "Experimental_Position",
                            "GT_compatible", "AG_compatible", "Role", "Reason",
                            "Donor_PSSM", "Acceptor_PSSM", "RAW_original", "USAGE_original"])
            sentinel = object()
            for line_no, group in enumerate(itertools.zip_longest(*streams, fillvalue=sentinel), 1):
                if any(item is sentinel for item in group):
                    raise ValueError("Input row counts differ; first mismatch near row {}".format(line_no))
                raw, usage, dgrid, agrid, dpssm, apssm = group
                name, q, raw_score = raw
                if usage[:2] != (name, q):
                    raise ValueError("RAW/USAGE key mismatch at joined row {}".format(line_no))
                p = q + 1
                for label, row in (("Donor grid", dgrid), ("Acceptor grid", agrid),
                                   ("Donor PSSM", dpssm), ("Acceptor PSSM", apssm)):
                    if row[0] != name or row[1] != p:
                        raise ValueError("{} key mismatch at row {}: expected {} Position {}, found {} Position {}".format(
                            label, line_no, name, p, row[0], row[1]))
                if finite(dpssm[2], "Donor PSSM usage at {}:{}".format(name, p)) != finite(dgrid[2], "Donor grid {}:{}".format(name, p)):
                    raise ValueError("Donor PSSM Splicing differs from current experimental grid at {}:{}".format(name, p))
                if finite(apssm[2], "Acceptor PSSM usage at {}:{}".format(name, p)) != finite(agrid[2], "Acceptor grid {}:{}".format(name, p)):
                    raise ValueError("Acceptor PSSM Splicing differs from current experimental grid at {}:{}".format(name, p))

                role, reason, gt, ag = role_at(
                    sequences[name], p, dpssm[3], apssm[3])
                counts[reason + ":" + role] += 1
                audit.writerow([name, q, p, int(gt), int(ag), role, reason,
                                dpssm[3], apssm[3], raw_score, usage[2]])

                for site, grid_row in (("Donor", dgrid), ("Acceptor", agrid)):
                    activity = grid_row[2]
                    active = finite(activity, "{} activity {}:{}".format(site, name, p)) > 0
                    for mode, score_row in (("RAW", raw), ("USAGE", usage)):
                        original = score_row[2]
                        selected = role == site.lower()
                        final = original if selected else "0"
                        writers[(site, mode)].writerow([name, p, activity, final])
                        stat = summary_tables.setdefault((site, mode), {
                            "Rows": 0, "Active_sites": 0, "Active_sites_with_positive_score": 0,
                            "Scores_equal_zero": 0, "Positions_retaining_original_score": 0,
                            "Positions_assigned_zero_by_role": 0,
                        })
                        stat["Rows"] += 1
                        stat["Active_sites"] += int(active)
                        stat["Active_sites_with_positive_score"] += int(active and float(final) > 0)
                        stat["Scores_equal_zero"] += int(float(final) == 0)
                        stat["Positions_retaining_original_score"] += int(selected)
                        stat["Positions_assigned_zero_by_role"] += int(not selected)
                all_rows += 1
        for handle in handles.values():
            handle.close()
        if all_rows != total_bases:
            raise ValueError("Joined rows {} differ from FASTA bases {}".format(all_rows, total_bases))

        tables = []
        for (site, mode), stats in summary_tables.items():
            stats.update({
                "Site": site,
                "Mode": mode,
                "Formula": "Experimental Position = Pangolin zero-based q + 1",
                "Matched_scores": all_rows,
                "Missing_scores": 0,
                "Output": output_paths[(site, mode)],
            })
            tables.append(stats)
        report = {
            "Dataset": "GFP6138",
            "FASTA": str(args.fasta),
            "FASTA_sha256": sha256(args.fasta),
            "Sequences": len(sequences),
            "Reference_bases": total_bases,
            "Coordinate_mapping": {
                "Donor": "Experimental Position = Pangolin q + 1",
                "Acceptor": "Experimental Position = Pangolin q + 1",
                "Basis": "Top-1000 GT/AG score diagnostic plus independent active-site motif audit",
                "GFP_grid_motifs": {
                    "Donor": "GT begins at experimental Position + 1",
                    "Acceptor": "AG ends at experimental Position - 1",
                },
            },
            "Assignment_counts_original_positions": dict(counts),
            "Assignment": "GT-only donor; AG-only acceptor; shared higher PSSM at the mapped experimental Position; exact ties stop",
            "Neither_motif_policy": "Both derived role scores are zero; original RAW and USAGE retained in the compressed audit",
            "Role_shared_between_RAW_and_USAGE": True,
            "PSSM_validation": "PSSM experimental Splicing values matched the corresponding current grids row by row",
            "Score_precision": "Original Pangolin score strings retained for selected roles; non-selected roles set to zero",
            "Experimental_usage": "Original values and row order retained",
            "NA_policy": "No NA expected: q=0..1046 maps one-to-one to experimental Position=1..1047",
            "Audit": "Pangolin_GFP6138_role_assignment_audit.tsv.gz",
            "Tables": tables,
        }
        (staging / "Pangolin_GFP6138_merge_summary.json").write_text(
            json.dumps(report, indent=2) + "\n")
        os.rename(staging, outdir)
    except Exception:
        for handle in locals().get("handles", {}).values():
            if not handle.closed:
                handle.close()
        shutil.rmtree(staging, ignore_errors=True)
        raise

    print(json.dumps(report, indent=2))
    print("COMPLETE: four GFP Pangolin tables and the role-assignment audit were written to {}".format(outdir))


if __name__ == "__main__":
    main()
