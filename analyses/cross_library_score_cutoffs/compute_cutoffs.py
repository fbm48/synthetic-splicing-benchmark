#!/usr/bin/env python3
"""Compare original score cutoffs for 90% recall of sites above a specified observed usage."""
import csv
import hashlib
import math
import sys
from pathlib import Path

LIBRARIES = ("GFP3125", "DoE", "ORFeome")
PREDICTORS = {
    "Splicetransformer": "SpliceTransformer",
    "Alphagenome-RAW": "AlphaGenome (Raw)",
    "Alphagenome-USAGE": "AlphaGenome (Usage)",
    "SpliceAI": "SpliceAI",
    "Pangolin-RAW": "Pangolin (Raw)",
    "Pangolin-USAGE": "Pangolin (Usage)",
    "OpenspliceAI": "OpenSpliceAI",
    "GeneSplicer": "GeneSplicer",
    "NNSplice": "NNSplice",
    "PSSM": "PSSM",
    "Splicefinder": "SpliceFinder",
    "Spliceator": "Spliceator",
    "MaxEntScan": "MaxEntScan",
}


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def ratio(numerator, denominator):
    return 100 * numerator / denominator if denominator else None


def metrics(library, site, predictor, usage, policy, cutoff, positions,
            scored, active, active_scored, flagged, tp):
    negatives = positions - active
    fp = flagged - tp
    if not (0 <= tp <= active_scored <= active <= positions
            and 0 <= flagged <= scored <= positions
            and 0 <= fp <= scored - active_scored <= negatives):
        raise ValueError(f"Inconsistent counts for {library} / {site} / {predictor}")
    return dict(Library=library, Site=site, Predictor=predictor, Usage_gt=usage,
                Policy=policy, Target_recall_pct=90, Score_cutoff=cutoff,
                Positions=positions, Scored=scored, Active=active,
                Active_scored=active_scored, Negative=negatives, Flagged=flagged,
                True_positive=tp, False_positive=fp, False_negative=active-tp,
                True_negative=negatives-fp, Recall_pct=ratio(tp, active),
                FPR_pct=ratio(fp, negatives), Precision_pct=ratio(tp, flagged),
                Flagged_pct=ratio(flagged, positions),
                Max_possible_recall_pct=ratio(active_scored, active),
                Reaches_90_pct=10*tp >= 9*active if active else None)


def parse_score(raw):
    if raw.strip().upper() in {"", "NA", "NAN"}:
        return math.nan
    return float(raw)


def read_scores(run_dir, lib, site, usage):
    manifest = run_dir / lib / "input_manifest.tsv"
    hits = [r for r in read_tsv(manifest) if r["Library"] == lib and r["Site"] == site]
    if len(hits) != 1:
        raise ValueError(f"Expected one input for {lib} / {site} in {manifest}")
    entry = hits[0]
    path = Path(entry["Input"])
    digest = hashlib.md5()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024**2), b""):
            digest.update(chunk)
    if digest.hexdigest() != entry["MD5"]:
        raise ValueError(f"Input checksum differs from {manifest}: {path}")
    scored = {p: [] for p in PREDICTORS}
    keys, samples = set(), set()
    active = 0
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            sample = row["Sample"]
            if lib == "DoE" and sample == "GFP02.47":
                continue
            key = (sample, int(row["Position"]))
            value = float(row["Splicing"])
            if not sample or sample == "NA" or key in keys or not 0 <= value <= 1:
                raise ValueError(f"Invalid position, sample or usage in {path}: {key}")
            keys.add(key)
            samples.add(sample)
            positive = value > usage
            active += positive
            for predictor, values in scored.items():
                score = parse_score(row[f"{site}_{predictor}"])
                if math.isfinite(score):
                    values.append((score, positive))
    if len(keys) != int(entry["Rows_used"]) or len(samples) != int(entry["Constructs_used"]):
        raise ValueError(f"Input population disagrees with {manifest}: {path}")
    return len(keys), active, scored


def evaluate_cutoffs(run_dir, site, usage):
    local_rows = []
    for lib in LIBRARIES:
        print(f"Reading and verifying {lib} / {site}", flush=True)
        positions, active, scored = read_scores(run_dir, lib, site, usage)
        for predictor, values in scored.items():
            positives = sorted((score for score, event in values if event), reverse=True)
            required = (9 * active + 9) // 10
            cutoff = positives[required - 1] if 0 < required <= len(positives) else None
            score_min = min((score for score, _ in values), default=None)
            score_max = max((score for score, _ in values), default=None)

            policy = "Library-specific cutoff"
            selected = cutoff
            if selected is None:
                status = ("No positives" if active == 0 else "90% recall unattainable")
                row = metrics(lib, site, predictor, usage, policy, None, positions,
                              len(values), active, len(positives), 0, 0)
                for field in ("Flagged", "True_positive", "False_positive",
                              "False_negative", "True_negative", "Recall_pct", "FPR_pct",
                              "Flagged_pct", "Reaches_90_pct"):
                    row[field] = None
                row["Flagged_of_scored_pct"] = None
            else:
                status = "OK"
                flagged = tp = 0
                for score, event in values:
                    if score >= selected:
                        flagged += 1
                        tp += event
                row = metrics(lib, site, predictor, usage, policy, selected, positions,
                              len(values), active, len(positives), flagged, tp)
                row["Flagged_of_scored_pct"] = ratio(flagged, len(values))
            row.update(Score_min=score_min, Score_max=score_max, Status=status)
            local_rows.append(row)
    return local_rows


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[2] not in ("Donor", "Acceptor"):
        raise SystemExit("Usage: compute_cutoffs.py MANIFEST_DIR Donor|Acceptor OUTPUT_TSV")
    manifests, site, output = sys.argv[1:]
    write_table(Path(output), evaluate_cutoffs(Path(manifests), site, 0.02))
