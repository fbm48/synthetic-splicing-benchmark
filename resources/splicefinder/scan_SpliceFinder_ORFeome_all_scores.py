#!/usr/bin/env python3
"""Export unfiltered CNN.h5 scores at every original FASTA base.

Channels follow the supplied test_Cla.py: 0=acceptor, 1=donor,
2=nonsplice. Placement follows generate.py: donor is window index 200
(first intronic base); acceptor is index 199 (last intronic base).
No auxiliary acceptor_dis/donor_dis classification filters are applied.
"""
import argparse
import csv
import hashlib
import heapq
import json
from pathlib import Path
import sys
import numpy as np


def read_fasta(path):
    records = []
    seen = set()
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if name is not None:
                    records.append((name, ''.join(parts).upper()))
                name = line[1:].split()[0]
                if name in seen:
                    raise ValueError('Duplicate FASTA ID: ' + name)
                seen.add(name)
                parts = []
            else:
                if name is None:
                    raise ValueError('Sequence before FASTA header')
                parts.append(''.join(line.split()))
    if name is not None:
        records.append((name, ''.join(parts).upper()))
    if not records or any(not seq for _, seq in records):
        raise ValueError('Empty FASTA or empty sequence')
    return records


def predict_sites(model, seq, batch_size):
    """L+1 windows with 200 zero-encoded Ns on each side -> L/site type."""
    length = len(seq)
    encoded = np.zeros((length + 400, 4), dtype=np.float32)
    for i, base in enumerate(seq):
        if base in 'ACGT':
            encoded[i + 200, 'ACGT'.index(base)] = 1
    scores = np.empty((length + 1, 3), dtype=np.float32)
    for first in range(0, length + 1, batch_size):
        stop = min(first + batch_size, length + 1)
        batch = np.stack([encoded[j:j + 400] for j in range(first, stop)])
        result = np.asarray(model.predict(batch, verbose=0))
        if result.shape != (stop - first, 3):
            raise ValueError('Expected three CNN channels; got ' + str(result.shape))
        if not np.isfinite(result).all() or (result < 0).any() or (result > 1).any():
            raise ValueError('Invalid model probabilities')
        if not np.allclose(result.sum(axis=1), 1, atol=1e-4):
            raise ValueError('CNN outputs do not sum to one')
        scores[first:stop] = result
    # At 1-based original position p, donor uses anchor p-1, acceptor p.
    return scores[:-1, 1], scores[1:, 0]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', required=True, type=Path)
    parser.add_argument('--model', required=True, type=Path)
    parser.add_argument('--outdir', required=True, type=Path)
    parser.add_argument('--limit', type=int, help='First N ORFs for a pilot run')
    parser.add_argument('--batch-size', type=int, default=512)
    args = parser.parse_args()
    if args.batch_size < 1 or (args.limit is not None and args.limit < 1):
        parser.error('Batch size and limit must be positive')
    records = read_fasta(args.fasta)
    if args.limit is not None:
        records = records[:args.limit]
    args.outdir.mkdir(parents=True, exist_ok=False)
    from keras.models import load_model
    model = load_model(str(args.model), compile=False)
    print('Loaded model; class 0=acceptor, class 1=donor, class 2=nonsplice', flush=True)
    tops = {'Donor': [], 'Acceptor': []}
    total = 0
    output = args.outdir / 'SpliceFinder_per_position_scores.tsv'
    partial = output.with_suffix('.tsv.partial')
    with partial.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['Sequence_ID', 'Position', 'Donor_score', 'Acceptor_score'])
        for index, (name, seq) in enumerate(records, 1):
            donor, acceptor = predict_sites(model, seq, args.batch_size)
            for p, (ds, acs) in enumerate(zip(donor, acceptor), 1):
                writer.writerow([name, p, repr(float(ds)), repr(float(acs))])
                # Diagnostics only: no motif or score filtering in the export.
                for site, score, motif in (
                    ('Donor', ds, seq[p-1:p+1] == 'GT'),
                    ('Acceptor', acs, p >= 2 and seq[p-2:p] == 'AG'),
                ):
                    item = (float(score), name, p, bool(motif))
                    heapq.heappush(tops[site], item)
                    if len(tops[site]) > 1000:
                        heapq.heappop(tops[site])
            total += len(seq)
            print('{}/{} {}: {} bases; all positions scored'.format(
                index, len(records), name, len(seq)), flush=True)
    partial.rename(output)
    diagnostics = {}
    for site, top in tops.items():
        diagnostics[site] = {
            'top_n': len(top),
            'canonical_motif': 'GT beginning at Position' if site == 'Donor' else 'AG ending at Position',
            'canonical_percent': 100 * sum(x[3] for x in top) / len(top),
            'minimum_top_score': min(x[0] for x in top),
            'maximum_score': max(x[0] for x in top),
        }
    summary = {
        'ORFs': len(records), 'Rows': total, 'Scores_per_site_type': total,
        'Coordinate_system': '1-based complete original FASTA sequence',
        'Donor_position': 'first intronic base; zero-based window index 200',
        'Acceptor_position': 'last intronic base; zero-based window index 199',
        'CNN_channels': {'0': 'acceptor', '1': 'donor', '2': 'nonsplice'},
        'Window_width': 400, 'Padding_Ns_per_end': 200,
        'Windows_per_ORF': 'L+1; donor anchors 0..L-1, acceptor anchors 1..L',
        'Filtering': 'none; no thresholds, motif filters or auxiliary discrimination models',
        'Precision': 'unrounded model probabilities exported as Python floats',
        'Boundary_policy': 'padded scores retained; unknown flanks encoded as zeros',
        'Note': 'donor and acceptor at the same position use adjacent windows; their scores need not sum to one',
        'FASTA_sha256': sha256(args.fasta), 'Model_sha256': sha256(args.model),
        'Script_sha256': sha256(Path(__file__)),
        'Top_score_motif_diagnostics': diagnostics,
        'Output': str(output), 'Experimental_merge_performed': False,
    }
    (args.outdir / 'SpliceFinder_scan_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
