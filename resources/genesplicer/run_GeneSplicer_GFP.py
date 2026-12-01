#!/usr/bin/env python3
"""Run from GeneSplicer_SOLVED using Python 3 (standard library only).

Inputs: sources/genesplicer, human/, BC_GFP.fasta.
Writes single-line CRLF FASTAs, raw predictions, logs, forward-strand score
files and a validation summary. Existing generated files are overwritten.
The score files retain raw Start; final merge: donor=Start, acceptor=Start+1.
"""
import argparse
import hashlib
import csv
import json
import math
import re
import subprocess
from pathlib import Path


def read_fasta(path):
    records = {}
    current = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                current = line[1:].split()[0]
                if not re.fullmatch(r'[A-Za-z0-9_.-]+', current) or current in records:
                    raise ValueError(f'Invalid or duplicate FASTA ID: {current}')
                records[current] = ''
            else:
                if current is None:
                    raise ValueError('Sequence before FASTA header')
                records[current] += ''.join(line.split()).upper()
    if not records:
        raise ValueError('Empty FASTA')
    for name, seq in records.items():
        if not seq or set(seq) - set('ACGT'):
            raise ValueError(f'{name}: expected a nonempty A/C/G/T sequence')
    return records


def parse_predictions(path, name, seq):
    forward = {'donor': [], 'acceptor': []}
    reverse = 0
    seen = set()
    for line_no, line in enumerate(path.read_text().splitlines(), 1):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 5:
            raise ValueError(f'{path}:{line_no}: unexpected prediction format: {line}')
        start, end = map(int, fields[:2])
        score, confidence, kind = fields[2:]
        kind = kind.lower()
        if kind not in forward or not math.isfinite(float(score)):
            raise ValueError(f'{path}:{line_no}: invalid type or score')
        if abs(start-end) != 1 or min(start,end) < 1 or max(start,end) > len(seq):
            raise ValueError(f'{path}:{line_no}: invalid coordinates')
        key = (kind, start, end)
        if key in seen:
            raise ValueError(f'{path}:{line_no}: duplicate prediction')
        seen.add(key)
        if start > end:
            reverse += 1
            continue
        motif = seq[start-1:end]
        expected = 'GT' if kind == 'donor' else 'AG'
        if motif != expected:
            raise ValueError(f'{name}: {kind} {start}-{end}: expected {expected}, found {motif}')
        forward[kind].append((name, start, score))
    return forward, reverse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, help='Process only the first N sequences for a pilot')
    args = parser.parse_args()
    if args.limit is not None and args.limit < 1:
        parser.error('--limit must be positive')
    root = Path.cwd()
    fasta = root / 'BC_GFP.fasta'
    binary = root / 'sources/genesplicer'
    model = root / 'human'
    if not binary.is_file() or not model.is_dir():
        raise FileNotFoundError('Run from GeneSplicer_SOLVED containing sources/genesplicer and human/')
    records = read_fasta(fasta)
    reference_count = len(records)
    if args.limit is not None:
        records = dict(list(records.items())[:args.limit])
    summary_path = root / 'GeneSplicer_run_summary.json'
    if summary_path.exists():
        summary_path.unlink()
    for directory in ['split_fastas', 'predictions', 'logs']:
        (root / directory).mkdir(exist_ok=True)
    all_scores = {'donor': [], 'acceptor': []}
    validation = []
    for i, (name, seq) in enumerate(records.items(), 1):
        input_path = root / 'split_fastas' / f'{name}.fa'
        output_path = root / 'predictions' / f'{name}.txt'
        temporary_output = output_path.with_suffix('.txt.tmp')
        input_path.write_bytes(f'>{name}\r\n{seq}\r\n'.encode('ascii'))
        # An empty prediction file is valid if the tool finds no sites.
        if temporary_output.exists():
            temporary_output.unlink()
        result = subprocess.run(
            ['./sources/genesplicer', str(input_path.relative_to(root)), 'human',
             '-a', '0', '-d', '0', '-f', str(temporary_output.relative_to(root))],
            cwd=str(root),
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        (root / 'logs' / f'{name}.log').write_text(result.stdout)
        if result.returncode != 0:
            raise RuntimeError(f'{name}: GeneSplicer failed; see logs/{name}.log')
        processed = re.findall(r'Done\s+(\d+)\s*bp', result.stdout, flags=re.I)
        if len(processed) != 1 or int(processed[0]) != len(seq):
            raise ValueError(f'{name}: processed length does not match {len(seq)}; see log')
        if not temporary_output.is_file():
            raise FileNotFoundError(f'{name}: GeneSplicer did not create a prediction file')
        forward, reverse = parse_predictions(temporary_output, name, seq)
        temporary_output.replace(output_path)
        for kind in all_scores:
            all_scores[kind].extend(forward[kind])
        validation.append([name, len(seq), int(processed[0]), len(forward['donor']),
                           len(forward['acceptor']), reverse])
        print(f'[{i}/{len(records)}] {name}: length={len(seq)} OK; '
              f'donors={len(forward["donor"])}; acceptors={len(forward["acceptor"])}', flush=True)
    for kind, filename in [('donor','Donor_scores_GFP.txt'), ('acceptor','Acceptor_scores_GFP.txt')]:
        with (root / filename).open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['BC','Start','Score'])
            writer.writerows(all_scores[kind])
    with (root / 'GeneSplicer_validation.tsv').open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(['Sequence_ID','Expected_length','Processed_length',
                         'Forward_donors','Forward_acceptors','Reverse_predictions_excluded'])
        writer.writerows(validation)
    summary = {
        'Status': 'complete',
        'Sequences': len(records),
        'Reference_sequences': reference_count,
        'Full_reference_processed': len(records) == reference_count,
        'FASTA_sha256': hashlib.sha256(fasta.read_bytes()).hexdigest(),
        'Executable_sha256': hashlib.sha256(binary.read_bytes()).hexdigest(),
        'Script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'Thresholds': {'donor': 0, 'acceptor': 0}, 'Total_reference_bases': sum(map(len,records.values())),
        'FASTA_format': 'single sequence line; CRLF line endings',
        'All_processed_lengths_match': True,
        'Forward_donor_predictions': len(all_scores['donor']),
        'Forward_acceptor_predictions': len(all_scores['acceptor']),
        'All_forward_donors_GT': True, 'All_forward_acceptors_AG': True,
        'Reverse_predictions_excluded': sum(row[5] for row in validation),
        'Score_file_coordinates': 'raw 1-based Start of dinucleotide',
        'Final_merge_coordinates': {'Donor': 'Start', 'Acceptor': 'Start + 1 (End)'},
        'Experimental_merge_performed': False,
    }
    (root / 'GeneSplicer_run_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__ == '__main__':
    main()
