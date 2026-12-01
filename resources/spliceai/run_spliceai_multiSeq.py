import argparse
import csv
from keras.models import load_model
from pkg_resources import resource_filename
from spliceai.utils import one_hot_encode
import numpy as np

# Set up argument parser
parser = argparse.ArgumentParser(description='Predict splice sites for given DNA sequences in a tab-separated file.')
parser.add_argument('input_file', type=str, help='The file containing DNA sequences to analyze (tab-separated, ID in first column, sequence in second column).')
parser.add_argument('output_file', type=str, help='The file to write the output to.')
args = parser.parse_args()

# Read the input sequences from the tab-separated file
sequences = []
with open(args.input_file, 'r') as file:
    reader = csv.reader(file, delimiter='\t')
    for row in reader:
        if len(row) == 2:
            sequence_id, sequence = row
            sequences.append((sequence_id, sequence))

if not sequences:
    raise ValueError('The input file must contain at least one sequence with an identifier.')

context = 10000
paths = ('models/spliceai{}.h5'.format(x) for x in range(1, 6))
models = [load_model(resource_filename('spliceai', x)) for x in paths]

def predict_splice_sites(input_sequence):
    x = one_hot_encode('N'*(context//2) + input_sequence + 'N'*(context//2))[None, :]
    y = np.mean([models[m].predict(x) for m in range(5)], axis=0)
    acceptor_prob = y[0, :, 1]
    donor_prob = y[0, :, 2]
    return acceptor_prob, donor_prob

# Open the output file for writing
with open(args.output_file, 'w') as outfile:
    # Write header
    outfile.write("Sequence_ID\tPosition\tNucleotide\tAcceptor_Probability\tDonor_Probability\n")
    
    # Predict and write results for each sequence
    for sequence_id, input_sequence in sequences:
        acceptor_prob, donor_prob = predict_splice_sites(input_sequence)
        for i, (acc_prob, don_prob) in enumerate(zip(acceptor_prob, donor_prob)):
            if i < len(input_sequence):
                nucleotide = input_sequence[i]
                # Print positions starting from 1
                outfile.write(f"{sequence_id}\t{i + 1}\t{nucleotide}\t{acc_prob}\t{don_prob}\n")

