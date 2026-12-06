#!/usr/bin/env python3

"""
Extract sequences from a multi-FASTA file in the order specified by a name list.

Sequence names are read from a text file containing one sequence ID per line.
Matching is exact and is performed against the FASTA record ID (the first
whitespace-delimited field in each FASTA header).

Example:
    python extract_seq_from_multiFASTA_in_order.py --fasta input_alleles.fasta \
        --names alleles_to_include.txt --output extracted_sequences.fasta

Copyright (C) 2026 Yu Wan (wanyuac@126.com, https://github.com/wanyuac)
Licensed under the GNU General Public Licence version 3 (GPLv3) <https://www.gnu.org/licenses/>
First edition: 6 December 2026; the latest edition: 6 December 2026
"""

import sys
from argparse import ArgumentParser

from Bio import SeqIO


def parse_arguments():
    """Parse command-line arguments."""
    parser = ArgumentParser(description="Extract sequences from a multi-FASTA file in the order of a one-name-per-line text file.")
    parser.add_argument("--fasta", "-f", required=True, help="Input multi-FASTA file.")
    parser.add_argument("--names", "-n", required=True, help="Text file containing one sequence ID per line.")
    parser.add_argument("--output", "-o", default="output.fasta", help="Output FASTA file (default: output.fasta).")
    return parser.parse_args()


def read_sequence_names(names_file):
    """Read non-empty sequence names from a one-name-per-line file."""
    with open(names_file, "r") as l:
        seq_names = l.read().splitlines()
    seq_names = [seq_name.strip() for seq_name in seq_names if seq_name.strip()]
    return seq_names


def read_sequences(fasta_file):
    """Read all FASTA records into a dictionary keyed by sequence ID."""
    with open(fasta_file, "r") as input_fasta:
        sequences = SeqIO.to_dict(SeqIO.parse(input_fasta, "fasta"))
    return sequences


def extract_sequences(sequences, names, output_file):
    """Write records from sequences in the order specified by names."""
    extracted_count = 0
    with open(output_file, "w") as output_fasta:
        for name in names:
            if name not in sequences:
                print(f"Error: sequence ID {name} was not found in the input FASTA file.", file=sys.stderr)
                continue
            SeqIO.write(sequences[name], output_fasta, "fasta")
            extracted_count += 1
    return extracted_count


def main():
    """Run the sequence extraction utility."""
    args = parse_arguments()
    names = read_sequence_names(args.names)
    sequences = read_sequences(args.fasta)
    extracted_count = extract_sequences(sequences, names, args.output)
    print(f"Extracted {extracted_count} sequence(s) to {args.output}.", file=sys.stderr)
    return

if __name__ == "__main__":
    main()
