#!/usr/bin/env python3

"""
Extract selected sequences from a multi-FASTA file.

Sequence names are read from a text file containing one sequence ID per line.
Matching is exact and is performed against the FASTA record ID (the first
whitespace-delimited field in each FASTA header).

Example:
    python extractSeqFromMultiFASTA.py --fasta input_alleles.fasta \
    --names alleles_to_include.txt --output extracted_sequences.fasta

Copyright (C) 2026 Yu Wan (wanyuac@126.com, https://github.com/wanyuac)
Licensed under the GNU General Public Licence version 3 (GPLv3) <https://www.gnu.org/licenses/>
First edition: 5 December 2026; the latest edition: 5 December 2026
"""

import sys
from Bio import SeqIO
from argparse import ArgumentParser


def parse_arguments():
    """Parse command-line arguments."""
    parser = ArgumentParser(description="Extract sequences from a multi-FASTA file by matching sequence IDs against a one-name-per-line text file.")
    parser.add_argument("--fasta", "-f", required=True, help="Input multi-FASTA file.")
    parser.add_argument("--names", "-n", required=True, help="Text file containing one sequence ID per line.")
    parser.add_argument("--output", "-o", default="output.fasta", help="Output FASTA file (default: output.fasta).")
    return parser.parse_args()


def read_sequence_names(names_file):
    """Read sequence names from a one-name-per-line file."""
    with open(names_file, "r") as l:
        seq_names = l.read().splitlines()
    seq_names = [seq_name.strip() for seq_name in seq_names if seq_name.strip()]  # Remove empty lines
    return set(seq_names)


def extract_sequences(fasta_file, names, output_file):
    """Write FASTA records whose IDs occur in names and return match data."""
    extracted_count = 0
    with open(fasta_file, "r") as input_fasta:
        with open(output_file, "w") as output_fasta:
            for record in SeqIO.parse(input_fasta, "fasta"):
                if record.id in names:
                    SeqIO.write(record, output_fasta, "fasta")
                    extracted_count += 1
    return extracted_count


def main():
    """Run the sequence extraction utility."""
    args = parse_arguments()
    extracted_count = extract_sequences(args.fasta, read_sequence_names(args.names), args.output)
    print(f"Extracted {extracted_count} sequence(s) to {args.output}.", file=sys.stderr)


if __name__ == "__main__":
    main()
