#!/usr/bin/env python3
"""
Calculate GC content in percentage and length for every record in input FASTA files. This script
is an enhancement of gc.py by allowing the process of multiple input files. Nontheless, this
script strictly counts G and C and does not consider ambiguous bases such as N, S, W, etc.

Example command:
    python3 GC_content.py --input Data/*.fasta --output GC_contents.tsv

Copyright (C) 2026 Yu Wan <wanyuac@gmail.com>
Licensed under the GNU General Public Licence version 3 (GPLv3) <https://www.gnu.org/licenses/>.
Creation: 18 Dec 2026; the latest update: 18 Dec 2026.
"""

import csv
from Bio import SeqIO
from pathlib import Path
from argparse import ArgumentParser


def parse_arguments():
    parser = ArgumentParser(description="Calculate GC percentage and sequence length for each record in one or more FASTA files.")
    parser.add_argument("--input", "-i", nargs="+", required=True, metavar="FASTA", help="Input FASTA files; shell wildcards such as Data/*.fasta are supported.")
    parser.add_argument("--output", "-o", required=False, default="sequence_summary.tsv", metavar="TSV", help="Output four-column tab-delimited file.")
    return parser.parse_args()


def calculate_gc_content(sequence):
    sequence = str(sequence).upper()
    length = len(sequence)
    gc_percent = 100 * (sequence.count("G") + sequence.count("C")) / length if length else 0.0
    return gc_percent, length


def main():
    args = parse_arguments()
    with open(args.output, "w", newline="", encoding="utf-8") as output_handle:
        writer = csv.writer(output_handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Sequence", "GC_percent", "Length", "Filename"])
        for input_file in args.input:
            with open(input_file, "r", encoding="utf-8") as input_handle:
                for record in SeqIO.parse(input_handle, "fasta"):
                    gc_percent, length = calculate_gc_content(record.seq)
                    writer.writerow([record.id, f"{gc_percent:.2f}", length, Path(input_file).name])


if __name__ == "__main__":
    main()
