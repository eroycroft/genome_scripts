
#!/usr/bin/env python3

"""
Calculate GC content and CpG statistics across a genome assembly using
fixed-size, non-overlapping windows.

The script accepts a FASTA file containing one or more sequences and
calculates nucleotide counts (A, C, G, T and N), GC content, CpG
dinucleotide counts, CpG frequency per Mb, and CpG observed/expected
ratios for each window. It also reports summary statistics for the
assembly.

Usage:
    python genome_gc_cpg_windows.py -i genome.fasta
    python genome_gc_cpg_windows.py -i genome.fasta -o results -w 500000

Run with --help for a full list of options.

"""

import argparse
import csv
from pathlib import Path


def read_fasta(path):
    """Read a FASTA file"""

    name = None
    sequence = []

    with open(path) as fasta:

        for line in fasta:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if name is not None:
                    yield name, "".join(sequence).upper()

                name = line[1:].split()[0]
                sequence = []

            else:
                sequence.append(line)

        if name is not None:
            yield name, "".join(sequence).upper()


#calc statistics#

def calculate_stats(sequence):

    A = sequence.count("A")
    C = sequence.count("C")
    G = sequence.count("G")
    T = sequence.count("T")
    N = sequence.count("N")

    window_bp = len(sequence)
    valid = A + C + G + T

    # GC content, excluding Ns
    GC_percent = (
        100 * (G + C) / valid
        if valid > 0 else None
    )

    # CpG count
    CpG_count = sequence.count("CG")

    # CpG observed/expected
    CpG_OE = (
        CpG_count * valid / (C * G)
        if C > 0 and G > 0 and valid > 0
        else None
    )

    # CpG count per Mb
    CpG_per_Mb = (
        CpG_count / (window_bp / 1_000_000)
        if window_bp > 0 else None
    )

    return {
        "Window_bp": window_bp,
        "A": A,
        "C": C,
        "G": G,
        "T": T,
        "N": N,
        "GC_percent": (
            round(GC_percent, 6)
            if GC_percent is not None else "NA"
        ),
        "CpG_count": CpG_count,
        "CpG_per_Mb": round(CpG_per_Mb, 6),
        "CpG_OE": (
            round(CpG_OE, 6)
            if CpG_OE is not None else "NA"
        )
    }


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Calculate GC content and CpG statistics "
            "in fixed-size windows across a genome FASTA."
        )
    )

    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input genome FASTA file."
    )

    parser.add_argument(
        "-o", "--output-dir",
        default=".",
        help="Output directory (default: current directory)."
    )

    parser.add_argument(
        "-w", "--window-size",
        type=int,
        default=1_000_000,
        help="Window size in bp (default: 1000000)."
    )

    args = parser.parse_args()

    fasta = Path(args.input)
    output_dir = Path(args.output_dir)
    window_size = args.window_size

    if not fasta.is_file():
        parser.error(f"Input FASTA not found: {fasta}")

    if window_size <= 0:
        parser.error("Window size must be greater than zero.")

    output_dir.mkdir(parents=True, exist_ok=True)

    output_file = (
        output_dir /
        f"{fasta.stem}_GC_CpG_{window_size}bp.tsv"
    )

    fields = [
        "Chr",
        "Start",
        "End",
        "Window_bp",
        "A",
        "C",
        "G",
        "T",
        "N",
        "GC_percent",
        "CpG_count",
        "CpG_per_Mb",
        "CpG_OE"
    ]

    total_windows = 0
    total_sequences = 0
    total_bp = 0
    total_N = 0

    with open(output_file, "w", newline="") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()

        for chrom, sequence in read_fasta(fasta):

            total_sequences += 1
            sequence_length = len(sequence)
            total_bp += sequence_length
            total_N += sequence.count("N")

            print(
                f"Processing {chrom}: "
                f"{sequence_length:,} bp"
            )

            for start in range(0, sequence_length, window_size):

                end = min(start + window_size, sequence_length)
                window = sequence[start:end]

                stats = calculate_stats(window)

                writer.writerow({
                    "Chr": chrom,
                    "Start": start + 1,
                    "End": end,
                    **stats
                })

                total_windows += 1

#summarise#

    print("\n======================================")
    print("GENOME GC AND CpG WINDOW ANALYSIS")
    print("======================================")

    print(f"Input FASTA: {fasta}")
    print(f"Sequences: {total_sequences:,}")
    print(f"Total length: {total_bp:,} bp")
    print(f"Ns: {total_N:,} ({100 * total_N / total_bp:.3f}%)")
    print(f"Window size: {window_size:,} bp")
    print(f"Windows generated: {total_windows:,}")
    print(f"Output: {output_file}")
    print("\nAnalysis complete.")


if __name__ == "__main__":
    main()
