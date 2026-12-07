"""Print randomly selected sequences of a FASTA file, plain or gzipped.

    python scripts/sample_fasta.py uniref50.fasta.gz > sample.fasta
    python scripts/sample_fasta.py -n 1000 --seed 1 uniref50.fasta.gz > sample.fasta

The file is read twice, to count its sequences, then to print the selected ones as they are in the
file and in its order, so it is never held in memory.
"""

import argparse
import gzip
import random
import sys


def open_fasta(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("fasta", help="FASTA file, plain or gzipped (.gz)")
    parser.add_argument(
        "-n", "--number", type=int, default=10_000, help="number of sequences (default: 10000)"
    )
    parser.add_argument("--seed", type=int, help="seed, to select the same sequences again")
    args = parser.parse_args()

    with open_fasta(args.fasta) as fh:
        total = sum(line.startswith(">") for line in fh)

    selected = set(random.Random(args.seed).sample(range(total), min(args.number, total)))

    index = -1
    keep = False
    with open_fasta(args.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                index += 1
                keep = index in selected

            if keep:
                print(line, end="")

    print(f"{len(selected)} of {total} sequences selected", file=sys.stderr)


if __name__ == "__main__":
    main()
