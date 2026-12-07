"""Press the PANTHER family HMMs.

python -m treegrafter.press famhmm/binHmm
"""

import argparse
import sys

import pyhmmer
from pyhmmer.plan7 import HMMFile


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m treegrafter.press", description=__doc__.split("\n\n")[0]
    )
    parser.add_argument("hmm", help="text HMM file, e.g. famhmm/binHmm")
    args = parser.parse_args(argv)
    with open(args.hmm, "rb") as fh, HMMFile(fh) as hmms:
        count = pyhmmer.hmmer.hmmpress(hmms, args.hmm)
    print(f"{count} HMMs pressed", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
