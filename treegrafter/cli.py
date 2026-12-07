import argparse
import contextlib
import json
import logging
import sys
from dataclasses import asdict, fields

from . import __version__
from .core import Result, TreeGrafter
from .search import DEFAULT_E, DEFAULT_Z


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="treegrafter",
        description="Assign proteins to PANTHER families and subfamilies.",
    )
    parser.add_argument(
        "--version", action="version", version=f"%(prog)s {__version__}"
    )
    parser.add_argument("--hmm", required=True, help="family HMMs, e.g. famhmm/binHmm")
    parser.add_argument(
        "--msf", required=True, help="family trees and alignments, e.g. Tree_MSF"
    )
    parser.add_argument(
        "--annotations",
        help="PAINT annotations, e.g. PAINT_TreeGrafter_Annotations_TOTAL.txt.gz",
    )
    parser.add_argument("-i", "--input", required=True, help="protein FASTA file")
    parser.add_argument(
        "-o", "--output", default="-", help="output file (default: stdout)"
    )
    parser.add_argument("-f", "--format", choices=("tsv", "jsonl"), default="tsv")
    parser.add_argument(
        "-t", "--threads", type=int, default=0, help="default: all cores"
    )
    search = parser.add_argument_group(
        "family search",
        "hmmsearch's options",
    )
    search.add_argument("-Z", type=float, default=DEFAULT_Z, help="database size")
    search.add_argument("-E", type=float, default=DEFAULT_E, help="reporting E-value")
    search.add_argument("--domE", type=float, help="domain reporting E-value")
    search.add_argument("--incE", type=float, help="inclusion E-value")
    search.add_argument("--incdomE", type=float, help="domain inclusion E-value")
    search.add_argument(
        "--domZ",
        type=float,
        help="domain search space (with 1, each sequence gets the result it would get if "
        "searched alone)",
    )
    search.add_argument(
        "--max-evalue",
        type=float,
        help="drop sequences whose best family has a full-sequence E-value over this",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(format="%(levelname)s: %(message)s")

    try:
        grafter = TreeGrafter(
            args.hmm,
            args.msf,
            args.annotations,
            threads=args.threads,
            Z=args.Z,
            E=args.E,
            domE=args.domE,
            incE=args.incE,
            incdomE=args.incdomE,
            domZ=args.domZ,
            max_evalue=args.max_evalue,
        )
        stdout = contextlib.nullcontext(sys.stdout)
        # opened before the search, to fail early if it cannot be written
        with open(args.output, "w") if args.output != "-" else stdout as out:
            _write(grafter.run(args.input), args.format, out)
    except (OSError, ValueError, EOFError) as exc:
        print(f"treegrafter: error: {exc}", file=sys.stderr)
        return 2
    return 0


def _write(results: list[Result], format: str, out) -> None:
    if format == "jsonl":
        for r in results:
            out.write(json.dumps(asdict(r)) + "\n")
    else:
        columns = [f.name for f in fields(Result)]
        out.write("\t".join(columns) + "\n")
        for r in results:
            out.write("\t".join(_tsv(getattr(r, c)) for c in columns) + "\n")


def _tsv(value) -> str:
    if isinstance(value, tuple):
        value = ",".join(value)
    return "-" if value in (None, "") else str(value)


if __name__ == "__main__":
    sys.exit(main())
