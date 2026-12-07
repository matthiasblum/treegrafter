"""Convert PANTHER's PAINT file into InterProScan's format, one JSON file per family.

python -m treegrafter.prepare PAINT_TreeGrafter_Annotations_TOTAL.txt.gz PAINT_Annotations
"""

import argparse
import json
import sys
from pathlib import Path

from . import paint


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m treegrafter.prepare", description=__doc__.split("\n\n")[0]
    )
    parser.add_argument(
        "paint", help="PAINT file, e.g. PAINT_TreeGrafter_Annotations_TOTAL.txt.gz"
    )
    parser.add_argument("outdir", help="output directory, e.g. PAINT_Annotations")
    args = parser.parse_args(argv)

    families = paint.read(args.paint)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for family, lines in families.items():
        with open(outdir / f"{family}.json", "w") as fh:
            json.dump(paint.parse_family(lines), fh)
    print(f"{len(families)} families written to {outdir}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
