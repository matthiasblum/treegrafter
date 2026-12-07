"""Compare treegrafter's TSV output with InterProScan 6's JSON Lines output.

    python scripts/compare_interproscan.py treegrafter.tsv interproscan.jsonl

Prints the differences, and fails if there are any. Scores and E-values are compared as HMMER
prints them. The PAINT annotations are not compared.
"""

import argparse
import csv
import json
import sys


def score(value) -> str:
    return f"{float(value):.1f}"


def evalue(value) -> str:
    # InterProScan has 0 for the E-values under about 1.5e-300
    return "0" if float(value) < 1.5e-300 else f"{float(value):.2g}"


def read_treegrafter(path: str) -> dict:
    results = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            for field in ("score", "domain_score"):
                row[field] = score(row[field])
            for field in ("evalue", "domain_evalue"):
                row[field] = evalue(row[field])
            results[row["query_id"]] = row
    return results


def read_interproscan(path: str) -> dict:
    results = {}
    with open(path) as fh:
        for line in fh:
            for protein in json.loads(line)["results"]:
                for match in protein["matches"]:
                    (location,) = match["locations"]
                    result = {
                        "family": match["signature"]["accession"],
                        "node_id": match["ancestralNode"] or "-",
                        "score": score(match["score"]),
                        "evalue": evalue(match["evalue"]),
                        "domain_score": score(location["score"]),
                        "domain_evalue": evalue(location["evalue"]),
                        "hmm_start": str(location["hmmStart"]),
                        "hmm_end": str(location["hmmEnd"]),
                        "hmm_length": str(location["hmmLength"]),
                        "ali_start": str(location["start"]),
                        "ali_end": str(location["end"]),
                        "env_start": str(location["envelopeStart"]),
                        "env_end": str(location["envelopeEnd"]),
                    }
                    for xref in protein["xref"]:
                        results[xref["id"]] = result
    return results


def close(field: str, a: str, b: str) -> bool:
    if field in ("family", "node_id"):
        return a == b
    a, b = float(a), float(b)
    if field.endswith("evalue"):
        return max(a, b) <= 2 * min(a, b)
    return abs(a - b) <= 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("treegrafter", help="TSV output of treegrafter")
    parser.add_argument("interproscan", help="JSON Lines output of InterProScan 6")
    parser.add_argument(
        "--approximate",
        action="store_true",
        help="accept scores that differ by up to 1 bit, E-values by a factor of 2, and "
        "coordinates by 1 residue (the family and the node must be the same)",
    )
    args = parser.parse_args()
    ours = read_treegrafter(args.treegrafter)
    theirs = read_interproscan(args.interproscan)

    different = 0
    for name in sorted(ours.keys() | theirs.keys()):
        if name not in theirs:
            differences = ["only matched by treegrafter"]
        elif name not in ours:
            differences = ["only matched by InterProScan"]
        else:
            differences = [
                f"{field}: treegrafter {ours[name][field]}, InterProScan {value}"
                for field, value in theirs[name].items()
                if ours[name][field] != value
                and not (args.approximate and close(field, ours[name][field], value))
            ]
        different += bool(differences)
        for difference in differences:
            print(f"{name}: {difference}")
    print(f"{len(ours)} sequences matched by treegrafter, {len(theirs)} by InterProScan")
    print(f"{different} with differences")
    return 1 if different or not theirs else 0


if __name__ == "__main__":
    sys.exit(main())
