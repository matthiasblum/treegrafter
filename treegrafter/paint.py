"""PANTHER's PAINT annotations file, e.g. ``PAINT_TreeGrafter_Annotations_TOTAL.txt.gz``.

Each line annotates a node of a family tree::

    PTHR10000:AN1<TAB>PTHR10000:SF8  GO:0000287;GO:0005829;  PC00195;<TAB>PTN004118867
"""

import gzip
import itertools
import re
from collections import defaultdict
from functools import lru_cache


def parse_line(line: str) -> tuple[str, str, list]:
    """The family, the node and ``[subfamily, go_terms, protein_class, graft_point]`` of a line.

    ``go_terms`` are comma-separated, and missing values are None. Of several protein classes,
    the last is kept, as in InterProScan.
    """
    try:
        family_node, annotations, graft_point = line.rstrip("\r\n").split("\t")
        family, node = family_node.split(":")
    except ValueError:
        raise ValueError(f"not a PAINT annotation line: {line[:80]!r}") from None
    subfamily = protein_class = None
    go_terms = []
    for token in re.split(r"\s+|;", annotations):
        if re.fullmatch(r"PTHR\d+:SF\d+", token):
            subfamily = token
        elif re.fullmatch(r"GO:\d{7}", token):
            go_terms.append(token)
        elif re.fullmatch(r"PC\d{5}", token):
            protein_class = token
    return (
        family,
        node,
        [subfamily, ",".join(go_terms) or None, protein_class, graft_point or None],
    )


def read(path) -> dict[str, str]:
    blocks = defaultdict(list)
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt") as fh:
        lines = (line for line in fh if line.strip())
        first = next(lines, "")
        parse_line(first)  # fail early on a file in another format
        # families are mostly, but not always, contiguous
        for family, group in itertools.groupby(
            itertools.chain([first], lines), key=lambda line: line.split(":", 1)[0]
        ):
            blocks[family].append("".join(group))
    return {family: "".join(parts) for family, parts in blocks.items()}


@lru_cache(maxsize=256)
def parse_family(lines: str) -> dict[str, list]:
    """``{node: [subfamily, go_terms, protein_class, graft_point]}`` from a family's lines."""
    return {node: entry for _, node, entry in map(parse_line, lines.splitlines())}
