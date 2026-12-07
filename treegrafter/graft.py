"""Graft a sequence onto its PANTHER family tree, as InterProScan's ``treegrafter.py``.

The sequence's domain alignment becomes a row of the family's reference alignment, which is placed
on the bifurcated family tree with ``epa-ng -G 0.05 -m WAG``; the placement is then mapped to a
node of the PANTHER tree.
"""

import io
import logging
import re
from functools import lru_cache
from pathlib import Path

import pyepang
from Bio import Phylo
from Bio.Phylo.NewickIO import NewickError

from .search import Match

log = logging.getLogger(__name__)

# U (selenocysteine) and O (pyrrolysine) become X. EPA-ng also rejects J and *
_TRANSLATE = str.maketrans({"U": "X", "O": "X", "J": "X", "*": "X", "~": "-"})


def aligned_query(match: Match, width: int) -> str:
    """The matched sequence as a row of the family's reference alignment.

    The alignment's columns are the HMM's match states: ``hmm_start - 1`` gaps, the residue (or
    gap) aligned to each match state, leaving out insertions ('.' in the HMM line), then gaps up
    to ``width``.
    """
    pairs = zip(match.hmm_sequence, match.target_sequence, strict=True)
    residues = "".join(target for hmm, target in pairs if hmm != ".")
    row = ("-" * (match.hmm_start - 1) + residues).upper().translate(_TRANSLATE)
    if len(row) > width:
        raise ValueError(
            f"aligned query ({len(row)} columns) longer than the alignment ({width})"
        )
    return row.ljust(width, "-")


@lru_cache(maxsize=32)
def _family(msf_dir: Path, family: str):
    """The reference alignment and the PANTHER tree of a family (None if they cannot be used)."""
    try:
        alignment = pyepang.read_fasta(msf_dir / f"{family}.AN.fasta")
        tree = Phylo.read(msf_dir / f"{family}.newick", "newick")
        tips = Phylo.read(
            msf_dir / f"{family}.bifurcate.newick", "newick"
        ).get_terminals()
    except (OSError, ValueError, NewickError) as exc:
        log.warning("%s: cannot graft: %s", family, exc)
        return None

    missing = {tip.name for tip in tips} - {name for name, _ in alignment}
    if missing:
        log.warning(
            "%s: cannot graft: %d tree tips are not in the alignment",
            family,
            len(missing),
        )
        return None

    return alignment, tree


@lru_cache(maxsize=32)
def _read_jplace_tree(newick: str):
    """A jplace tree and its clades by edge number."""
    # Bio.Phylo does not read EPA-ng's edge numbers ("AN6:0.69{0}"), but reads them as comments
    tree = Phylo.read(io.StringIO(re.sub(r"\{(\d+)\}", r"[\1]", newick)), "newick")
    return tree, {
        int(clade.comment): clade for clade in tree.find_clades() if clade.comment
    }


def node_id(jplace_tree: str, tree, placements) -> str:
    """The node of the PANTHER tree for the placements of a query, as InterProScan's
    ``treegrafter.py``: the common ancestor of the placement edges in the (bifurcated) jplace
    tree, then the common ancestor of its leaves in the PANTHER tree."""
    jplace_tree, edges = _read_jplace_tree(jplace_tree)
    ancestor = jplace_tree.common_ancestor([edges[p.edge_num] for p in placements])
    return tree.common_ancestor([leaf.name for leaf in ancestor.get_terminals()]).name


def graft(msf_dir: Path, match: Match, threads: int = 0) -> str | None:
    """The AN node of the family tree the sequence is grafted to (None if it cannot be).

    Raises ValueError if this sequence cannot be placed.
    """
    data = _family(msf_dir, match.family)
    if data is None:
        return None
    alignment, tree = data
    query = [("query", aligned_query(match, len(alignment[0][1])))]
    # the reference masked with the query's gaps, as when epa-ng places this query alone
    reference = pyepang.Reference(
        msf_dir / f"{match.family}.bifurcate.newick", alignment, "WAG", mask_with=query
    )
    result = reference.place(
        query, heuristic="fixed", heuristic_threshold=0.05, threads=threads
    )
    return node_id(result.tree, tree, result[0].placements)
