import json
import logging
import os
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from pyhmmer.easel import Alphabet, DigitalSequenceBlock, SequenceFile, TextSequence
from pyhmmer.plan7 import HMMFile

from . import paint
from .graft import graft
from .search import DEFAULT_E, DEFAULT_Z, Match, best_domains

log = logging.getLogger(__name__)

AMINO = Alphabet.amino()


@dataclass(frozen=True)
class Result:
    """TreeGrafter's result for one sequence."""

    query_id: str
    panther_id: str  # the subfamily, or the family if the sequence has no subfamily
    family: str  # e.g. PTHR10000
    subfamily: str | None  # e.g. PTHR10000:SF8
    node_id: (
        str | None
    )  # node of the family tree (e.g. AN12); None if it could not be grafted
    score: float  # full-sequence bit score
    evalue: float  # full-sequence E-value
    domain_score: float  # best included domain's bit score
    domain_evalue: float  # its independent E-value
    hmm_start: int
    hmm_end: int
    hmm_length: int
    ali_start: int
    ali_end: int
    env_start: int
    env_end: int
    graft_point: str | None  # persistent id of the node, e.g. PTN000000084
    go_terms: tuple[str, ...]
    protein_class: str | None  # e.g. PC00121


class TreeGrafter:
    """Assign proteins to PANTHER families and graft them onto the family trees.

    Args:
        hmm: the family HMMs, e.g. ``famhmm/binHmm``. Pressed HMMs (``binHmm.h3m`` etc., see
            ``python -m treegrafter.press``) are read in about a second, the text in about 30 s.
        msf_dir: the family trees and alignments, e.g. ``Tree_MSF``.
        annotations: the PAINT annotations: PANTHER's file, plain or gzipped (e.g.
            ``PAINT_TreeGrafter_Annotations_TOTAL.txt.gz``), or InterPro's directory with one
            ``{family}.json`` file per family (e.g. ``PAINT_Annotations``). Without them,
            results have no subfamily, GO terms, protein class or graft point.
        threads: threads for hmmsearch and EPA-ng (0: all cores).
        Z, E, domE, incE, incdomE, domZ, max_evalue: options of the family search (see
            :func:`treegrafter.search.best_domains`). ``None`` is pyhmmer's default. With
            ``domZ=1``, each sequence gets the result it would get if searched alone.
    """

    def __init__(
        self,
        hmm: str | os.PathLike,
        msf_dir: str | os.PathLike,
        annotations: str | os.PathLike | None = None,
        *,
        threads: int = 0,
        Z: float | None = DEFAULT_Z,
        E: float | None = DEFAULT_E,
        domE: float | None = None,
        incE: float | None = None,
        incdomE: float | None = None,
        domZ: float | None = None,
        max_evalue: float | None = None,
    ) -> None:
        self.hmm = Path(hmm)
        self.msf_dir = Path(msf_dir)
        self.annotations = None if annotations is None else Path(annotations)
        if not self.msf_dir.is_dir():
            raise FileNotFoundError(f"Tree_MSF directory not found: {msf_dir}")
        if self.annotations is not None and not self.annotations.exists():
            raise FileNotFoundError(f"PAINT annotations not found: {annotations}")
        if threads < 0:
            raise ValueError(f"threads must be 0 or more: {threads}")
        with HMMFile(self.hmm) as fh:
            self.pressed = fh.is_pressed()
        self._paint = None  # PANTHER's PAINT file, by family
        if self.annotations is not None:
            if not self.annotations.is_dir():
                self._paint = paint.read(self.annotations)
            elif not any(self.annotations.glob("PTHR*.json")):
                raise FileNotFoundError(f"no PAINT annotations in {annotations}")
        self.threads = threads
        self.options = dict(
            Z=Z,
            E=E,
            domE=domE,
            incE=incE,
            incdomE=incdomE,
            domZ=domZ,
            max_evalue=max_evalue,
        )

    def run(self, sequences) -> list[Result]:
        """The results of the sequences that match a family, in input order.

        ``sequences`` is a FASTA file, or ``(name, sequence)`` pairs.
        """
        if isinstance(sequences, (str, os.PathLike)):
            path = Path(sequences)
            if path.is_file() and path.stat().st_size == 0:
                return []  # pyhmmer does not read empty files
            with SequenceFile(sequences, digital=True, alphabet=AMINO) as fh:
                block = fh.read_block()
        else:
            block = DigitalSequenceBlock(
                AMINO,
                [
                    TextSequence(name=n, sequence=s).digitize(AMINO)
                    for n, s in sequences
                ],
            )
        if not block:
            return []
        # search the sequences under their index, so that duplicate names stay apart
        names = [seq.name for seq in block]
        for i, seq in enumerate(block):
            seq.name = str(i)
        matches = {int(i): match for i, match in self._search(block).items()}
        # graft family by family, so that each family's files are read once
        by_family = sorted(matches, key=lambda i: matches[i].family)
        results = {i: self._result(names[i], matches[i]) for i in by_family}
        return [results[i] for i in sorted(results)]

    def scan(self, sequence: str, name: str = "query") -> Result | None:
        """The result of one protein sequence (None if it matches no family). It is the same
        as :meth:`run`'s with ``domZ=1``. Each call reads the HMMs, so press them first."""
        if not sequence:
            raise ValueError("empty sequence")
        results = self.run([(name, sequence)])
        return results[0] if results else None

    def _search(self, block: DigitalSequenceBlock) -> dict[str, Match]:
        with HMMFile(self.hmm) as fh:
            if not self.pressed:
                return best_domains(fh, block, cpus=self.threads, **self.options)
            with fh.optimized_profiles() as profiles:
                return best_domains(profiles, block, cpus=self.threads, **self.options)

    def _result(self, query_id: str, match: Match) -> Result:
        family = match.family
        try:
            node = graft(self.msf_dir, match, self.threads)
        except ValueError as exc:
            log.warning("%s: cannot graft onto %s: %s", query_id, family, exc)
            node = None
        entry = None
        if self.annotations is not None and node is not None:
            entry = self._annotations(family).get(node)
        subfamily, go_terms, protein_class, graft_point = entry or [None] * 4
        return Result(
            query_id=query_id,
            panther_id=subfamily or family,
            family=family,
            subfamily=subfamily,
            node_id=node,
            score=match.score,
            evalue=match.evalue,
            domain_score=match.domain_score,
            domain_evalue=match.domain_evalue,
            hmm_start=match.hmm_start,
            hmm_end=match.hmm_end,
            hmm_length=match.hmm_length,
            ali_start=match.ali_start,
            ali_end=match.ali_end,
            env_start=match.env_start,
            env_end=match.env_end,
            graft_point=graft_point,
            go_terms=tuple(go_terms.split(",")) if go_terms else (),
            protein_class=protein_class,
        )

    def _annotations(self, family: str) -> dict:
        """A family's annotations: ``{node: [subfamily, go_terms, protein_class, graft_point]}``."""
        if self._paint is not None:
            return paint.parse_family(self._paint.get(family, ""))
        return _read_json(self.annotations / f"{family}.json")


@lru_cache(maxsize=256)
def _read_json(path: Path) -> dict:
    return json.loads(path.read_text()) if path.is_file() else {}
