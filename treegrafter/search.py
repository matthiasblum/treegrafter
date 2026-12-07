from dataclasses import dataclass

import pyhmmer

DEFAULT_Z = 65_000_000
DEFAULT_E = 0.001


@dataclass(frozen=True, slots=True)
class Match:
    """The best domain of the best family of a sequence.

    It is a copy of pyhmmer's values: a pyhmmer ``Domain`` would keep the family's HMM and all its
    hits in memory.
    """

    family: str  # e.g. PTHR10000
    score: float
    evalue: float
    domain_score: float
    domain_evalue: float
    hmm_start: int
    hmm_end: int
    hmm_length: int
    ali_start: int
    ali_end: int
    env_start: int
    env_end: int
    hmm_sequence: str  # the HMM's line of the alignment
    target_sequence: str  # the sequence's line of the alignment


def _match(domain) -> Match:
    hit, aln = domain.hit, domain.alignment
    return Match(
        family=aln.hmm_name.split(".")[0],  # PTHR10000.orig.30.pir
        score=hit.score,
        evalue=hit.evalue,
        domain_score=domain.score,
        domain_evalue=domain.i_evalue,
        hmm_start=aln.hmm_from,
        hmm_end=aln.hmm_to,
        hmm_length=aln.hmm_length,
        ali_start=aln.target_from,
        ali_end=aln.target_to,
        env_start=domain.env_from,
        env_end=domain.env_to,
        hmm_sequence=aln.hmm_sequence,
        target_sequence=aln.target_sequence,
    )


def reported_score(score: float) -> float:
    """A bit score as HMMER's text report shows it."""
    return float(f"{score:.1f}")


def reported_evalue(evalue: float) -> float:
    """An E-value as HMMER's text report shows it."""
    return float(f"{evalue:.2g}")


def _rank(score: float, evalue: float) -> tuple:
    """Higher reported score first, then lower reported E-value."""
    return reported_score(score), -reported_evalue(evalue)


def best_domains(
    models,
    sequences,
    *,
    cpus: int = 0,
    Z: float | None = DEFAULT_Z,
    E: float | None = DEFAULT_E,
    domE: float | None = None,
    incE: float | None = None,
    incdomE: float | None = None,
    domZ: float | None = None,
    max_evalue: float | None = None,
) -> dict[str, Match]:
    """The best domain of the best family of each sequence, by sequence name.

    The best family has the highest full-sequence score, and its best domain the highest domain
    score. Scores are compared as HMMER reports them, to one decimal; on equal scores, the lower
    E-value (the independent E-value for domains, also as reported) wins, then the first.

    ``Z``, ``E``, ``domE``, ``incE``, ``incdomE`` and ``domZ`` are hmmsearch's options (``None``:
    HMMER's default). With ``domZ=1``, each sequence gets the result it would get if searched
    alone. ``max_evalue`` drops a sequence whose best family has a full-sequence E-value over it,
    even if another family is under it.
    """
    thresholds = dict(Z=Z, E=E, domE=domE, incE=incE, incdomE=incdomE, domZ=domZ)
    options = {name: value for name, value in thresholds.items() if value is not None}
    best = {}
    for hits in pyhmmer.hmmer.hmmsearch(models, sequences, cpus=cpus, **options):
        for hit in hits.included:
            # HMMER can include a domain it does not report, if domE is under incdomE
            domains = [d for d in hit.domains if d.reported and d.included]
            if not domains:
                continue
            current = best.get(hit.name)
            if current is None or _rank(hit.score, hit.evalue) > _rank(
                current.score, current.evalue
            ):
                # max() keeps the first of equally ranked domains
                domain = max(domains, key=lambda d: _rank(d.score, d.i_evalue))
                best[hit.name] = _match(domain)
    if max_evalue is not None:
        best = {
            name: match
            for name, match in best.items()
            if reported_evalue(match.evalue) <= max_evalue
        }
    return best
