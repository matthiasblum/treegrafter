import pyhmmer

DEFAULT_Z = 65_000_000
DEFAULT_E = 0.001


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
    Z: float = DEFAULT_Z,
    E: float = DEFAULT_E,
    domE: float | None = None,
    incE: float | None = None,
    incdomE: float | None = None,
    domZ: float | None = None,
    max_evalue: float | None = None,
) -> dict:
    """The best domain of the best family of each sequence, by sequence name.

    The values are pyhmmer ``Domain`` objects: ``domain.hit`` is the hit of the family.

    The best family has the highest full-sequence score, and its best domain the highest domain
    score. Scores are compared as HMMER reports them, to one decimal; on equal scores, the lower
    E-value (the independent E-value for domains, also as reported) wins, then the first.

    ``Z``, ``E``, ``domE``, ``incE``, ``incdomE`` and ``domZ`` are hmmsearch's options (``None``:
    HMMER's default). With ``domZ=1``, each sequence gets the result it would get if searched
    alone. ``max_evalue`` drops a sequence whose best family has a full-sequence E-value over it,
    even if another family is under it.
    """
    thresholds = dict(domE=domE, incE=incE, incdomE=incdomE, domZ=domZ)
    options = {name: value for name, value in thresholds.items() if value is not None}
    best = {}
    for hits in pyhmmer.hmmer.hmmsearch(
        models, sequences, cpus=cpus, Z=Z, E=E, **options
    ):
        for hit in hits.included:
            domains = [d for d in hit.domains if d.included]
            if not domains:
                continue
            current = best.get(hit.name)
            if current is None or _rank(hit.score, hit.evalue) > _rank(
                current.hit.score, current.hit.evalue
            ):
                # max() keeps the first of equally ranked domains
                best[hit.name] = max(domains, key=lambda d: _rank(d.score, d.i_evalue))
    if max_evalue is not None:
        best = {
            name: domain
            for name, domain in best.items()
            if reported_evalue(domain.hit.evalue) <= max_evalue
        }
    return best
