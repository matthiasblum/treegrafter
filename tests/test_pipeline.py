"""Tests of the whole pipeline on two PANTHER families (see data/README.md)."""

import tarfile
from pathlib import Path

import pytest
from treegrafter.cli import main as treegrafter
from treegrafter.paint import parse_line

from treegrafter import TreeGrafter

PANTHER = Path(__file__).parent / "data" / "panther.tar.gz"

# a sequence of PTHR42942, and one of PTHR36450
FASTA = """\
>UniRef50_U1MW06
MDARRELIIERVLRCVELVPPGRVASYGAIAAICGIGPRQVGSIMRHYGSGVPWWRITSH
AGDIGGDHHDAARPIWAEEGIELKPNGLGCRYADYAADMAELERRWREAIADLPDPDAVD
LDASA
>UniRef50_A0A7U4M3D5
MEVLGSGCKRCGELEAAAKEAVNGLEGDFEIAKVEDPQTIAAYRVMHTPGLVINGKVRST
GKVLKAEEIRALLESDNIIKEKTDAACCA
"""


@pytest.fixture
def data(tmp_path):
    """A directory with the PANTHER files and the sequences, which the tests can change."""
    with tarfile.open(PANTHER) as tar:
        tar.extractall(tmp_path, filter="data")
    (tmp_path / "sequences.fasta").write_text(FASTA)
    return tmp_path


def grafter(data, **options):
    return TreeGrafter(data / "binHmm", data / "Tree_MSF", **options)


def run(data, **options):
    return grafter(data, **options).run(data / "sequences.fasta")


def run_cli(data, fasta="sequences.fasta", out="out.tsv"):
    return treegrafter([
        "--hmm", str(data / "binHmm"), "--msf", str(data / "Tree_MSF"),
        "-i", str(data / fasta), "-o", str(data / out),
    ])  # fmt: skip


def test_same_as_interproscan(data):
    a, b = run(data, annotations=data / "PAINT_Annotations.txt")

    assert (a.query_id, a.panther_id) == ("UniRef50_U1MW06", "PTHR42942:SF1")
    assert (a.node_id, a.graft_point) == ("AN26", "PTN005138103")
    assert a.protein_class == "PC00013"
    assert (a.score, a.domain_score) == pytest.approx((66.6, 66.4), abs=0.1)
    assert (a.evalue, a.domain_evalue) == pytest.approx((6e-15, 6.8e-15), rel=0.1)
    assert (a.hmm_start, a.hmm_end, a.hmm_length) == (8, 104, 118)
    assert (a.ali_start, a.ali_end, a.env_start, a.env_end) == (6, 102, 1, 113)

    assert (b.query_id, b.panther_id) == ("UniRef50_A0A7U4M3D5", "PTHR36450:SF1")
    assert (b.node_id, b.graft_point) == ("AN11", "PTN002193490")
    assert b.protein_class == "PC00176"
    assert (b.score, b.domain_score) == pytest.approx((79.8, 79.6), abs=0.1)
    assert (b.evalue, b.domain_evalue) == pytest.approx((5.6e-19, 6.6e-19), rel=0.1)
    assert (b.hmm_start, b.hmm_end, b.hmm_length) == (5, 77, 78)
    assert (b.ali_start, b.ali_end, b.env_start, b.env_end) == (2, 74, 1, 75)


def test_go_terms(data):
    a, b = run(data, annotations=data / "PAINT_Annotations.txt")
    assert a.go_terms == ("GO:0003684", "GO:0006281")
    assert b.go_terms == ()


def test_cli(data):
    assert run_cli(data) == 0
    header, *rows = (data / "out.tsv").read_text().splitlines()
    rows = [dict(zip(header.split("\t"), r.split("\t"), strict=True)) for r in rows]
    assert [(r["query_id"], r["node_id"], r["go_terms"]) for r in rows] == [
        ("UniRef50_U1MW06", "AN26", "-"),
        ("UniRef50_A0A7U4M3D5", "AN11", "-"),
    ]


@pytest.mark.parametrize("option", ["Z", "E", "domE", "incE", "incdomE", "domZ"])
def test_none_is_the_default_threshold(data, option):
    assert len(run(data, **{option: None})) == 2


@pytest.mark.parametrize("option", ["E", "domE", "incE", "incdomE"])
def test_strict_threshold_drops_the_match(data, option):
    assert run(data, **{option: 1e-200}) == []


def test_empty_fasta(data):
    (data / "sequences.fasta").write_text("")
    assert run(data) == []


def test_cli_missing_fasta(data):
    assert run_cli(data, fasta="missing.fasta") == 2


def test_cli_invalid_residues(data):
    (data / "sequences.fasta").write_text(">q\nMKV1234MKV\n")
    assert run_cli(data) == 2


def test_cli_output_in_missing_directory(data, monkeypatch):
    monkeypatch.setattr(TreeGrafter, "run", lambda *_: pytest.fail("searched first"))
    assert run_cli(data, out="missing/out.tsv") == 2


def test_cli_empty_hmm(data):
    (data / "binHmm").write_text("")
    assert run_cli(data) == 2


def test_negative_threads(data):
    with pytest.raises(ValueError):
        grafter(data, threads=-1)


def test_wrong_annotations_directory(data):
    with pytest.raises((OSError, ValueError)):
        grafter(data, annotations=data / "Tree_MSF")


def test_malformed_tree(data):
    tree = data / "Tree_MSF" / "PTHR42942.newick"
    tree.write_text(tree.read_text()[:100])
    r = run(data)[0]
    assert (r.family, r.node_id) == ("PTHR42942", None)


def test_leaf_missing_from_alignment(data, caplog):
    alignment = data / "Tree_MSF" / "PTHR42942.AN.fasta"
    _, _, *others = alignment.read_text().split(">")
    alignment.write_text(">" + ">".join(others))
    a, b = run(data)
    assert (a.family, a.node_id, b.node_id) == ("PTHR42942", None, "AN11")
    assert "cannot graft" in caplog.text


def test_blank_graft_point():
    assert parse_line("PTHR42942:AN0\tPTHR42942:SF1\t\n")[2][3] is None
