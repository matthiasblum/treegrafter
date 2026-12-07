"""Tests that need no PANTHER data."""

import gzip
import io
import json
import subprocess
import sys
from types import SimpleNamespace as NS

import pyepang
import pytest
from Bio import Phylo

from treegrafter import paint
from treegrafter.cli import main as treegrafter
from treegrafter.graft import aligned_query, node_id
from treegrafter.paint import parse_line
from treegrafter.prepare import main as prepare

# -- aligned query ---------------------------------------------------------------------------


def domain(hmm, target, hmm_from):
    return NS(alignment=NS(hmm_sequence=hmm, target_sequence=target, hmm_from=hmm_from))


def test_aligned_query_drops_inserts_and_pads():
    # HMM columns 3..7; '.' marks two inserted residues; '-' a deleted match state
    assert (
        aligned_query(domain("ac..gTk", "MKlrW-U", hmm_from=3), width=10)
        == "--MKW-X---"
    )


def test_aligned_query_nonstandard_residues():
    assert aligned_query(domain("abcd", "uojx", 1), 4) == "XXXX"


def test_aligned_query_too_long():
    with pytest.raises(ValueError, match="longer than the alignment"):
        aligned_query(domain("abcd", "MKLW", 5), width=6)
    with pytest.raises(ValueError):  # alignment lines of different lengths
        aligned_query(domain("abcd", "MKL", 1), width=6)


# -- node mapping ----------------------------------------------------------------------------

# jplace tree of the bifurcated tree used for placement (BI0 resolves the polytomy of AN1) ...
JPLACE_TREE = (
    "((AN2:1{0},(AN3:1{1},AN4:1{2})BI0:1{3})AN1:1{4},(AN6:1{5},AN7:1{6})AN5:1{7})AN0;"
)
# ... and the PANTHER tree, with the unnamed root of the Tree_MSF files
TREE = "(((AN2:1,AN3:1,AN4:1)AN1:1,(AN6:1,AN7:1)AN5:1)AN0);"


@pytest.mark.parametrize(
    "edges, node",
    [
        ([0], "AN2"),  # leaf edge: the leaf itself
        ([5, 6], "AN5"),  # two edges: their common ancestor
        ([3], "AN1"),  # BI node: the common ancestor of its leaves in the PANTHER tree
        ([1], "AN3"),
        ([1, 2], "AN1"),  # AN3 and AN4 share BI0, which is not in the PANTHER tree
        ([4, 7], "AN0"),
    ],
)
def test_node_id(edges, node):
    tree = Phylo.read(io.StringIO(TREE), "newick")
    placements = [pyepang.Placement(e, 0.0, 1.0, 0.0, 0.0) for e in edges]
    assert node_id(JPLACE_TREE, tree, placements) == node


# -- PAINT file ------------------------------------------------------------------------------

PAINT_LINES = [
    # families are not always contiguous: PTHR1 comes back after PTHR2
    "PTHR1:AN0\tPTHR1:SF2  GO:0000001;GO:0000002;  PC00001;\tPTN1\n",
    "PTHR1:AN1\t  GO:0000003;  \tPTN2\n",  # no subfamily
    "PTHR2:AN0\t    PC00002;\tPTN3\n",  # protein class only
    "PTHR1:AN2\tPTHR1:SF5  GO:0000004;  PC00003;PC00004;\tPTN4\n",  # the last class is kept
]


def test_parse_line():
    assert parse_line(PAINT_LINES[0]) == (
        "PTHR1",
        "AN0",
        ["PTHR1:SF2", "GO:0000001,GO:0000002", "PC00001", "PTN1"],
    )
    assert parse_line(PAINT_LINES[1])[2] == [None, "GO:0000003", None, "PTN2"]
    assert parse_line(PAINT_LINES[2])[2] == [None, None, "PC00002", "PTN3"]
    assert parse_line(PAINT_LINES[3])[2] == [
        "PTHR1:SF5",
        "GO:0000004",
        "PC00004",
        "PTN4",
    ]
    with pytest.raises(ValueError, match="not a PAINT annotation line"):
        parse_line("HMMER3/f [3.4 | Aug 2023]\n")


def write_paint(path):
    with (gzip.open if path.name.endswith(".gz") else open)(path, "wt") as fh:
        fh.writelines(PAINT_LINES[:2] + ["\n"] + PAINT_LINES[2:])  # with a blank line
    return path


@pytest.mark.parametrize("name", ["paint.txt", "paint.txt.gz"])
def test_read_paint_file(tmp_path, name):
    families = paint.read(write_paint(tmp_path / name))
    assert families == {
        "PTHR1": PAINT_LINES[0] + PAINT_LINES[1] + PAINT_LINES[3],
        "PTHR2": PAINT_LINES[2],
    }
    assert paint.parse_family(families["PTHR1"]) == {
        "AN0": ["PTHR1:SF2", "GO:0000001,GO:0000002", "PC00001", "PTN1"],
        "AN1": [None, "GO:0000003", None, "PTN2"],
        "AN2": ["PTHR1:SF5", "GO:0000004", "PC00004", "PTN4"],
    }
    assert paint.parse_family("") == {}


def test_read_another_format(tmp_path):
    hmm = tmp_path / "binHmm"
    hmm.write_text("HMMER3/f [3.4 | Aug 2023]\nNAME  PTHR10000.orig.30.pir\n")
    with pytest.raises(ValueError, match="not a PAINT annotation line"):
        paint.read(hmm)


@pytest.mark.parametrize("name", ["paint.txt", "paint.txt.gz"])
def test_prepare(tmp_path, capsys, name):
    assert prepare([str(write_paint(tmp_path / name)), str(tmp_path / "out")]) == 0
    assert "2 families written" in capsys.readouterr().err
    # as EBI's prepare writes it: the file's nodes, in its order
    assert (tmp_path / "out" / "PTHR1.json").read_text() == json.dumps(
        {
            "AN0": ["PTHR1:SF2", "GO:0000001,GO:0000002", "PC00001", "PTN1"],
            "AN1": [None, "GO:0000003", None, "PTN2"],
            "AN2": ["PTHR1:SF5", "GO:0000004", "PC00004", "PTN4"],
        }
    )
    assert (tmp_path / "out" / "PTHR2.json").read_text() == json.dumps(
        {"AN0": [None, None, "PC00002", "PTN3"]}
    )


@pytest.mark.parametrize("module", ["treegrafter.press", "treegrafter.prepare"])
def test_hidden_modules_run(module):
    proc = subprocess.run(
        [sys.executable, "-W", "error", "-m", module, "--help"],
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert f"python -m {module}" in proc.stdout


# -- command line ----------------------------------------------------------------------------


def test_cli_reports_missing_paths(tmp_path, capsys):
    argv = ["--hmm", str(tmp_path / "binHmm"), "-i", "x.fasta"]
    assert treegrafter(argv + ["--msf", str(tmp_path / "missing")]) == 2
    assert "Tree_MSF directory not found" in capsys.readouterr().err
    assert (
        treegrafter(argv + ["--msf", str(tmp_path), "--annotations", "missing.txt.gz"])
        == 2
    )
    assert "PAINT annotations not found" in capsys.readouterr().err
