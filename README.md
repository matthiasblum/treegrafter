# TreeGrafter

TreeGrafter annotates protein sequences with the phylogenetic trees of
[PANTHER](https://www.pantherdb.org) families. For each sequence, it:

1. searches the family HMMs for the best-matching family, with
   [pyhmmer](https://github.com/althonos/pyhmmer),
2. grafts the sequence onto the family's tree, i.e. finds where it best fits in the tree, with
   [pyepa-ng](https://github.com/matthiasblum/pyepa-ng),
3. gives it the annotations of that node of the tree: subfamily, GO terms and protein class.

This package is a modern Python implementation of the original
[TreeGrafter](https://github.com/pantherdb/TreeGrafter), which is written in Perl. Both
`hmmsearch` and `epa-ng` run in-process with no external binaries to install, and it reproduces
InterProScan's TreeGrafter results.

## Installation

Requires Python 3.12+ on Linux or macOS.

```bash
pip install treegrafter
```

## Data

TreeGrafter uses three parts of the PANTHER data:

* the family HMMs, `famhmm/binHmm`,
* the family trees and alignments, `Tree_MSF`: for each family, the reference alignment
  (`{fam}.AN.fasta`), the bifurcated tree used for placement (`{fam}.bifurcate.newick`) and the
  PANTHER tree (`{fam}.newick`),
* optionally, the PAINT annotations of the tree nodes, `PAINT_TreeGrafter_Annotations_TOTAL.txt`,
  plain or gzipped. Without them, sequences are still assigned to families and grafted, but get
  no subfamily, GO terms, protein class or graft point.

To download them for PANTHER 19.0:

```bash
wget https://data.pantherdb.org/ftp/downloads/TreeGrafter/PANTHER19.0_data_trees_hmms_only.tar.gz
tar -xzf PANTHER19.0_data_trees_hmms_only.tar.gz  # PANTHER19.0_data/famhmm and PANTHER19.0_data/Tree_MSF
wget https://data.pantherdb.org/ftp/downloads/paint/19.0/2026-08-28/PAINT_TreeGrafter_Annotations_TOTAL.txt.gz
```

PANTHER updates the PAINT annotations more often than the HMMs and trees: its releases for
PANTHER 19.0 are in <https://data.pantherdb.org/ftp/downloads/paint/19.0/>.

<!-- Pressing the HMMs (`binHmm.h3m`, `.h3i`, `.h3f` and `.h3p` next to `binHmm`) lets TreeGrafter
read them in under a second instead of about 30 s. If those files are not present, create them
once with:

```bash
python -m treegrafter.press PANTHER19.0_data/famhmm/binHmm
``` -->

## Usage

### CLI

```bash
treegrafter \
    --hmm PANTHER19.0_data/famhmm/binHmm \
    --msf PANTHER19.0_data/Tree_MSF \
    --annotations PAINT_TreeGrafter_Annotations_TOTAL.txt.gz \
    -i proteins.fasta \
    -o results.tsv \
    -t 8
```

| Option            | Default   | Description                                                                                                 |
|-------------------|-----------|-------------------------------------------------------------------------------------------------------------|
| `--hmm`           | required  | family HMMs                                                                                                 |
| `--msf`           | required  | family trees and alignments                                                                                 |
| `--annotations`   | none      | PAINT annotations                                                                                           |
| `-i`, `--input`   | required  | protein FASTA file, plain or gzipped                                                                        |
| `-o`, `--output`  | stdout    | output file                                                                                                 |
| `-f`, `--format`  | `tsv`     | `tsv` or `jsonl`                                                                                            |
| `-t`, `--threads` | all cores | threads for hmmsearch and EPA-ng                                                                            |
| `-Z`              | 65000000  | database size, for E-values                                                                                 |
| `-E`              | 0.001     | reporting E-value                                                                                           |
| `--domE`          | 10        | domain reporting E-value                                                                                    |
| `--incE`          | 0.01      | inclusion E-value                                                                                           |
| `--incdomE`       | 0.01      | domain inclusion E-value                                                                                    |
| `--domZ`          | HMMER's   | domain search space; with 1, each sequence gets the result it would get if searched alone                   |
| `--max-evalue`    | none      | drop a sequence whose best family has a full-sequence E-value over this, even if another family is under it |

#### Output

TreeGrafter writes one record per input sequence that matches a PANTHER family:

* A sequence that matches no family is left out of the output.
* A sequence that matches a family is reported with its family and HMM match. If it could not be
  grafted onto the family tree, it has no node and no annotations, 
  and TreeGrafter logs a warning on stderr.
* `subfamily`, `graft_point`, `go_terms` and `protein_class` are the PAINT annotations of the
  node: they are missing if the sequence could not be grafted, if no annotations were given, or
  if the node has none.

Each record has these fields; coordinates are 1-based and inclusive:

| Field                                | Description                                                                        |
|--------------------------------------|------------------------------------------------------------------------------------|
| `query_id`                           | the sequence's identifier                                                          |
| `panther_id`                         | the subfamily (e.g. `PTHR10000:SF8`), or the family if there is none               |
| `family`                             | the family, e.g. `PTHR10000`                                                       |
| `subfamily`                          | the subfamily of the node                                                          |
| `node_id`                            | the node of the family tree the sequence was grafted to, e.g. `AN12`               |
| `score`, `evalue`                    | the full-sequence bit score and E-value of the family's HMM                        |
| `domain_score`, `domain_evalue`      | the bit score and independent E-value of the best included domain, the one grafted |
| `hmm_start`, `hmm_end`, `hmm_length` | the domain's alignment on the HMM, and the HMM's length                            |
| `ali_start`, `ali_end`               | the domain's alignment on the sequence                                             |
| `env_start`, `env_end`               | the domain's envelope on the sequence                                              |
| `graft_point`                        | the persistent ID of the node, e.g. `PTN000000084`                                 |
| `go_terms`                           | the GO terms of the node                                                           |
| `protein_class`                      | the protein class of the node, e.g. `PC00052`                                      |

##### TSV (default)

A header line with the field names, then one tab-separated line per record. Missing values are
a dash (`-`), and GO terms are comma-separated.

```
query_id	panther_id	family	subfamily	node_id	score	evalue	domain_score	domain_evalue	hmm_start	hmm_end	hmm_length	ali_start	ali_end	env_start	env_end	graft_point	go_terms	protein_class
UniRef50_U1MW06	PTHR42942:SF1	PTHR42942	PTHR42942:SF1	AN26	66.57528686523438	6.022060798221139e-15	66.4092788696289	6.779687521169905e-15	8	104	118	6	102	1	113	PTN005138103	GO:0003684,GO:0006281	PC00013
```

##### JSON Lines (`--format jsonl`)

One JSON object per line, one per record, with no header line. The keys are the field names.
Missing values are `null`, GO terms are a list (empty if there are none), and scores, E-values
and coordinates are numbers.

```json
{"query_id": "UniRef50_A0A849I9S5", "panther_id": "PTHR10791", "family": "PTHR10791", "subfamily": null, "node_id": "AN0", "score": 31.25943374633789, "evalue": 0.0005142553074699783, "domain_score": 31.077152252197266, "domain_evalue": 0.000584710649715544, "hmm_start": 116, "hmm_end": 195, "hmm_length": 217, "ali_start": 5, "ali_end": 82, "env_start": 2, "env_end": 106, "graft_point": "PTN000082326", "go_terms": [], "protein_class": null}
```

### API

```python
from treegrafter import TreeGrafter

tg = TreeGrafter(
    "PANTHER19.0_data/famhmm/binHmm",
    "PANTHER19.0_data/Tree_MSF",
    "PAINT_TreeGrafter_Annotations_TOTAL.txt.gz",
    threads=8,
)
for r in tg.run("proteins.fasta"):
    print(r.query_id, r.panther_id, r.node_id, r.go_terms)
```

#### `TreeGrafter`

```python
class treegrafter.TreeGrafter(hmm, msf_dir, annotations=None, *, threads=0, Z=65000000,
                              E=0.001, domE=None, incE=None, incdomE=None, domZ=None,
                              max_evalue=None)
```

Assigns protein sequences to PANTHER families and grafts them onto the family trees. Create one
and reuse it: it reads the annotations once, and keeps the trees and alignments of the last 32
families in memory.

**Parameters**

* **hmm** (`str | os.PathLike`): the family HMMs, `famhmm/binHmm`.
* **msf_dir** (`str | os.PathLike`): the family trees and alignments, `Tree_MSF`.
* **annotations** (`str | os.PathLike | None`): the PAINT annotations file, plain or gzipped. It
  is read when the `TreeGrafter` is created, in about a second, and kept in memory.
  Without it, results have no subfamily, GO terms, protein class or graft point.
* **threads** (`int`): threads for hmmsearch and EPA-ng. `0` uses all cores.
* **Z**, **E**, **domE**, **incE**, **incdomE**, **domZ** (`float | None`): hmmsearch's options,
  as on the command line.
* **max_evalue** (`float | None`): drop a sequence whose best family has a full-sequence E-value
  over this (`--max-evalue`).

**Raises**

* **FileNotFoundError**: `hmm`, `msf_dir` or `annotations` does not exist.
* **ValueError**: `hmm` is not an HMM file, `annotations` is not a PAINT annotations file, or
  `threads` is negative.

##### `TreeGrafter.run(sequences)`

Searches, grafts and annotates protein sequences.

**Parameters**

* **sequences** (`str | os.PathLike | Iterable[tuple[str, str]]`): a FASTA file (plain or
  gzipped), or `(name, sequence)` pairs.

**Returns**

* `list[Result]`: one `Result` per sequence that matches a family, in input order. Sequences that
  match no family are left out; sequences with the same name are kept apart.

**Raises**

* **FileNotFoundError**: the FASTA file does not exist.
* **ValueError**: a sequence has characters that are not amino acids.

##### `TreeGrafter.scan(sequence, name="query")`

Searches, grafts and annotates one protein sequence, for example in a service that handles one
protein per request.

**Parameters**

* **sequence** (`str`): the residues, without a FASTA header.
* **name** (`str`): the `query_id` of the result.

**Returns**

* `Result | None`: the result, or `None` if the sequence matches no family. With the default
  `domZ`, it is the result `run()` gives with `domZ=1`.

**Raises**

* **ValueError**: the sequence is empty, or has characters that are not amino acids.

Each call reads the HMMs (under half a second if pressed, about 30 s otherwise), so press `binHmm`
first when using `scan()` interactively or in a service (see the Data section above).

#### `Result`

```python
class treegrafter.Result
```

The result of one sequence: a frozen dataclass, whose fields are the columns of the command
line's output, in the same order.

| Field                  | Type              | Description                                                                                             |
|------------------------|-------------------|---------------------------------------------------------------------------------------------------------|
| `query_id`             | `str`             | the sequence's name                                                                                     |
| `panther_id`           | `str`             | the subfamily, or the family if there is none: the PANTHER ID to report                                 |
| `family`               | `str`             | the family, e.g. `PTHR10000`                                                                            |
| `subfamily`            | `str \| None`     | the subfamily of the node, e.g. `PTHR10000:SF8`                                                         |
| `node_id`              | `str \| None`     | the node of the family tree the sequence was grafted to, e.g. `AN12`; `None` if it could not be grafted |
| `score`                | `float`           | the full-sequence bit score of the family's HMM                                                         |
| `evalue`               | `float`           | the full-sequence E-value                                                                               |
| `domain_score`         | `float`           | the bit score of the best included domain, the one that was grafted                                     |
| `domain_evalue`        | `float`           | its independent E-value                                                                                 |
| `hmm_start`, `hmm_end` | `int`             | the domain's alignment on the HMM (1-based, inclusive)                                                  |
| `hmm_length`           | `int`             | the length of the HMM                                                                                   |
| `ali_start`, `ali_end` | `int`             | the domain's alignment on the sequence (1-based, inclusive)                                             |
| `env_start`, `env_end` | `int`             | the domain's envelope on the sequence (1-based, inclusive)                                              |
| `graft_point`          | `str \| None`     | the persistent ID of the node, e.g. `PTN000000084`                                                      |
| `go_terms`             | `tuple[str, ...]` | the GO terms of the node, e.g. `("GO:0005543", "GO:0008203")`; empty if none                            |
| `protein_class`        | `str \| None`     | the protein class of the node, e.g. `PC00052`                                                           |

`subfamily`, `graft_point`, `go_terms` and `protein_class` are the PAINT annotations of the node:
they are `None` (or empty) if the sequence could not be grafted, if no annotations were given, or
if the node has none.

Results are immutable and hashable. Use the `dataclasses` module to convert them:

```python
import dataclasses
import json

dataclasses.asdict(r)                    # {"query_id": "query", "panther_id": "PTHR18976:SF2", ...}
dataclasses.astuple(r)                   # ("query", "PTHR18976:SF2", "PTHR18976", ...)
json.dumps(dataclasses.asdict(r))        # go_terms becomes a JSON list
dataclasses.replace(r, query_id="seq1")  # a copy, with other values
```

For example, `pandas.DataFrame(map(dataclasses.asdict, results))` makes a table of results.

## License & Citations

TreeGrafter is licensed under the [Apache License 2.0](https://github.com/matthiasblum/treegrafter/blob/main/LICENSE). If you use TreeGrafter, please cite:

* **Original TreeGrafter**: Tang H, Finn RD, Thomas PD. TreeGrafter: phylogenetic tree-based annotation of
  proteins with Gene Ontology terms and other annotations. *Bioinformatics* 2019;35(3):518-520.
  <https://doi.org/10.1093/bioinformatics/bty625>
* **EPA-ng**: Barbera P, Kozlov AM, Czech L, Morel B, Darriba D, Flouri T, Stamatakis A. EPA-ng:
  Massively Parallel Evolutionary Placement of Genetic Sequences. *Systematic Biology*
  2019;68(2):365-369. <https://doi.org/10.1093/sysbio/syy054>
* **PANTHER**: Thomas PD, Ebert D, Muruganujan A, Mushayahama T, Albou LP, Mi H. PANTHER: Making
  genome-scale phylogenetics accessible to all. *Protein Science* 2022;31(1):8-22.
  <https://doi.org/10.1002/pro.4218>
* **PyHMMER**: Larralde M, Zeller G. PyHMMER: a Python library binding to HMMER for efficient
  sequence analysis. *Bioinformatics* 2023;39(5):btad214.
  <https://doi.org/10.1093/bioinformatics/btad214>
