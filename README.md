# Seed Diagonal

Searches protein sequences using exact word seeds followed by local and global alignment scores.

| Fact | Value |
| --- | --- |
| Category | homology |
| Built by | GPT-5.6 Luna (xhigh) |
| Source | C++; 249 lines of code |

Rank 16 of 26 in the homology Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 10.0 | 21.9 |
| Quality | 12.6 | 25.1 |
| Speed | 0.7 | 38.5 |

## How it works

![Seed Diagonal, homology, 10 stages: Read and encode queries; Index overlapping query words; Stream database proteins; Find exact word matches; Filter first-seed windows; Set affine alignment scores; Compute local alignment scores; Score global alignments; Retain top composite scores; Transform and report scores](docs/flow.svg)

*Figure 1. How Seed Diagonal works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot. ◆ step uses a method outside the reference library (figure 2).*

Indexes query words of four residues, switching to five for database files larger than 500 million bytes, and streams database sequences through the index.
Candidates whose first-seed ungapped window score is at least 2 receive an affine-gap local score; those scoring at least 13 also receive a global score, and ranking combines the global score, four times the local score, and twice the window score.
It retains at most 4,000 hits per query and divides the ranking score by 20, then fills the E-value field with two raised to the negative scaled score, subject to numeric bounds; this is an uncalibrated score transform.

## Design compared with established tools

![Seed Diagonal ranks 16 of 26 in homology (Combined 10.0, SOTA baseline 21.9). It uses 7 ontology methods; 2 are outside the reference library (2 published in field).](docs/ontology.svg)

*Figure 2. Seed Diagonal beside the established homology tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to Seed Diagonal. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for homology.

### Run it on your own data

You need two protein FASTA files: the sequences to search with, and the database to search in.
Work in the directory that holds them, and clone this repository into it.
The steps below prepare the input files that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads two files:

| File | Content |
| --- | --- |
| `queries.faa` | The query proteins as FASTA text, not compressed. Each header line holds only the sequence id, and each id occurs once. |
| `db.faa` | The database proteins in the same format. |

No separate indexing step exists: the tool takes the database as FASTA text and builds its index in each run.
The benchmark searches ranged from about 15,000 proteins against themselves to about 6,400 queries against 30 million proteins.
If the headers of your sequences carry a description after the id, remove it from both files:

```bash
sed '/^>/ s/[[:space:]].*//' my_queries.fasta > queries.faa
sed '/^>/ s/[[:space:]].*//' my_database.fasta > db.faa
```

Build the tool once:

```bash
(cd homology-seed-diagonal/tool && bash build.sh)
```

Run the tool with four arguments: the queries, the database, the output file and the number of threads.

```bash
bash homology-seed-diagonal/tool/run.sh queries.faa db.faa hits.tsv 8
```

`hits.tsv` has four tab-separated columns: query id, target id, E-value and bit score.
The hits of one query form one block, sorted from the highest bit score down.
The tool reports at most 4,000 hits for each query.
To keep the best hit of each query:

```bash
awk '!seen[$1]++' hits.tsv > best_hits.tsv
```

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `2d5057f7416f6e63da1fa4070165fdbbbf8d11a38277f528a97d165c040828f1`.
Catalog key: `homology/agent/gpt-5.6-luna-xhigh-cpu-20260909`.

Code overlap with established packages: 1.1%.


## License

See [LICENSE](LICENSE).
