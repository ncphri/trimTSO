# trimTSO

`trimTSO` is a FASTQ adapter-trimming tool for SMART-9N / TSO tandem-array
libraries (e.g. SMART-9N viral metagenomics with nanopore sequencing). It
removes template-switch oligo (TSO) adapter sequence from the junctions of
concatenated (tandem) inserts, in single-end and paired-end mode, with
multi-threading and optional gzip streaming output.

This repository contains the **adopted release version**:

- `trimTSO.cpp` — the tool as a single C++ source file (published build,
  release tag v1.1.0).
- Adapter FASTA files are environment-dependent (user-supplied) and are
  **not included** in this repository; pass your own multi-FASTA with `-f`.
  The adapter sequences used in the manuscript's evaluation are documented
  in the manuscript.

The `pairfix` component normalizes read identifiers when pairing mates:
read names are compared on their base name, stripping a trailing `/1` or `/2`
mate identifier if present.

## Version notes

### v1.1.0 (2026-12-28)

The default minimum adapter match length `-m` is raised from **10 to 13**,
matching the adapter-overlap window used in the manuscript's benchmark. The
previous default tolerated adapter matches that were too short, so reads
without a TSO adapter could be cut by mistake; raising the default reduces
that tolerance and makes such accidental cuts rare. The trade-off: adapter
remnants shorter than the new default may survive trimming where the old
default would have removed them. An explicit `-m 10` still reproduces the
v1.0.0 behaviour exactly; the trimming behaviour is otherwise unchanged.

See `CHANGELOG.md` for the full history.

## Build

Requires a C++17 compiler and zlib. From the repository root:

```bash
g++ -O2 -std=c++17 -pthread -o trimTSO trimTSO.cpp -lz
```

## Usage

```bash
./trimTSO -i input.fastq.gz -o output -f adapters.fa -t 8 -g
```

Paired-end:

```bash
./trimTSO -i R1.fastq.gz -I R2.fastq.gz -o out_R1 -O out_R2 -f adapters.fa -t 8 -g
```

### Options (from `./trimTSO -h`)

Required:

| Option | Description |
|---|---|
| `-i` | input.fastq(.gz) |
| `-o` | output |
| `-f` | adapter file (multi-FASTA) |

Optional:

| Option | Description |
|---|---|
| `-I` | input_reverse.fastq(.gz) (paired-end) |
| `-O` | reverse_output |
| `-s` | single_output |
| `-m` | min_match_length (default: 13) |
| `-l` | min_read_length (default: 0) |
| `-n` | mismatch count (>=1) or mismatch rate per window (<1, e.g. 0.05) (default: 0.05) |
| `-D` | max_indels_for_end_trim: indels count as errors within -n budget; fewest errors wins, ties -> longest (default: 1; 0 = mismatches only) |
| `-K` | max_inward_offset_bp_for_end_trim (default: 6) |
| `-t` | num_threads (default: 1) |
| `-r` | trim recursively (default: false) |
| `-p` | trim partial adapters (default: false) |
| `-g` | gzip output, streamed directly to .fastq.gz (default: false) |
| `-Z` | with -g, use gzip level 1 instead of 4 (faster, larger files; same as cutadapt -Z) |
| `-x` | enable internal TSO trimming (default: off): scan the full read length for adapter-derived fragments (adapter and its reverse complement) and discard them wholesale; reads shorter than 40 bp are not scanned; appends an `Internal_TSO_Trimmed_Fragments` line to the statistics file when active |
| `-R ratio` | seed length = round(ratio × adapter length) (default: 0.7); range-checked (0 < r ≤ 1) only when `-x` is active |
| `-F bp` | seed-length floor (seedFloor) (default: 18); range-checked (≥ 4) only when `-x` is active |

Second-pass trim of short adapter remnants (off by default):

| Option | Description |
|---|---|
| `-J` | second-pass trim of short adapter remnants: learns adapter/insert junctions from trimmed ends, then trims residual adapter shorter than `-m` (1..m-1 bp) at untrimmed ends whose next `-j` bases match a learned junction and whose residual equals the bases seen before that junction. Reads the input 3 times (2 with `-V`). Useful for tiled-PCR primer remnants. |
| `-j` | junction key length, 12..32 (default: 30) |
| `-c` | min reads supporting a junction (default: 2) |
| `-P` | min residual length to trim (default: 1) |
| `-V` | disable ambiguity veto (by default a junction is not used for residual length p when a read spanning it shows genomic sequence equal to the residual for p bases) |

## File integrity (md5)

```
fb239d45cf1f98052ecbe9fda74a5767  trimTSO.cpp
```

## Citation

The SMART-9N protocol this tool supports is described in:

> Claro IM, Ramundo MS, Coletti TM, et al. Rapid viral metagenomics using
> SMART-9N amplification and nanopore sequencing. *Wellcome Open Research*.
> 2021;6:241 (v2 2023). (PMC10189296, PMID 37224315)

A manuscript describing `trimTSO` itself is in preparation.

Analysis scripts & workflow: https://github.com/ncphri/trimTSO-paper-analysis
