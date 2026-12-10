# trimTSO

`trimTSO` is a FASTQ adapter-trimming tool for SMART-9N / TSO tandem-array
libraries (e.g. SMART-9N viral metagenomics with nanopore sequencing). It
removes template-switch oligo (TSO) adapter sequence from the junctions of
concatenated (tandem) inserts, in single-end and paired-end mode, with
multi-threading and optional gzip streaming output.

This repository contains the **adopted release version**:

- `trimTSO_v3fixP_J2_pairfix.cpp` — the tool as a single C++ source file
  (v3fixP + junction rescue `-J` + pairfix).
- `TSO2H2.fa` — the adapter FASTA used with `-f` in the adopted configuration.
  It contains the 30-mer TSO `AAGCAGTGGTATCAACGCAGAGTACATGGG` plus the
  appended 25-mer primer `AAGCAGTGGTATCAACGCAGAGTAC`
  (`PRIMER_FWD25`, the first 25 bp of the 30-mer), used to catch tiled-PCR
  primer remnants at junctions.
- `TSO2.fa` — the plain 30-mer TSO adapter set (forward + reverse-complement),
  kept for provenance / comparison.

The `pairfix` component normalizes read identifiers when pairing mates:
read names are compared on their base name, stripping a trailing `/1` or `/2`
mate identifier if present. In internal validation this eliminated all
mismatched-pair calls (0 mis-paired reads observed).

## Build

Requires a C++17 compiler and zlib. From the repository root:

```bash
g++ -O2 -std=c++17 -pthread -o trimTSO trimTSO_v3fixP_J2_pairfix.cpp -lz
```

## Usage

```bash
./trimTSO -i input.fastq.gz -o output -f TSO2H2.fa -t 8 -g
```

Paired-end:

```bash
./trimTSO -i R1.fastq.gz -I R2.fastq.gz -o out_R1 -O out_R2 -f TSO2H2.fa -t 8 -g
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
| `-m` | min_match_length (default: 10) |
| `-l` | min_read_length (default: 0) |
| `-n` | mismatch count (>=1) or mismatch rate per window (<1, e.g. 0.05) (default: 0.05) |
| `-D` | max_indels_for_end_trim: indels count as errors within -n budget; fewest errors wins, ties -> longest (default: 1; 0 = mismatches only) |
| `-K` | max_inward_offset_bp_for_end_trim (default: 6) |
| `-t` | num_threads (default: 1) |
| `-r` | trim recursively (default: false) |
| `-p` | trim partial adapters (default: false) |
| `-g` | gzip output, streamed directly to .fastq.gz (default: false) |
| `-Z` | with -g, use gzip level 1 instead of 4 (faster, larger files; same as cutadapt -Z) |

Junction rescue (off by default; without `-J` output is identical to v3fixP):

| Option | Description |
|---|---|
| `-J` | enable junction rescue: learn adapter/insert junctions from trimmed ends, then trim residual adapter shorter than `-m` (1..m-1 bp) at untrimmed ends whose next `-j` bases match a learned junction and whose residual equals the bases seen before that junction. Reads the input 3 times (2 with `-V`). Useful for tiled-PCR primer remnants. |
| `-j` | junction key length, 12..32 (default: 30) |
| `-c` | min reads supporting a junction (default: 2) |
| `-P` | min residual length to trim (default: 1) |
| `-V` | disable ambiguity veto (by default a junction is not used for residual length p when a read spanning it shows genomic sequence equal to the residual for p bases) |

## File integrity (md5)

```
bd981218ba4012fdfa46cfc8356d09c7  trimTSO_v3fixP_J2_pairfix.cpp
6a62d40cc5965e429d09807f73bd457f  TSO2H2.fa
584d54435a810348a2c7b03134fa84f2  TSO2.fa
```

## Citation

The SMART-9N protocol this tool supports is described in:

> Claro IM, MacInnes BM, Manchester C, et al. Rapid viral metagenomics using
> SMART-9N amplification and nanopore sequencing. *Wellcome Open Research*
> 2021; 6:241. (PMC10189296, PMID 37224315)

A manuscript describing `trimTSO` itself is in preparation.

Analysis scripts accompanying the study are maintained in a separate
repository (`trimTSO-paper-analysis`).
