<p align="center">
  <img src="img/sabreur.png" alt="sabreur logo" width="160">
</p>

<h1 align="center">sabreur</h1>

<p align="center">
  <strong>Sort FASTA/FASTQ reads by barcode, from Illumina to Nanopore.</strong>
</p>

<p align="center">
  <a href="https://github.com/Ebedthan/sabreur/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/Ebedthan/sabreur/actions/workflows/ci.yml/badge.svg"></a>
  <a href="https://codecov.io/gh/Ebedthan/sabreur"><img alt="Coverage" src="https://codecov.io/gh/Ebedthan/sabreur/branch/main/graph/badge.svg"></a>
  <a href="LICENSE"><img alt="License" src="https://img.shields.io/badge/license-MIT-blue?style=flat"></a>
</p>

----

```sh
sabreur barcodes.tsv reads.fastq.gz
```

One command, one barcode file, one folder of per-sample reads and a report.
Short reads or long reads, single or dual index, single-end or paired-end:
sabreur works out the rest from your barcode file.

## Why sabreur

- **Safe by default.** Before reading a single sequence, sabreur checks that
  your barcodes can be told apart at the tolerance you chose. A design that
  could let one read tie between two samples is refused up front, not
  discovered after the run.
- **Short and long reads.** Hamming-distance matching for Illumina-style
  reads. Add `--long-read` for Nanopore and PacBio: indel-tolerant matching
  on both strands, near either end of the read.
- **Dual indexes and index hopping.** Identify a sample by one barcode or by
  a pair (i7 + i5). Reads whose two barcodes point to different samples are
  set aside as `hopped`, never silently assigned.
- **Reproducible.** Every run writes `run_report.json` and `run_report.txt`:
  version, parameters, input files, and per-sample counts split into exact
  and mismatched matches.
- **Fast.** Buffered writes, one compression thread per output file, and any
  of gzip, bzip2, xz or zstd for input and output.

## Install

```sh
git clone https://github.com/Ebedthan/sabreur.git
cd sabreur
cargo install --path .
```

Prebuilt binaries are on the [releases page](https://github.com/Ebedthan/sabreur/releases).

## Quick start

```sh
# Single-end reads
sabreur barcodes.tsv reads.fastq.gz

# Paired-end reads, allow 1 error per barcode
sabreur barcodes.tsv R1.fastq.gz R2.fastq.gz -e 1

# Nanopore or PacBio reads
sabreur barcodes.tsv reads.fastq.gz --long-read

# Write zstd-compressed output into a chosen folder
sabreur barcodes.tsv reads.fastq.gz -f zst -o demux
```

Input format and compression are detected automatically. Output uses the
input's compression unless you pick another with `-f`.

## The barcode file

A tab-separated file with a header row. The column **names** decide what
kind of run it is:

| Column     | Required | Meaning                                              |
|------------|:--------:|------------------------------------------------------|
| `barcode1` | yes      | the (first) barcode sequence                         |
| `sample1`  | yes      | the output file name for that sample                 |
| `barcode2` | no       | a second barcode: turns on **dual-index** mode       |
| `sample2`  | no       | a second output file name: turns on **paired-end** mode |

<details>
<summary><strong>Examples for each mode</strong></summary>

Single-index, single-end:

```tsv
barcode1	sample1
ACGTAC	sample_A.fq
TGCATG	sample_B.fq
```

Single-index, paired-end:

```tsv
barcode1	sample1	sample2
ACGTAC	sample_A_R1.fq	sample_A_R2.fq
TGCATG	sample_B_R1.fq	sample_B_R2.fq
```

Dual-index, single-end:

```tsv
barcode1	barcode2	sample1
ACGTAC	TTGGCC	sample_A.fq
TGCATG	AACCGG	sample_B.fq
```

Dual-index, paired-end:

```tsv
barcode1	barcode2	sample1	sample2
ACGTAC	TTGGCC	sample_A_R1.fq	sample_A_R2.fq
TGCATG	AACCGG	sample_B_R1.fq	sample_B_R2.fq
```

</details>

Rules: barcodes in one column share the same length and use valid IUPAC
nucleotide codes. The `(barcode1, barcode2)` pair must be unique per row, but
a single barcode may repeat across rows, which is the point of combinatorial
indexing. Output names come straight from `sample1` and `sample2`.

## Options

```
sabreur [OPTIONS] <BARCODES> <R1> [R2]
```

| Option | Description |
|--------|-------------|
| `-e, --errors <N>` | Errors allowed per barcode. Default 0, or 2 with `--long-read`. Substitutions only for short reads, plus insertions and deletions for long reads. |
| `-o, --output <DIR>` | Output directory. Default `sabreur_out`. |
| `-f, --format <FMT>` | Output compression: `gz`, `xz`, `bz2`, `zst` or `none`. Default: same as input. |
| `--long-read` | Nanopore/PacBio mode: edit distance, both strands, barcode near either read end. Single-end only. |
| `--force` | Reuse the output directory if it already exists. |
| `-q, --quiet` | Less logging. |

Advanced options, shown by `sabreur --help`: `--level` (compression level),
`--window` (how far from the read ends to search in long-read mode, default
20 bases) and `--allow-ambiguous-barcodes` (skip the safety check).

## What you get

```
sabreur_out/
├── sample_A.fq            one file per sample (two for paired-end)
├── sample_B.fq
├── unknown.fa             reads that matched no sample
├── hopped.fa              dual-index runs only: components from different samples
├── run_report.json        machine-readable report
└── run_report.txt         human-readable report
```

The text report looks like this:

```
sabreur v1.0.0 run report
mode: single-end (single-index)
walltime: 0.063s

parameters:
  errors:         1

per-sample counts (total / exact / mismatched):
  sample_1.fastq                      11890      10654       1236
  sample_2.fastq                      11677      10461       1216
  ...

unknown/unmatched: 5023
total records:     100000
```

**Exact** means every barcode matched perfectly. **Mismatched** means the read
was assigned to the sample but only within your error tolerance.

## The safety check

Two barcodes that are too close can make a read tie between samples. sabreur
measures the distance between every pair of barcodes, using the same metric
as the run (Hamming, or edit distance with `--long-read`), and stops if any
pair is within twice your tolerance:

```
Error: Invalid barcode file 'barcodes.tsv'

Caused by:
    Barcode design is ambiguous at --errors 1: barcodes 'AAAA' and 'AAAC'
    (barcode column 1) are only 1 base(s) apart, so some read could tie
    between them. Lower --errors, redesign these barcodes, or pass
    `--allow-ambiguous-barcodes` to proceed anyway.
```

Reads that do tie are never guessed at: they go to `unknown`.

## Performance

Measured with [hyperfine](https://github.com/sharkdp/hyperfine) on a laptop,
using synthetic data: 2 million single-end reads of 150 bp over 8 samples,
and 150 thousand dual-index long reads of about 2 kb.

| Run | Time |
|-----|-----:|
| Short reads, uncompressed output | ~2 s |
| Short reads, zstd output (level 6) | 8 s |
| Short reads, gzip output (level 6) | 16 s |
| Short reads, bzip2 output (level 6) | 16 s |
| Short reads, xz output (level 6) | 222 s |
| Long reads, `--errors 1` or `3` | ~2.5 s |

Matching is a small fraction of the time: compression dominates. For the
fastest compressed output, use `zstd`. The scripts that generate the data
and run the benchmarks are in [`benchmark/`](benchmark/).

## Coming from v0.x?

v1.0 is a breaking release. The barcode file now needs a header row, ambiguous
barcode sets are rejected by default, and `--mismatch` is now `--errors`. See
the [changelog](CHANGELOG.md) for the full list.

## Contributing

Contributions are welcome under the
[Code of Conduct](https://github.com/Ebedthan/sabreur/blob/main/CODE_OF_CONDUCT.md).
Please open an [issue or pull request](https://github.com/Ebedthan/sabreur/issues).

## License

MIT.
