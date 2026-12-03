#!/usr/bin/env bash
# Benchmark sabreur against the synthetic datasets from
# generate_datasets.py, to see where time actually goes before deciding
# what (if anything) to parallelize.
#
# Run it from the folder that contains short/ and long/. Each of the three
# benchmark groups writes a markdown report in the current folder; if that
# .md file already exists, the group is skipped.
#
# Usage:
#   python3 generate_datasets.py        # writes short/ and long/ here
#   BIN=/path/to/target/release/sabreur ./run_benchmarks.sh
set -euo pipefail

BIN="${BIN:-$(pwd)/../sabreur/target/release/sabreur}"
if ! command -v hyperfine >/dev/null; then
  echo "hyperfine not found -- install it first (e.g. 'cargo install hyperfine' or your package manager)." >&2
  exit 1
fi
if [ ! -x "$BIN" ]; then
  echo "sabreur binary not found at $BIN -- set BIN=/path/to/target/release/sabreur" >&2
  exit 1
fi
echo "Using binary: $BIN"
echo

# --- 1. Short reads: does output compression dominate? ---------------------
echo "### Short-read SE: plain input, varying output compression"
if [ -f short_compression.md ]; then
  echo "short_compression.md exists -- skipping"
else
  hyperfine --warmup 1 --runs 5 \
    --prepare "rm -rf /tmp/bench_out" \
    -n "no compression"   "$BIN short/barcodes.tsv short/reads.fastq --output /tmp/bench_out --force --quiet" \
    -n "gz (level 6)"     "$BIN short/barcodes.tsv short/reads.fastq --output /tmp/bench_out --force --quiet --format gz --level 6" \
    -n "bz2 (level 6)"    "$BIN short/barcodes.tsv short/reads.fastq --output /tmp/bench_out --force --quiet --format bz2 --level 6" \
    -n "xz (level 6)"     "$BIN short/barcodes.tsv short/reads.fastq --output /tmp/bench_out --force --quiet --format xz --level 6" \
    -n "zstd (level 6)"   "$BIN short/barcodes.tsv short/reads.fastq --output /tmp/bench_out --force --quiet --format zst --level 6" \
    --export-markdown short_compression.md
fi

echo
echo "### Short-read SE: plain vs gzipped input (decompression cost)"
if [ -f short_input_format.md ]; then
  echo "short_input_format.md exists -- skipping"
else
  hyperfine --warmup 1 --runs 5 \
    --prepare "rm -rf /tmp/bench_out" \
    -n "plain input"  "$BIN short/barcodes.tsv short/reads.fastq --output /tmp/bench_out --force --quiet" \
    -n "gz input"      "$BIN short/barcodes.tsv short/reads.fastq.gz --output /tmp/bench_out --force --quiet" \
    --export-markdown short_input_format.md
fi

# --- 2. Long reads: edit-distance matching cost -----------------------------
echo
echo "### Long-read (--long-read) dual-index: matching-mode cost"
if [ -f long_matching.md ]; then
  echo "long_matching.md exists -- skipping"
else
  hyperfine --warmup 1 --runs 5 \
    --prepare "rm -rf /tmp/bench_out" \
    -n "long-read, errors=1" "$BIN long/barcodes.tsv long/reads.fasta --output /tmp/bench_out --force --quiet --long-read --errors 1" \
    -n "long-read, errors=3" "$BIN long/barcodes.tsv long/reads.fasta --output /tmp/bench_out --force --quiet --long-read --errors 3" \
    --export-markdown long_matching.md
fi

echo
echo "Done. Reports: short_compression.md, short_input_format.md, long_matching.md"
