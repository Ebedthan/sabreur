#!/usr/bin/env python3
"""Generate synthetic FASTX datasets to benchmark sabreur.

Writes short/ and long/ into the CURRENT folder. Files that already exist
are not regenerated (delete a file or folder to force it).

  short/  Illumina-like, single-index, SE: 8 samples, 8bp barcodes at
          offset 0, 150bp reads. reads.fastq + reads.fastq.gz
  long/   Nanopore-like, dual-index, SE: 4 samples, 12bp barcodes (pairwise
          edit distance >= 7, so --max-edits up to 3 passes sabreur's
          barcode-separation check), ~2kb reads. reads.fasta

Usage: python3 generate_datasets.py [short_reads] [long_reads]
       (defaults: 2000000 150000)
"""
import gzip
import os
import shutil
import sys

import numpy as np

SEED = 42
rng = np.random.default_rng(SEED)
BASES = np.array(list("ACGT"))
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def rand_seq(n):
    return "".join(BASES[rng.integers(0, 4, size=n)])


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def mutate(seq, n_subs):
    seq = list(seq)
    for p in rng.choice(len(seq), size=min(n_subs, len(seq)), replace=False):
        seq[p] = [b for b in "ACGT" if b != seq[p]][rng.integers(0, 3)]
    return "".join(seq)


def indel(seq):
    pos = int(rng.integers(1, len(seq) - 1))
    if rng.random() < 0.5:
        return seq[:pos] + rand_seq(1) + seq[pos:]
    return seq[:pos] + seq[pos + 1:]


def levenshtein(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def design_barcodes(seed, n, length, min_dist):
    """n deterministic random barcodes, all pairs >= min_dist edits apart."""
    r = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        cand = "".join(BASES[r.integers(0, 4, size=length)])
        if all(levenshtein(cand, o) >= min_dist for o in out):
            out.append(cand)
    return out


def write_atomic(path, writer):
    """Write to path.part, rename when done, so an interrupted run never
    leaves a half-written file under the real name."""
    with open(path + ".part", "w") as f:
        writer(f)
    os.replace(path + ".part", path)


# ----------------------------------------------------------------- short --

def gen_short(n_reads):
    os.makedirs("short", exist_ok=True)
    barcodes = ["ACGTACGT", "TGCATGCA", "GGCCGGCC", "AATTAATT",
                "CCGGCCGG", "TTAATTAA", "ACACACAC", "TGTGTGTG"]
    with open("short/barcodes.tsv", "w") as f:
        f.write("barcode1\tsample1\n")
        for i, bc in enumerate(barcodes):
            f.write(f"{bc}\tsample_{i + 1}.fastq\n")

    if os.path.exists("short/reads.fastq"):
        print("short/reads.fastq exists -- skipping")
    else:
        print(f"generating short/reads.fastq ({n_reads:,} reads) ...", flush=True)
        read_len = 150
        body_len = read_len - len(barcodes[0])
        outcomes = rng.random(n_reads)
        sample_idx = rng.integers(0, len(barcodes), size=n_reads)
        qual = "I" * read_len

        def writer(f):
            buf = []
            for i in range(n_reads):
                r = outcomes[i]
                if r < 0.85:
                    seq = barcodes[sample_idx[i]] + rand_seq(body_len)
                elif r < 0.95:
                    seq = mutate(barcodes[sample_idx[i]], 1) + rand_seq(body_len)
                else:
                    seq = rand_seq(read_len)
                buf.append(f"@read{i}\n{seq}\n+\n{qual}\n")
                if len(buf) >= 50_000:
                    f.write("".join(buf))
                    buf = []
            f.write("".join(buf))

        write_atomic("short/reads.fastq", writer)

    if os.path.exists("short/reads.fastq.gz"):
        print("short/reads.fastq.gz exists -- skipping")
    else:
        print("compressing short/reads.fastq.gz ...", flush=True)
        with open("short/reads.fastq", "rb") as fin, \
                gzip.open("short/reads.fastq.gz.part", "wb", compresslevel=6) as fout:
            shutil.copyfileobj(fin, fout, 1 << 20)
        os.replace("short/reads.fastq.gz.part", "short/reads.fastq.gz")


# ------------------------------------------------------------------ long --

def gen_long(n_reads):
    os.makedirs("long", exist_ok=True)
    bc1s = design_barcodes(SEED + 100, 4, 12, 7)
    bc2s = design_barcodes(SEED + 200, 4, 12, 7)
    barcodes_text = "barcode1\tbarcode2\tsample1\n" + "".join(
        f"{bc1s[i]}\t{bc2s[i]}\tsample_{i + 1}.fasta\n" for i in range(4))

    # An older long/ dataset used barcodes that sabreur rejects at
    # --max-edits 2+. If the existing barcodes.tsv differs from the current
    # design, the reads were built for different barcodes: regenerate them.
    old = open("long/barcodes.tsv").read() if os.path.exists("long/barcodes.tsv") else None
    if os.path.exists("long/reads.fasta") and old == barcodes_text:
        print("long/reads.fasta exists -- skipping")
        return
    if os.path.exists("long/reads.fasta"):
        print("long/ was built with older barcodes -- regenerating")
    with open("long/barcodes.tsv", "w") as f:
        f.write(barcodes_text)

    print(f"generating long/reads.fasta ({n_reads:,} reads) ...", flush=True)
    lengths = np.clip(rng.normal(2000, 400, size=n_reads).astype(int), 500, None)
    outcomes = rng.random(n_reads)
    sample_idx = rng.integers(0, 4, size=n_reads)

    def writer(f):
        buf = []
        for i in range(n_reads):
            body = rand_seq(int(lengths[i]))
            bc1, bc2 = bc1s[sample_idx[i]], bc2s[sample_idx[i]]
            r = outcomes[i]
            if 0.75 <= r < 0.90:
                bc1, bc2 = indel(bc1), indel(bc2)
            if 0.90 <= r < 0.97:
                seq = bc1 + body + rand_seq(len(bc2))
            elif r >= 0.97:
                seq = revcomp(bc1 + body + bc2)
            else:
                seq = bc1 + body + bc2
            buf.append(f">read{i}\n{seq}\n")
            if len(buf) >= 5_000:
                f.write("".join(buf))
                buf = []
        f.write("".join(buf))

    write_atomic("long/reads.fasta", writer)


if __name__ == "__main__":
    n_short = int(sys.argv[1]) if len(sys.argv) > 1 else 2_000_000
    n_long = int(sys.argv[2]) if len(sys.argv) > 2 else 150_000
    for stale in ("short/reads.fastq.part", "short/reads.fastq.gz.part", "long/reads.fasta.part"):
        if os.path.exists(stale):
            os.remove(stale)  # leftover from an interrupted run
    gen_short(n_short)
    gen_long(n_long)
    print("done")
