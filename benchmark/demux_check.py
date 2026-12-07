#!/usr/bin/env python3
"""Check sabreur's demultiplexing, three ways. Standard library only.

  simulate     Make a Nanopore-like FASTQ with known truth (the true sample is
               written in every read ID) plus a matching barcode file.
  score        Score a sabreur output folder against that truth: precision,
               recall, wrong-sample and missed reads.
  concordance  For REAL data: compare a sabreur output folder with a Dorado
               (or Guppy) demux folder, read by read. No truth needed.

Typical use (run in an empty folder):

  python3 demux_check.py simulate sim --reads 100000 --error 0.06
  sabreur sim/barcodes.tsv sim/reads.fastq -o sim/out --long-read -e 2 --force -q
  python3 demux_check.py score sim/out

  # Real data: name the samples barcode01.fastq, barcode02.fastq, ... in the
  # barcode file so the names line up with Dorado's barcode01, barcode02, ...
  sabreur my_barcodes.tsv reads.fastq -o real/sabreur --long-read --force -q
  dorado demux --kit-name SQK-NBD114-24 --output-dir real/dorado reads.fastq
  python3 demux_check.py concordance real/sabreur real/dorado
"""
import argparse
import collections
import glob
import gzip
import os
import random
import re
import sys

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def design_barcodes(rng, n, length, min_dist):
    out = []
    while len(out) < n:
        cand = rand_seq(rng, length)
        if all(edit_distance(cand, o) >= min_dist for o in out):
            out.append(cand)
    return out


def add_errors(rng, seq, rate):
    """Substitutions, insertions and deletions, in equal parts."""
    out = []
    for base in seq:
        r = rng.random()
        if r < rate / 3:  # substitution
            out.append(rng.choice([b for b in "ACGT" if b != base]))
        elif r < 2 * rate / 3:  # insertion
            out.append(base + rng.choice("ACGT"))
        elif r < rate:  # deletion
            continue
        else:
            out.append(base)
    return "".join(out)


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_ids(path):
    """First word of each FASTQ/FASTA header in the file."""
    ids = []
    with open_text(path) as f:
        first = f.read(1)
        f.seek(0)
        if first == "@":  # FASTQ
            for i, line in enumerate(f):
                if i % 4 == 0:
                    ids.append(line[1:].split()[0])
        else:  # FASTA
            for line in f:
                if line.startswith(">"):
                    ids.append(line[1:].split()[0])
    return ids


# ---------------------------------------------------------------- simulate --
def simulate(args):
    rng = random.Random(args.seed)
    os.makedirs(args.outdir, exist_ok=True)
    barcodes = design_barcodes(rng, args.samples, args.barcode_len, args.min_dist)
    names = [f"sample_{i + 1:02d}" for i in range(args.samples)]

    with open(os.path.join(args.outdir, "barcodes.tsv"), "w") as f:
        f.write("barcode1\tsample1\n")
        for bc, name in zip(barcodes, names):
            f.write(f"{bc}\t{name}.fastq\n")

    left_flank, right_flank = "AAGGTTAA", "CAGCACCT"  # made-up, only to give barcodes an offset
    with open(os.path.join(args.outdir, "reads.fastq"), "w") as out:
        for i in range(args.reads):
            body = rand_seq(rng, max(200, int(rng.gauss(args.read_len, args.read_len / 5))))
            if rng.random() < args.junk:  # no barcode at all
                seq, truth = body, "none"
            else:
                k = rng.randrange(args.samples)
                bc = barcodes[k]
                truth = names[k]
                start = add_errors(rng, left_flank + bc + right_flank, args.error)
                end = add_errors(rng, revcomp(right_flank + bc + left_flank), args.error)
                if rng.random() < args.both_ends:
                    seq = start + body + end
                elif rng.random() < 0.5:
                    seq = start + body
                else:
                    seq = body + end
                if rng.random() < 0.5:
                    seq = revcomp(seq)
            out.write(f"@read{i}_{truth}\n{seq}\n+\n{'I' * len(seq)}\n")
    print(f"wrote {args.outdir}/barcodes.tsv and {args.outdir}/reads.fastq "
          f"({args.reads:,} reads, {args.samples} samples, error {args.error:.0%})")


# ------------------------------------------------------------------- score --
def score(args):
    files = [p for p in glob.glob(os.path.join(args.outdir, "*"))
             if re.search(r"\.(fastq|fq|fasta|fa)(\.\w+)?$", p)]
    assigned = {}  # read id -> bucket name
    for path in files:
        bucket = re.sub(r"\.(fastq|fq|fasta|fa)(\.\w+)?$", "", os.path.basename(path))
        for rid in read_ids(path):
            assigned[rid] = bucket

    c = collections.Counter()
    confusion = collections.Counter()
    for rid, bucket in assigned.items():
        truth = rid.split("_", 1)[1] if "_" in rid else "?"
        c["total"] += 1
        confusion[(truth, bucket)] += 1
    # Every read is in exactly one output file, so `assigned` covers all reads.
    for (truth, bucket), n in confusion.items():
        if truth == "none":
            c["junk"] += n
            c["junk_assigned" if bucket not in ("unknown", "hopped") else "junk_rejected"] += n
        else:
            c["with_barcode"] += n
            if bucket == truth:
                c["correct"] += n
            elif bucket in ("unknown", "hopped"):
                c["missed_" + bucket] += n
            else:
                c["wrong_sample"] += n

    called = c["correct"] + c["wrong_sample"] + c["junk_assigned"]
    print(f"reads:                    {c['total']:>9,}")
    print(f"  with a real barcode:    {c['with_barcode']:>9,}")
    print(f"  no barcode (junk):      {c['junk']:>9,}")
    print(f"assigned correctly:       {c['correct']:>9,}")
    print(f"assigned to wrong sample: {c['wrong_sample']:>9,}")
    print(f"junk given a sample:      {c['junk_assigned']:>9,}")
    print(f"missed (unknown):         {c['missed_unknown']:>9,}")
    print(f"missed (hopped):          {c['missed_hopped']:>9,}")
    if called:
        print(f"precision (of reads given a sample): {c['correct'] / called:.4%}")
    if c["with_barcode"]:
        print(f"recall (of reads with a barcode):    {c['correct'] / c['with_barcode']:.4%}")


# ------------------------------------------------------------- concordance --
def bucket_map(folder):
    """read id -> barcode key (barcodeNN), or 'unclassified'."""
    m = {}
    for path in glob.glob(os.path.join(folder, "*")):
        if not re.search(r"\.(fastq|fq)(\.gz)?$", path):
            continue
        hit = re.search(r"barcode\d+", os.path.basename(path))
        key = hit.group(0) if hit else "unclassified"
        for rid in read_ids(path):
            m[rid] = key
    return m


def concordance(args):
    a, b = bucket_map(args.sabreur_dir), bucket_map(args.other_dir)
    ids = set(a) | set(b)
    c = collections.Counter()
    disagreements = collections.Counter()
    for rid in ids:
        x, y = a.get(rid, "absent"), b.get(rid, "absent")
        xs, ys = x in ("unclassified", "absent"), y in ("unclassified", "absent")
        if xs and ys:
            c["both unassigned"] += 1
        elif x == y:
            c["same sample"] += 1
        elif ys:
            c["only sabreur assigned"] += 1
        elif xs:
            c["only other tool assigned"] += 1
        else:
            c["different samples"] += 1
            disagreements[(x, y)] += 1
    total = len(ids)
    for k in ("same sample", "different samples", "only sabreur assigned",
              "only other tool assigned", "both unassigned"):
        print(f"{k:<26}{c[k]:>10,}  {c[k] / total:>8.2%}")
    if disagreements:
        print("\nmost common disagreements (sabreur -> other):")
        for (x, y), n in disagreements.most_common(10):
            print(f"  {x} -> {y}: {n:,}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("simulate")
    s.add_argument("outdir")
    s.add_argument("--reads", type=int, default=100_000)
    s.add_argument("--samples", type=int, default=12)
    s.add_argument("--barcode-len", type=int, default=24)
    s.add_argument("--min-dist", type=int, default=9, help="minimum edit distance between barcodes")
    s.add_argument("--read-len", type=int, default=1500)
    s.add_argument("--error", type=float, default=0.06, help="error rate in barcode regions")
    s.add_argument("--both-ends", type=float, default=0.7, help="share of reads with a barcode at both ends")
    s.add_argument("--junk", type=float, default=0.05, help="share of reads with no barcode")
    s.add_argument("--seed", type=int, default=1)
    s.set_defaults(fn=simulate)

    s = sub.add_parser("score")
    s.add_argument("outdir", help="sabreur output folder")
    s.set_defaults(fn=score)

    s = sub.add_parser("concordance")
    s.add_argument("sabreur_dir")
    s.add_argument("other_dir", help="Dorado/Guppy demux output folder")
    s.set_defaults(fn=concordance)

    args = p.parse_args()
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
