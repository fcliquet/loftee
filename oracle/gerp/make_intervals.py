"""Intervals for gerp_probe.pl: real exon intervals from an Ensembl GFF3, forward,
reversed (as LOFTEE passes them on the minus strand) and partial, plus fixed
lengths from 1 bp to 20 kb.

usage: python3 make_intervals.py GFF3.gz [n_exons] > intervals.tsv
"""
import gzip
import random
import sys

gff, n = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 300
random.seed(1)
exons = []
with gzip.open(gff, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if len(f) > 8 and f[2] == "exon" and f[0] in {"1", "2", "17", "X"}:
            exons.append((f[0], int(f[3]), int(f[4])))
exons = random.sample(sorted(set(exons)), n)
out = []
for chrom, s, e in exons:
    out.append((chrom, s, e))
    out.append((chrom, e, s))
    if e - s > 10:
        m = random.randint(s, e)
        out.append((chrom, m, e))
        out.append((chrom, m, s))
for length in (1, 2, 3, 10, 30, 50, 100, 150, 200, 300, 500, 1000, 2000, 5000, 20000):
    start = 155_235_000
    out.append(("1", start, start + length - 1))
    out.append(("1", start + length - 1, start))
for chrom, a, b in out:
    print(f"{chrom}\t{a}\t{b}")
