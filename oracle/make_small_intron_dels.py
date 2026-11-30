"""Test VCF for SMALL_INTRON: deletions spanning the tiny introns.

In Ensembl 112, the only introns under min_intron_size (15 bp) of protein-coding
GENCODE-basic transcripts are 1-5 bp (reference gaps, 41 of them). VEP gives
SNVs, 1-bp deletions and insertions inside them coding_sequence_variant, and
calls the flanking exonic bases splice_donor/acceptor with an EXON number, so
LOFTEE's SMALL_INTRON never fires on the T2 panel. This writes every deletion
of 2-12 bp that overlaps such an intron and at least one flanking exon base,
the only LoF-shaped variants left that can carry the intron's number.

usage: python3 make_small_intron_dels.py GFF3.gz REF.fa > small_intron_dels.vcf
"""

import gzip
import sys
from collections import defaultdict

from make_panel import Fasta, attributes


def main():
    gff, ref = sys.argv[1:3]
    ok, exons = {}, defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = attributes(f[8])
            if f[2] == "mRNA" and a.get("biotype") == "protein_coding" \
                    and "basic" in a.get("tag", "").split(","):
                ok[a["ID"]] = f[0]
            elif f[2] == "exon":
                exons[a["Parent"]].append((int(f[3]), int(f[4])))
    introns = set()
    for t, chrom in ok.items():
        ex = sorted(exons[t])
        for (s1, e1), (s2, e2) in zip(ex, ex[1:]):
            if 0 < s2 - e1 - 1 < 15:
                introns.add((chrom, e1 + 1, s2 - 1))
    fasta = Fasta(ref)
    records = set()
    for chrom, lo, hi in introns:
        name = fasta.name_for(chrom)
        for length in range(2, 13):
            # deleted bases [start, start+length-1]; VCF POS is the base before
            for start in range(lo - length + 1, hi + 2):
                end = start + length - 1
                if end < lo or start > hi:
                    continue
                if start >= lo and end <= hi:
                    continue  # inside the intron only
                seq = fasta.fetch(name, start - 1, end)
                if set(seq) <= set("ACGT"):
                    records.add((chrom, name, start - 1, seq, seq[0]))
    print("##fileformat=VCFv4.2")
    for c in sorted({(r[0], r[1]) for r in records}, key=lambda c: (0, int(c[0])) if c[0].isdigit() else (1, c[0])):
        print(f"##contig=<ID={c[1]},length={fasta.index[c[1]][0]}>")
    print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    for chrom, name, pos, r, a in sorted(records, key=lambda r: ((0, int(r[0])) if r[0].isdigit() else (1, r[0]), r[2], len(r[3]))):
        print(f"{name}\t{pos}\t.\t{r}\t{a}\t.\t.\t.")
    print(f"# {len(introns)} introns < 15 bp, {len(records)} deletions", file=sys.stderr)


if __name__ == "__main__":
    main()
