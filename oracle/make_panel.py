"""Exhaustive test VCF for the oracle (test set T2/T4).

For each chosen protein-coding transcript of an Ensembl GFF3: every SNV (three
alts), every 1-bp deletion and one 1-bp insertion at every coding base and at
the essential splice bases (intronic +1/+2 and -1/-2 of every intron). The VCF
uses the reference FASTA's own contig names (with or without `chr`), and REF
comes from that FASTA.

usage:
  python3 make_panel.py GFF3.gz REF.fa CHROMS N_TRANSCRIPTS SEED > panel.vcf
  e.g. make_panel.py Homo_sapiens.GRCh38.112.gff3.gz GRCh38.fasta 21,22 20 1
Transcripts are drawn among Ensembl-canonical protein-coding ones, half on each
strand, plus single-exon ones (a fifth of N, at least 2).
"""

import gzip
import random
import sys
from collections import defaultdict


class Fasta:
    """Minimal random access to an uncompressed FASTA with a .fai index."""

    def __init__(self, path):
        self.fh = open(path, "rb")
        self.index = {}
        with open(path + ".fai") as fai:
            for line in fai:
                name, length, offset, linebases, linewidth = line.split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(linebases), int(linewidth))

    def name_for(self, chrom):
        for candidate in (chrom, "chr" + chrom, chrom.removeprefix("chr")):
            if candidate in self.index:
                return candidate
        raise KeyError(chrom)

    def fetch(self, name, start, end):
        """1-based closed interval."""
        length, offset, linebases, linewidth = self.index[name]
        out = []
        for pos in range(start - 1, end):
            self.fh.seek(offset + (pos // linebases) * linewidth + pos % linebases)
            out.append(self.fh.read(1).decode())
        return "".join(out).upper()


def attributes(field):
    return dict(kv.split("=", 1) for kv in field.strip().split(";") if "=" in kv)


def main():
    gff, ref, chroms, n, seed = sys.argv[1:6]
    chroms, n, seed = set(chroms.split(",")), int(n), int(seed)
    tx = {}
    exons, cds = defaultdict(list), defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] not in chroms:
                continue
            a = attributes(f[8])
            if f[2] == "mRNA" and a.get("biotype") == "protein_coding" and "Ensembl_canonical" in a.get("tag", ""):
                tx[a["ID"]] = (f[0], f[6], a["ID"].split(":", 1)[1])
            elif f[2] == "exon":
                exons[a["Parent"]].append((int(f[3]), int(f[4])))
            elif f[2] == "CDS":
                cds[a["Parent"]].append((int(f[3]), int(f[4])))
    rng = random.Random(seed)
    ids = sorted(t for t in tx if cds[t])
    single = [t for t in ids if len(exons[t]) == 1]
    single = rng.sample(single, min(len(single), max(2, n // 5)))
    plus = [t for t in ids if tx[t][1] == "+" and t not in single]
    minus = [t for t in ids if tx[t][1] == "-" and t not in single]
    chosen = single + rng.sample(plus, min(n // 2, len(plus))) + rng.sample(minus, min(n - n // 2, len(minus)))

    fasta = Fasta(ref)
    sites = set()
    for t in chosen:
        chrom = tx[t][0]
        for s, e in cds[t]:
            sites.update((chrom, p) for p in range(s, e + 1))
        ex = sorted(exons[t])
        for (s1, e1), (s2, e2) in zip(ex, ex[1:]):
            sites.update((chrom, p) for p in (e1 + 1, e1 + 2, s2 - 2, s2 - 1))

    print("##fileformat=VCFv4.2")
    for c in sorted({c for c, _ in sites}):
        name = fasta.name_for(c)
        print(f"##contig=<ID={name},length={fasta.index[name][0]}>")
    print(f"##loftee_panel=transcripts:{','.join(tx[t][2] for t in chosen)}")
    print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    for chrom, pos in sorted(sites, key=lambda s: (s[0], s[1])):
        name = fasta.name_for(chrom)
        base, nxt = fasta.fetch(name, pos, pos + 1)
        if base not in "ACGT":
            continue
        for alt in "ACGT":
            if alt != base:
                print(f"{name}\t{pos}\t.\t{base}\t{alt}\t.\t.\t.")
        if nxt in "ACGT":
            print(f"{name}\t{pos}\t.\t{base}{nxt}\t{base}\t.\t.\t.")
        print(f"{name}\t{pos}\t.\t{base}\t{base}A\t.\t.\t.")
    print(f"# {len(chosen)} transcripts, {len(sites)} sites", file=sys.stderr)


if __name__ == "__main__":
    main()
