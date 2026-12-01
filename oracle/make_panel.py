"""Exhaustive test VCF for the oracle (test set T2/T4).

For each chosen protein-coding transcript of an Ensembl GFF3: every SNV (three
alts), every 1-bp deletion and one 1-bp insertion at every coding base and at
the essential splice bases (intronic +1/+2 and -1/-2 of every intron). The VCF
uses the reference FASTA's own contig names (with or without `chr`), and REF
comes from that FASTA.

usage:
  python3 make_panel.py GFF3.gz REF.fa CHROMS N_TRANSCRIPTS SEED [TAG] > panel.vcf
  python3 make_panel.py GFF3.gz REF.fa @LIST.tsv 0 0 > panel.vcf
  e.g. make_panel.py Homo_sapiens.GRCh38.112.gff3.gz GRCh38.fasta 21,22 20 1
With CHROMS, transcripts are drawn among Ensembl-canonical protein-coding ones,
half on each strand, plus single-exon ones (a fifth of N, at least 2); TAG
picks another tag than Ensembl_canonical (`basic` for Ensembl 87, GRCh37,
which has no canonical tag). With
@LIST.tsv (first column: unversioned transcript IDs, header line allowed, e.g.
select_t2.py's output), exactly those transcripts are used, on any chromosome.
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
        """The FASTA's name for an Ensembl contig: 1 -> chr1, MT -> chrM,
        KI270728.1 -> chrUn_KI270728v1 or chr<N>_KI270728v1_random/_alt."""
        for candidate in (chrom, "chr" + chrom, chrom.removeprefix("chr"),
                          "chrM" if chrom == "MT" else chrom):
            if candidate in self.index:
                return candidate
        if "." in chrom:
            acc = chrom.replace(".", "v")
            for name in self.index:
                if name.split("_")[1:2] == [acc]:
                    return name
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
    tag = sys.argv[6] if len(sys.argv) > 6 else "Ensembl_canonical"
    listed = None
    if chroms.startswith("@"):
        with open(chroms[1:]) as fh:
            listed = {line.split("\t")[0].strip() for line in fh if line.startswith("ENST")}
        chroms = None
    else:
        chroms = set(chroms.split(","))
    n, seed = int(n), int(seed)
    tx = {}
    exons, cds = defaultdict(list), defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or (chroms is not None and f[0] not in chroms):
                continue
            a = attributes(f[8])
            if f[2] == "mRNA" and a.get("biotype") == "protein_coding":
                ens = a["ID"].split(":", 1)[1]
                if listed is not None and ens in listed:
                    tx[a["ID"]] = (f[0], f[6], ens)
                elif listed is None and tag in a.get("tag", "").split(","):
                    tx[a["ID"]] = (f[0], f[6], ens)
            elif f[2] == "exon":
                exons[a["Parent"]].append((int(f[3]), int(f[4])))
            elif f[2] == "CDS":
                cds[a["Parent"]].append((int(f[3]), int(f[4])))
    rng = random.Random(seed)
    ids = sorted(t for t in tx if cds[t])
    if listed is not None:
        missing = listed - {tx[t][2] for t in ids}
        if missing:
            print(f"# {len(missing)} listed transcripts not found: {sorted(missing)[:5]}", file=sys.stderr)
    single = [t for t in ids if len(exons[t]) == 1]
    single = rng.sample(single, min(len(single), max(2, n // 5)))
    plus = [t for t in ids if tx[t][1] == "+" and t not in single]
    minus = [t for t in ids if tx[t][1] == "-" and t not in single]
    if listed is not None:
        chosen = ids
    else:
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
    for c in sorted({c for c, _ in sites}, key=lambda c: (0, int(c)) if c.isdigit() else (1, c)):
        name = fasta.name_for(c)
        print(f"##contig=<ID={name},length={fasta.index[name][0]}>")
    print(f"##loftee_panel=transcripts:{len(chosen)}")
    print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    def chrom_order(c):
        return (0, int(c)) if c.isdigit() else (1, c)

    for chrom, pos in sorted(sites, key=lambda s: (chrom_order(s[0]), s[1])):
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
