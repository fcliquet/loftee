"""Choose the T2 panel: protein-coding GENCODE-basic transcripts of an Ensembl GFF3
that exercise the rule branches of docs/RULES.md, genome-wide.

Categories (up to the given number each, transcripts with CDS <= MAX_CDS bp,
drawn with SEED; a transcript can serve several categories):
  small_intron       an intron < 15 bp                         (SMALL_INTRON)
  intron_14_16       an intron of 14, 15 or 16 bp              (the boundary)
  noncanonical       an intron not GT..AG (GC-AG, AT-AC...)    (NON_CAN_SPLICE, GC_TO_GT_DONOR)
  single_exon        one exon                                  (SINGLE_EXON, 50-bp rule)
  short_last_exon    last coding exon with < 50 coding bp      (50-bp rule, END_TRUNC)
  stop_split         stop codon split across two exons         (last-exon detection)
  utr3_exons         >= 2 exons after the stop codon           (3UTR_SPLICE, GERP loop)
  utr5_introns       >= 1 intron before the start codon        (5UTR_SPLICE)
  phylocsf_unlikely  an exon with ANN_ORF < 0 < MAX_ORF        (PHYLOCSF_UNLIKELY_ORF)
  not_in_phylocsf    transcript absent from loftee.sql         (PHYLOCSF_TOO_SHORT)
  cds_nf             cds_start_NF or cds_end_NF in the GTF     (INCOMPLETE_CDS)
  sex_mito           on X, Y or MT                             (contig names)
  background         anything, half on each strand

usage: python3 select_t2.py GFF3.gz GTF.gz REF.fa loftee.sql SEED MAX_CDS > t2_transcripts.tsv
Output: transcript ID (unversioned), chromosome, strand, CDS length, categories.
"""

import gzip
import random
import re
import sqlite3
import sys
from collections import defaultdict

QUOTA = {
    "small_intron": 40, "intron_14_16": 20, "noncanonical": 40, "single_exon": 20,
    "short_last_exon": 30, "stop_split": 20, "utr3_exons": 30, "utr5_introns": 20,
    "phylocsf_unlikely": 40, "not_in_phylocsf": 20, "cds_nf": 30, "sex_mito": 20,
    "background": 100,
}


class Fasta:
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.index = {}
        with open(path + ".fai") as fai:
            for line in fai:
                n, length, off, lb, lw = line.split("\t")[:5]
                self.index[n] = (int(length), int(off), int(lb), int(lw))

    def name(self, chrom):
        for c in (chrom, "chr" + chrom, "chrM" if chrom == "MT" else chrom):
            if c in self.index:
                return c
        return None

    def fetch(self, name, start, end):
        _, off, lb, lw = self.index[name]
        out = []
        for p in range(start - 1, end):
            self.fh.seek(off + (p // lb) * lw + p % lb)
            out.append(self.fh.read(1).decode())
        return "".join(out).upper()


def attrs(field):
    return dict(kv.split("=", 1) for kv in field.strip().split(";") if "=" in kv)


def main():
    gff, gtf, ref, sql, seed, max_cds = sys.argv[1:7]
    seed, max_cds = int(seed), int(max_cds)
    tx = {}
    exons, cds = defaultdict(list), defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "mRNA":
                a = attrs(f[8])
                tags = a.get("tag", "")
                if a.get("biotype") == "protein_coding" and "basic" in tags.split(","):
                    tx[a["ID"]] = (f[0], f[6])
            elif f[2] in ("exon", "CDS"):
                parent = attrs(f[8])["Parent"]
                (exons if f[2] == "exon" else cds)[parent].append((int(f[3]), int(f[4])))

    nf = set()
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if '\ttranscript\t' in line and ("cds_start_NF" in line or "cds_end_NF" in line):
                m = re.search(r'transcript_id "([^"]+)"', line)
                if m:
                    nf.add(m.group(1))

    db = sqlite3.connect(sql)
    in_phylo = {r[0] for r in db.execute("SELECT DISTINCT transcript FROM phylocsf_summary")}
    unlikely = {r[0] for r in db.execute(
        "SELECT DISTINCT transcript FROM phylocsf_summary WHERE corresponding_orf_score < 0 AND max_score > 0")}

    fasta = Fasta(ref)
    cats = defaultdict(set)
    info = {}
    for tid, (chrom, strand) in tx.items():
        c = sorted(cds[tid])
        if not c:
            continue
        cds_len = sum(e - s + 1 for s, e in c)
        if cds_len > max_cds:
            continue
        ens = tid.split(":", 1)[1]
        info[tid] = (ens, chrom, strand, cds_len)
        ex = sorted(exons[tid])
        introns = [(e1 + 1, s2 - 1) for (s1, e1), (s2, e2) in zip(ex, ex[1:])]
        cds_lo, cds_hi = c[0][0], c[-1][1]
        if len(ex) == 1:
            cats["single_exon"].add(tid)
        if any(e - s + 1 < 15 for s, e in introns):
            cats["small_intron"].add(tid)
        if any(e - s + 1 in (14, 15, 16) for s, e in introns):
            cats["intron_14_16"].add(tid)
        # exons after the stop / introns before the start, in transcript direction
        if strand == "+":
            after_stop = [x for x in ex if x[0] > cds_hi]
            before_start = [i for i in introns if i[1] < cds_lo]
            last_cds = c[-1]
        else:
            after_stop = [x for x in ex if x[1] < cds_lo]
            before_start = [i for i in introns if i[0] > cds_hi]
            last_cds = c[0]
        if len(after_stop) >= 2:
            cats["utr3_exons"].add(tid)
        if before_start:
            cats["utr5_introns"].add(tid)
        if len(c) > 1 and last_cds[1] - last_cds[0] + 1 < 50:
            cats["short_last_exon"].add(tid)
        if len(c) > 1 and last_cds[1] - last_cds[0] + 1 < 3:
            cats["stop_split"].add(tid)
        if ens in unlikely:
            cats["phylocsf_unlikely"].add(tid)
        if ens not in in_phylo:
            cats["not_in_phylocsf"].add(tid)
        if ens in nf:
            cats["cds_nf"].add(tid)
        if chrom in ("X", "Y", "MT"):
            cats["sex_mito"].add(tid)
        cats["background"].add(tid)

    # non-canonical motifs: only test candidates already eligible, to limit reads
    rng = random.Random(seed)
    pool = sorted(info)
    rng.shuffle(pool)
    for tid in pool:
        if len(cats["noncanonical"]) >= QUOTA["noncanonical"] * 3:
            break
        chrom, strand = tx[tid]
        name = fasta.name(chrom)
        if name is None:
            continue
        ex = sorted(exons[tid])
        for (s1, e1), (s2, e2) in zip(ex, ex[1:]):
            if s2 - e1 - 1 < 4:
                continue
            a, b = fasta.fetch(name, e1 + 1, e1 + 2), fasta.fetch(name, s2 - 2, s2 - 1)
            if strand == "-":
                comp = str.maketrans("ACGT", "TGCA")
                a, b = b.translate(comp)[::-1], a.translate(comp)[::-1]
            if (a, b) != ("GT", "AG"):
                cats["noncanonical"].add(tid)
                break

    chosen = defaultdict(set)
    for cat, quota in QUOTA.items():
        members = sorted(cats[cat])
        if cat == "background":
            plus = [t for t in members if tx[t][1] == "+"]
            minus = [t for t in members if tx[t][1] == "-"]
            pick = rng.sample(plus, min(quota // 2, len(plus))) + rng.sample(minus, min(quota - quota // 2, len(minus)))
        else:
            pick = rng.sample(members, min(quota, len(members)))
        for t in pick:
            chosen[t].add(cat)
    print("transcript\tchrom\tstrand\tcds_len\tcategories")
    for t in sorted(chosen, key=lambda t: (info[t][1], info[t][0])):
        ens, chrom, strand, cds_len = info[t]
        print(f"{ens}\t{chrom}\t{strand}\t{cds_len}\t{','.join(sorted(chosen[t]))}")
    for cat in QUOTA:
        print(f"# {cat}: {len(cats[cat])} eligible, {sum(cat in c for c in chosen.values())} chosen", file=sys.stderr)


if __name__ == "__main__":
    main()
