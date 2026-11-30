"""ANC_ALLELE targets: SNVs that restore the ancestral base at essential splice
sites (intronic +1/+2, -1/-2) of every protein-coding transcript of an Ensembl
GFF3. Every such SNV is a splice LoF whose alt equals the ancestral allele, so
upstream LOFTEE (with samtools) must call ANC_ALLELE on it.

usage: python3 make_anc_targets.py GFF3.gz REF.fa ANCESTOR.fa.gz WORKDIR > anc_targets.vcf
Needs samtools on PATH (bgzip FASTA access).
"""

import gzip
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def faidx(fasta, regions, workdir, name):
    path = Path(workdir) / f"{name}.regions.txt"
    path.write_text("".join(f"{r}\n" for r in regions))
    out = subprocess.run(["samtools", "faidx", "-r", str(path), fasta],
                         check=True, capture_output=True, text=True).stdout
    return [line.upper() for line in out.splitlines() if not line.startswith(">")]


def main():
    gff, ref, anc, workdir = sys.argv[1:5]
    tx, ex = set(), defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].strip().split(";") if "=" in kv)
            if f[2] == "mRNA" and a.get("biotype") == "protein_coding":
                tx.add(a["ID"])
            elif f[2] == "exon":
                ex[a["Parent"]].append((f[0], int(f[3]), int(f[4])))
    pos = set()
    for t in tx:
        e = sorted(ex[t], key=lambda x: x[1])
        for (c, s1, e1), (_, s2, e2) in zip(e, e[1:]):
            if c in [str(i) for i in range(1, 23)] + ["X", "Y"]:
                pos.update((c, p) for p in (e1 + 1, e1 + 2, s2 - 2, s2 - 1))
    order = sorted(pos, key=lambda x: (int(x[0]) if x[0].isdigit() else 100 + ord(x[0][0]), x[1]))
    refs = faidx(ref, [f"chr{c}:{p}-{p}" for c, p in order], workdir, "ref")
    ancs = faidx(anc, [f"{c}:{p}-{p}" for c, p in order], workdir, "anc")
    print("##fileformat=VCFv4.2")
    print("##loftee_anc_targets=essential splice SNVs restoring the ancestral base")
    with open(ref + ".fai") as fai:
        for line in fai:
            name, length = line.split("\t")[:2]
            if name.removeprefix("chr") in {c for c, _ in order}:
                print(f"##contig=<ID={name},length={length}>")
    print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    n = 0
    for (c, p), r, a in zip(order, refs, ancs):
        if r in ("A", "C", "G", "T") and a in ("A", "C", "G", "T") and r != a:
            print(f"chr{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.")
            n += 1
    print(f"# {len(order)} splice positions, {n} with a derived reference base", file=sys.stderr)


if __name__ == "__main__":
    main()
