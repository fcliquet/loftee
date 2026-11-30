"""T1 seed cases: real oracle rows covering each rule branch of docs/RULES.md.

For every branch (each filter, flag and info key, 50_BP_RULE PASS/FAIL, each LoF
consequence, HC/LC), picks up to K rows per (strand, variant class) from golden
.lof.tsv.gz files, with their expected LoF fields. Also lists the branches no
row reaches, which the next panels must target.

usage: python3 t1_seeds.py OUT.tsv K GOLDEN_PREFIX [GOLDEN_PREFIX ...]
  GOLDEN_PREFIX: e.g. oracle/golden/panel_chr21_22 (reads .lof and .transcripts)
"""

import gzip
import sys
from collections import defaultdict

BRANCHES = {
    "filter": ["END_TRUNC", "EXON_INTRON_UNDEF", "INCOMPLETE_CDS", "SMALL_INTRON",
               "GC_TO_GT_DONOR", "5UTR_SPLICE", "3UTR_SPLICE", "ANC_ALLELE"],
    "flag": ["NO_EXON_NUMBER", "SINGLE_EXON", "PHYLOCSF_WEAK", "PHYLOCSF_UNLIKELY_ORF",
             "NON_CAN_SPLICE", "NAGNAG_SITE"],
    "info": ["PERCENTILE", "GERP_DIST", "BP_DIST", "DIST_FROM_LAST_EXON", "50_BP_RULE:PASS",
             "50_BP_RULE:FAIL", "PHYLOCSF_TOO_SHORT", "ANN_ORF", "MAX_ORF", "INTRON_SIZE"],
    "consequence": ["stop_gained", "frameshift_variant", "splice_donor_variant",
                    "splice_acceptor_variant"],
    "confidence": ["HC", "LC"],
}


def vclass(key):
    _, _, ref, alt = key.split(":")
    if len(ref) == len(alt) == 1:
        return "snv"
    return "ins" if len(alt) > len(ref) else "del"


def hits(row, kind, name):
    if kind == "filter":
        return name in row["LoF_filter"].split("&")
    if kind == "flag":
        return name in row["LoF_flags"].split("&")
    if kind == "info":
        items = row["LoF_info"].split("&")
        return name in items if ":" in name else any(i.split(":")[0] == name for i in items)
    if kind == "consequence":
        return name in row["Consequence"].split("&")
    return row["LoF"] == name


def main():
    out, k, prefixes = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    picked = defaultdict(list)
    for prefix in prefixes:
        strand = {}
        with gzip.open(prefix + ".transcripts.tsv.gz", "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                strand[r["transcript"]] = r["strand"]
        with gzip.open(prefix + ".lof.tsv.gz", "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                row = dict(zip(head, line.rstrip("\n").split("\t")))
                s = strand.get(row["Feature"].split(".")[0], "?")
                vc = vclass(row["key"])
                for kind, names in BRANCHES.items():
                    for name in names:
                        cell = (kind, name, s, vc)
                        if len(picked[cell]) < k and hits(row, kind, name):
                            picked[cell].append(row)
    with open(out, "w") as fh:
        fh.write("kind\tbranch\tstrand\tclass\tkey\tFeature\tConsequence\tEXON\tINTRON\t"
                 "CDS_position\tLoF\tLoF_filter\tLoF_flags\tLoF_info\n")
        for (kind, name, s, vc), rows in sorted(picked.items()):
            for r in rows:
                fh.write("\t".join([kind, name, s, vc] + [r[c] for c in (
                    "key", "Feature", "Consequence", "EXON", "INTRON", "CDS_position",
                    "LoF", "LoF_filter", "LoF_flags", "LoF_info")]) + "\n")
    print("branch\t" + "\t".join(f"{s}{vc}" for s in ("1", "-1") for vc in ("snv", "del", "ins")))
    for kind, names in BRANCHES.items():
        for name in names:
            cells = [len(picked[(kind, name, s, vc)]) for s in ("1", "-1") for vc in ("snv", "del", "ins")]
            mark = "  <- not reached" if sum(cells) == 0 else ""
            print(f"{kind}:{name}\t" + "\t".join(map(str, cells)) + mark)


if __name__ == "__main__":
    main()
