"""GFF3 with only the GENCODE-basic transcripts, as VEP's --gencode_basic sees them.

fastVEP has no --gencode_basic; production's VEP runs with it. A transcript-level
feature (a feature whose Parent is a gene) is kept when its `tag` has `basic`;
its exons, CDS and UTRs go with it. Genes and other lines are kept.

usage: python3 oracle/fastvep/gff3_basic.py IN.gff3.gz | bgzip > OUT.gff3.gz
"""

import gzip
import sys


def attributes(col):
    return dict(kv.split("=", 1) for kv in col.split(";") if "=" in kv)


def main():
    dropped = set()
    kept = total = 0
    with gzip.open(sys.argv[1], "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                sys.stdout.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                sys.stdout.write(line)
                continue
            a = attributes(f[8])
            parent = a.get("Parent", "")
            if parent.startswith("gene:") and a.get("ID", "").startswith("transcript:"):
                total += 1
                if "basic" not in a.get("tag", "").split(","):
                    dropped.add(a["ID"])
                    continue
                kept += 1
            elif any(p in dropped for p in parent.split(",")):
                continue
            sys.stdout.write(line)
    print(f"{kept} of {total} transcripts kept (basic)", file=sys.stderr)


if __name__ == "__main__":
    main()
