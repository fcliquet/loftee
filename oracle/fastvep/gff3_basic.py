"""GFF3 with only the GENCODE-basic transcripts, as VEP's --gencode_basic sees them
(or the transcripts with another tag: --tag Ensembl_canonical, --tag MANE_Select).

fastVEP has no --gencode_basic; production's VEP runs with it. A transcript-level
feature is kept when its `tag` has the tag (default `basic`); its exons, CDS, UTRs
and codons go with it. Genes and other lines are kept. Reads Ensembl's GFF3 (a
transcript is `ID=transcript:...;Parent=gene:...`) and GENCODE's (a `transcript`
feature, `ID=ENST...`).

usage: python3 oracle/fastvep/gff3_basic.py [--tag TAG] IN.gff3.gz | bgzip > OUT.gff3.gz
"""

import gzip
import sys


def attributes(col):
    return dict(kv.split("=", 1) for kv in col.split(";") if "=" in kv)


def is_transcript(ftype, a):
    if a.get("ID", "").startswith("transcript:") and a.get("Parent", "").startswith("gene:"):
        return True  # Ensembl
    return ftype == "transcript" and "transcript_id" in a  # GENCODE


def main():
    args = sys.argv[1:]
    tag = "basic"
    if args[:1] == ["--tag"]:
        tag, args = args[1], args[2:]
    dropped = set()
    kept = total = 0
    with gzip.open(args[0], "rt") as fh:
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
            if is_transcript(f[2], a):
                total += 1
                if tag not in a.get("tag", "").split(","):
                    dropped.add(a["ID"])
                    continue
                kept += 1
            elif any(p in dropped for p in parent.split(",")):
                continue
            sys.stdout.write(line)
    print(f"{kept} of {total} transcripts kept ({tag})", file=sys.stderr)


if __name__ == "__main__":
    main()
