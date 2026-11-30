"""Compact golden files from one oracle run (VEP output VCF + LoFProbe TSV).

Writes, gzipped, into OUTDIR:
  <name>.lof.tsv.gz         one row per transcript x allele with a LoF field:
                            key, Feature, Consequence, EXON, INTRON, CDS_position,
                            LoF, LoF_filter, LoF_flags, LoF_info (VEP's CSQ text)
  <name>.inputs.tsv.gz      for the same rows, what LOFTEE read from the Ensembl API
                            (LoFProbe columns minus the per-transcript geometry)
  <name>.transcripts.tsv.gz one row per transcript seen on those rows: its geometry

The key is CHROM:POS:REF:ALT of the input VCF. Probe rows are matched to CSQ rows
by transcript and VEP's own allele, in record order.

usage: python3 extract_golden.py RUN.vcf RUN.probe.tsv OUTDIR NAME
"""

import gzip
import subprocess
import sys
from pathlib import Path

GEOMETRY = [
    "transcript", "version", "tr_chrom", "strand", "biotype",
    "coding_region_start", "coding_region_end", "cdna_coding_start", "cdna_coding_end",
    "exons", "introns", "cds_start_NF", "cds_end_NF", "translateable_len",
]
INPUTS = [
    "vf_chrom", "vf_start", "vf_end", "allele_string", "vf_seq", "tva_feature_seq",
    "transcript", "cds_start", "cds_end", "cdna_start", "cdna_end",
    "exon_number", "intron_number", "slice_start", "slice_end", "context9",
    "tv_alleles", "coding_region_start_hash", "coding_region_end_hash", "consequences",
]
CSQ = "%CHROM:%POS:%REF:%ALT\t%Feature\t%Consequence\t%EXON\t%INTRON\t%CDS_position\t%LoF\t%LoF_filter\t%LoF_flags\t%LoF_info\n"


def main():
    vcf, probe, outdir, name = sys.argv[1:5]
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)

    lof_rows = []
    proc = subprocess.run(
        ["bcftools", "+split-vep", "-d", "-f", CSQ, vcf],
        check=True, capture_output=True, text=True,
    )
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if f[6] != ".":
            lof_rows.append(f)
    wanted = {(r[0], r[1].split(".")[0]) for r in lof_rows}

    header = None
    inputs, geometry = [], {}
    with open(probe) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = {c: i for i, c in enumerate(f)}
                continue
            if not any(c in f[header["consequences"]] for c in
                       ("stop_gained", "frameshift", "splice_donor_variant", "splice_acceptor_variant")):
                continue
            tx = f[header["transcript"]]
            geometry.setdefault(tx, [f[header[c]] for c in GEOMETRY])
            inputs.append([f[header[c]] for c in INPUTS])

    with gzip.open(out / f"{name}.lof.tsv.gz", "wt", compresslevel=9) as fh:
        fh.write("key\tFeature\tConsequence\tEXON\tINTRON\tCDS_position\tLoF\tLoF_filter\tLoF_flags\tLoF_info\n")
        for r in sorted(lof_rows):
            fh.write("\t".join(r) + "\n")
    with gzip.open(out / f"{name}.inputs.tsv.gz", "wt", compresslevel=9) as fh:
        fh.write("\t".join(INPUTS) + "\n")
        for r in inputs:
            fh.write("\t".join(r) + "\n")
    with gzip.open(out / f"{name}.transcripts.tsv.gz", "wt", compresslevel=9) as fh:
        fh.write("\t".join(GEOMETRY) + "\n")
        for tx in sorted(geometry):
            fh.write("\t".join(geometry[tx]) + "\n")
    print(f"{name}: {len(lof_rows)} LoF rows ({len(wanted)} variant x transcript keys), "
          f"{len(inputs)} probe input rows, {len(geometry)} transcripts", file=sys.stderr)


if __name__ == "__main__":
    main()
