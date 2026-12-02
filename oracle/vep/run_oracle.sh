#!/usr/bin/env bash
# Run the oracle: VEP 115 (cache 112) + LOFTEE grch38 + LoFProbe on one VCF.
#
# usage: run_oracle.sh SETTING INPUT.vcf OUTDIR CACHE_DIR [FORK]
#   SETTING   deployed  - as production: no samtools on PATH
#             corrected - samtools on PATH (ANC_ALLELE can work)
#   CACHE_DIR directory holding homo_sapiens/112_GRCh38
# Outputs in OUTDIR: <input>.<setting>.vcf and <input>.<setting>.probe.tsv
# VEP_EXTRA adds VEP options and TAG a suffix to the output names, e.g.
#   VEP_EXTRA=--hgvs TAG=hgvs run_oracle.sh corrected ...   (production runs --hgvs)
# LOF_EXTRA adds LOFTEE options, e.g. LOF_EXTRA=,run_splice_predictions:1 TAG=splice
# Resources come from ../../resources (see resources/README.md).
set -euo pipefail
setting=$1; input=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); outdir=$3; cache=$(cd "$4" && pwd)
mkdir -p "$outdir"; outdir=$(cd "$outdir" && pwd)
res=$(cd "$(dirname "$0")/../../resources" && pwd)
base=$(basename "$input" .vcf)${TAG:+.$TAG}
path=/plugins/GeneSplicer:/opt/vep/src/ensembl-vep:/opt/vep/src/var_c_code:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
case $setting in
  deployed) ;;
  corrected) path=/opt/samtools/bin:$path ;;
  *) echo "SETTING must be deployed or corrected" >&2; exit 2 ;;
esac
rm -f "$outdir/$base.$setting.vcf" "$outdir/$base.$setting.probe.tsv"
docker run --rm --platform linux/amd64 -e PATH="$path" \
  -v "$res":/data:ro -v "$cache":/cache:ro -v "$(dirname "$input")":/in:ro -v "$outdir":/out \
  loftee-oracle:vep115-grch38 \
  vep --offline --cache --dir_cache /cache --cache_version 112 --assembly GRCh38 \
    --fasta /data/GRCh38.fasta \
    --input_file "/in/$(basename "$input")" --output_file "/out/$base.$setting.vcf" \
    --vcf --force_overwrite --no_stats \
    --gencode_basic --symbol --numbers --biotype --total_length --canonical --ccds --mane \
    --distance 5000 --show_ref_allele --transcript_version --uploaded_allele \
    --dir_plugins /opt/loftee \
    --plugin LoF,loftee_path:/opt/loftee,human_ancestor_fa:/data/human_ancestor.fa.gz,conservation_file:/data/loftee.sql,gerp_bigwig:/data/gerp_conservation_scores.homo_sapiens.GRCh38.bw${LOF_EXTRA:-} \
    --plugin "LoFProbe,/out/$base.$setting.probe.tsv" ${VEP_EXTRA:-}
