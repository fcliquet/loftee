#!/usr/bin/env bash
# The GRCh37 oracle: VEP 115 (cache 112_GRCh37, gene set Ensembl 87) + LOFTEE master
# (c7a87df, /opt/loftee-master) + LoFProbe, with samtools on PATH (ANC_ALLELE working).
# Splice predictions are off (run_splice_predictions:0) unless SPLICE=1 (master's default);
# with SPLICE=1 the outputs are named <input>.grch37s.*.
#
# usage: [SPLICE=1] run_oracle_grch37.sh INPUT.vcf OUTDIR [CACHE_DIR]
#   CACHE_DIR holds homo_sapiens/112_GRCh37 (default resources/grch37/vep-cache-mini)
# Outputs in OUTDIR: <input>.grch37.vcf and <input>.grch37.probe.tsv
# Resources come from ../../resources/grch37 (see resources/README.md).
set -euo pipefail
input=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); outdir=$2
res=$(cd "$(dirname "$0")/../../resources/grch37" && pwd)
cache=$(cd "${3:-$res/vep-cache-mini}" && pwd)
mkdir -p "$outdir"; outdir=$(cd "$outdir" && pwd)
base=$(basename "$input" .vcf)
splice=${SPLICE:-0}; tag=grch37; [ "$splice" = 1 ] && tag=grch37s
path=/opt/samtools/bin:/plugins/GeneSplicer:/opt/vep/src/ensembl-vep:/opt/vep/src/var_c_code:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
rm -f "$outdir/$base.$tag.vcf" "$outdir/$base.$tag.probe.tsv"
docker run --rm --platform linux/amd64 -e PATH="$path" -e PERL5LIB=/opt/loftee-master \
  -v "$res":/data:ro -v "$cache":/cache:ro -v "$(dirname "$input")":/in:ro -v "$outdir":/out \
  loftee-oracle:vep115-grch38 \
  vep --offline --cache --dir_cache /cache --cache_version 112 --assembly GRCh37 \
    --fasta /data/hs37d5.fa \
    --input_file "/in/$(basename "$input")" --output_file "/out/$base.$tag.vcf" \
    --vcf --force_overwrite --no_stats \
    --gencode_basic --symbol --numbers --biotype --total_length --canonical --ccds \
    --distance 5000 --show_ref_allele --transcript_version --uploaded_allele \
    --dir_plugins /opt/loftee-master \
    --plugin LoF,loftee_path:/opt/loftee-master,human_ancestor_fa:/data/human_ancestor.fa.gz,conservation_file:/data/phylocsf_gerp.sql,gerp_file:/data/GERP_scores.final.sorted.txt.gz,run_splice_predictions:$splice \
    --plugin "LoFProbe,/out/$base.$tag.probe.tsv"
