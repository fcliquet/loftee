#!/usr/bin/env bash
# Mode B: fastVEP then loftee on the records of a VEP+LOFTEE output, compared
# with it entry by entry (`loftee compare --keyed`).
#
# usage: oracle/fastvep/mode_b.sh NAME VEP_LOFTEE.vcf[.gz] [loftee annotate options...]
#   FASTVEP     the fastvep binary (default data/upstream/fastvep/target/release/fastvep)
#   NO_RES_DIR  set to leave out `--resources resources` (give the files one by one,
#               e.g. without the ancestor to match production as deployed)
# Outputs in data/fastvep/NAME.*: loftee's VCF, the logs and NAME.compare.txt.
#
# fastVEP has no --gencode_basic: it reads data/fastvep/Homo_sapiens.GRCh38.112.basic.gff3.gz,
# made by gff3_basic.py, and leaves out readthrough and artifact transcripts as VEP's cache does.
set -euo pipefail
cd "$(dirname "$0")/../.."
name=$1; vep=$2; shift 2
o=data/fastvep/$name
mkdir -p "$(dirname "$o")"
FV=${FASTVEP:-data/upstream/fastvep/target/release/fastvep}
E=resources/ensembl-112/Homo_sapiens.GRCh38.112
basic=data/fastvep/Homo_sapiens.GRCh38.112.basic.gff3.gz
[ -s $basic ] || python3 oracle/fastvep/gff3_basic.py $E.gff3.gz | bgzip > $basic
bcftools annotate -x INFO/CSQ "$vep" -Ov -o "$o.input.vcf"
"$FV" annotate -i "$o.input.vcf" -o "$o.fastvep.vcf" --gff3 $basic \
  --fasta resources/GRCh38.fasta --exclude-readthrough --exclude-artifact --distance 5000 \
  --numbers --total-length --canonical --biotype --symbol --no-progress > "$o.fastvep.log" 2>&1
rm "$o.input.vcf"
res=(--resources resources); [ -n "${NO_RES_DIR:-}" ] && res=()
target/release/loftee annotate --compat ${res[@]+"${res[@]}"} "$@" --gff3 $E.gff3.gz --gtf $E.gtf.gz \
  -i "$o.fastvep.vcf" -o "$o.loftee.vcf.gz" 2> "$o.loftee.log"
rm "$o.fastvep.vcf"
target/release/loftee compare --keyed --show 5 "$vep" "$o.loftee.vcf.gz" > "$o.compare.txt" 2>&1 || true
echo "$name: $(grep '^LoF entries' "$o.compare.txt")"
