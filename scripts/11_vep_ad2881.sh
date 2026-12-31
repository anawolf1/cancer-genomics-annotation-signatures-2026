#!/bin/bash
#SBATCH --job-name=cg_vep_ad2881
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/vep_ad2881_%j.out
#SBATCH --error=logs/vep_ad2881_%j.err

# Step 11 - Annotate the AD2881 PASS variants (head and neck SCC, WGS) with VEP, as in the
# course slides: course container + offline cache, --everything (all common annotations:
# SYMBOL, IMPACT, VARIANT_CLASS, BIOTYPE, SIFT, PolyPhen, gnomAD frequencies, HGVS ...),
# --pick (one consequence per variant, the most severe transcript) and ClinVar as a
# custom annotation (fields ClinVar_CLNSIG, ClinVar_CLNREVSTAT, ClinVar_CLNDN).
# Output is VEP's default tab-separated format (annotations in the Extra column).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

OUT="$RESULTS/ad2881"
mkdir -p "$OUT"
test -s "$AD2881_VCF" && test -s "$VEP_CACHE/clinvar/clinvar.vcf.gz"

singularity exec --bind /data --bind "$VEP_CACHE:/vep_data" "$VEP_SIF" vep \
    --dir /vep_data --cache --offline --fork 4 \
    --assembly GRCh38 --fasta "$REF_HG38" \
    --format vcf --force_overwrite \
    --everything --pick \
    --custom /vep_data/clinvar/clinvar.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNREVSTAT,CLNDN \
    --input_file "$AD2881_VCF" \
    --output_file "$OUT/AD2881_PASS_annotated.txt"

echo "PASS variants in VCF:  $(zcat "$AD2881_VCF" | grep -vc '^#')"
echo "Annotated lines:       $(grep -vc '^#' "$OUT/AD2881_PASS_annotated.txt")"

# Output:
#   results/ad2881/AD2881_PASS_annotated.txt                VEP annotation, one line per variant (--pick)
#   results/ad2881/AD2881_PASS_annotated.txt_summary.html   VEP run summary
