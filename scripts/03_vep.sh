#!/bin/bash
#SBATCH --job-name=cg_vep
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/vep_%j.out
#SBATCH --error=logs/vep_%j.err

# Step 03 - Annotate the Practical 1 PASS variants with Ensembl VEP, using the course
# container and offline cache (fixed Ensembl release, no internet needed).
# --symbol gene names, --canonical canonical-transcript flag, --hgvs c./p. notation
# (needs --fasta), --variant_class SNV/indel..., --sift b --polyphen b missense
# predictions as label + score. Annotations are written to the CSQ INFO field.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

OUT="$RESULTS/annotation"
mkdir -p "$OUT"
test -s "$PASS_VCF"

singularity exec --bind /data "$VEP_SIF" vep \
    -i "$PASS_VCF" -o "$OUT/vep_annotated.vcf" --vcf --force_overwrite \
    --offline --cache --dir_cache "$VEP_CACHE" \
    --assembly GRCh38 --fasta "$REF38" \
    --symbol --canonical --hgvs --variant_class \
    --sift b --polyphen b

echo "Input PASS variants:  $(zcat "$PASS_VCF" | grep -vc '^#')"
echo "Annotated records:    $(grep -vc '^#' "$OUT/vep_annotated.vcf")"

# Output:
#   results/annotation/vep_annotated.vcf               VCF with CSQ annotations
#   results/annotation/vep_annotated.vcf_summary.html  VEP run summary
