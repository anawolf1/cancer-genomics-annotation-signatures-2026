#!/bin/bash
#SBATCH --job-name=cg_filter_ad2881
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/filter_ad2881_%j.out
#SBATCH --error=logs/filter_ad2881_%j.err

# Step 12 - Filter the AD2881 annotation to candidate variants with the filter recommended in
# the course (filter_vep, inside the VEP container):
#   (IMPACT is HIGH or MODERATE)            -> protein-changing variants
#   or (SIFT deleterious or PolyPhen probably_damaging)  -> predicted damaging missense
#   or (ClinVar_CLNSIG pathogenic)          -> known clinical significance
# Then summarise all and filtered variants and compare the candidates with the OncoKB
# cancer gene list (ad2881_summary.py).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

OUT="$RESULTS/ad2881"
test -s "$OUT/AD2881_PASS_annotated.txt"

singularity exec --bind /data "$VEP_SIF" filter_vep \
    -i "$OUT/AD2881_PASS_annotated.txt" \
    -o "$OUT/AD2881_PASS_filtered.txt" --force_overwrite \
    --filter "(IMPACT is HIGH or IMPACT is MODERATE) or (SIFT match deleterious or PolyPhen match probably_damaging) or (ClinVar_CLNSIG match pathogenic)"

echo "Annotated variants: $(grep -vc '^#' "$OUT/AD2881_PASS_annotated.txt")"
echo "After filter:       $(grep -vc '^#' "$OUT/AD2881_PASS_filtered.txt")"

python3 "$PROJECT/analysis/ad2881_summary.py"

# Output (results/ad2881/):
#   AD2881_PASS_filtered.txt   variants passing the filter
#   summary.txt                counts: variant classes, consequences, impact, SIFT, PolyPhen,
#                              ClinVar, gnomAD frequency, chromosomes (all vs. filtered)
#   cancer_gene_hits.tsv       filtered variants in OncoKB cancer genes, with tumor allele fraction
#   figures/ad2881_*.svg       summary plots for the report
