#!/bin/bash
#SBATCH --job-name=cg_prioritize
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=logs/prioritize_%j.out
#SBATCH --error=logs/prioritize_%j.err

# Step 05 - Combine VEP and ClinVar annotations and rank the variants
# (ClinVar class first, then most severe VEP impact).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

test -s "$RESULTS/annotation/clinvar_annotation.tsv"
python3 "$PROJECT/analysis/prioritize_variants.py"

# Output (results/annotation/):
#   variant_prioritization.tsv       all variants, ranked
#   high_moderate_variants.tsv       variants with a HIGH/MODERATE effect on any transcript
#   variant_annotation_summary.txt   impact and consequence counts, ClinVar matches
