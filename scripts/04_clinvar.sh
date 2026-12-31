#!/bin/bash
#SBATCH --job-name=cg_clinvar
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:45:00
#SBATCH --output=logs/clinvar_%j.out
#SBATCH --error=logs/clinvar_%j.err

# Step 04 - Exact-allele ClinVar matching (chromosome, position, REF, ALT) of the
# VEP-annotated variants; the "chr" prefix is removed to match ClinVar's naming.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

test -s "$RESULTS/annotation/vep_annotated.vcf"
python3 "$PROJECT/analysis/annotate_clinvar.py"

# Output:
#   results/annotation/clinvar_annotation.tsv   ClinVar ID, CLNSIG, CLNDN per variant ("." = no match)
