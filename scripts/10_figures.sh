#!/bin/bash
#SBATCH --job-name=cg_figures
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/figures_%j.out
#SBATCH --error=logs/figures_%j.err

# Step 10 - Summary figures for the report from the outputs of steps 05 and 08.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

python3 "$PROJECT/analysis/make_figures.py"
ls -l "$PROJECT/figures"

# Output (figures/):
#   vep_impact.svg, vep_consequences.svg, clinvar_classifications.svg, cosmic_fit_similarity.svg
