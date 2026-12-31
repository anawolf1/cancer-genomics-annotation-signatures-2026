#!/bin/bash
#SBATCH --job-name=cg_sbs96
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/sbs96_%j.out
#SBATCH --error=logs/sbs96_%j.err

# Step 07 - Build the SBS96 matrix (96 channels x 9 samples) and plot the profiles.
# The combined profile is copied to figures/ for the report.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0

test -s "$HG19.fai"
python3 "$PROJECT/analysis/build_sbs96.py"
python3 "$PROJECT/analysis/plot_sbs96.py"

mkdir -p "$PROJECT/figures"
cp "$RESULTS/mutational_signatures/plots/all_samples_sbs96.svg" "$PROJECT/figures/"

# Output (results/mutational_signatures/):
#   sbs96_matrix.tsv, sbs96_qc.tsv     matrix and per-sample counts
#   plots/<sample>_sbs96.svg           profile per sample and all samples combined
#   figures/all_samples_sbs96.svg      copy for the report
