#!/bin/bash
#SBATCH --job-name=cg_cosmic
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/cosmic_%j.out
#SBATCH --error=logs/cosmic_%j.err

# Step 08 - Fit the COSMIC v3.2 (GRCh37) SBS signatures to the SBS96 matrix
# with MutationalPatterns.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load R/4.3.2-foss-2021a

test -s "$RESULTS/mutational_signatures/sbs96_matrix.tsv"
Rscript "$PROJECT/analysis/fit_cosmic_signatures.R"

echo; echo "== Fit quality (cosine similarity per sample)"
cat "$RESULTS/mutational_signatures/cosmic/cosmic_fit_qc.tsv"

# Output (results/mutational_signatures/cosmic/):
#   cosmic_contributions.tsv            estimated mutations per signature and sample
#   cosmic_relative_contributions.tsv   same, as fractions
#   cosmic_reconstructed.tsv            reconstructed SBS96 profiles
#   cosmic_fit_qc.tsv                   observed vs reconstructed mutations, cosine similarity
