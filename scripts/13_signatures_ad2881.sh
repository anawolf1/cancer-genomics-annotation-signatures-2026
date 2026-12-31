#!/bin/bash
#SBATCH --job-name=cg_sig_ad2881
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=logs/sig_ad2881_%j.out
#SBATCH --error=logs/sig_ad2881_%j.err

# Step 13 - Mutational signatures of AD2881: SBS96 matrix from the PASS SNVs (GRCh38 context
# from the alignment reference), profile plot, and COSMIC v3.2 GRCh38 fit, both with all
# signatures (fit_to_signatures) and with the strict fit (fit_to_signatures_strict), which
# removes signatures that do not improve the reconstruction (limits overfitting).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0
module load R/4.3.2-foss-2021a

test -s "$AD2881_VCF" && test -s "$REF_HG38.fai" && test -s "$COSMIC_REF38"

python3 "$PROJECT/analysis/ad2881_sbs96.py"
Rscript "$PROJECT/analysis/fit_cosmic_ad2881.R"

# Output (results/ad2881/signatures/):
#   sbs96_AD2881.tsv, sbs96_qc.txt        matrix (96 channels) and SNV counts
#   cosmic_fit_all.tsv, cosmic_fit_strict.tsv   contributions per signature
#   cosmic_fit_qc.txt                     cosine similarity of both fits
#   figures/AD2881_sbs96.svg              SBS96 profile for the report
