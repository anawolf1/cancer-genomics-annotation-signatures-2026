#!/bin/bash
#SBATCH --job-name=cg_validate_hg19
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/validate_hg19_%j.out
#SBATCH --error=logs/validate_hg19_%j.err

# Step 06 - Check that the signature VCFs are in hg19 coordinates: every SNV REF
# allele must equal the hg19 base at its position.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0

OUT="$RESULTS/mutational_signatures"
mkdir -p "$OUT"
test -s "$HG19.fai"

python3 "$PROJECT/analysis/validate_hg19.py" > "$OUT/reference_validation.txt"
cat "$OUT/reference_validation.txt"

# Output:
#   results/mutational_signatures/reference_validation.txt   SNVs, matched, mismatched, indels per sample
