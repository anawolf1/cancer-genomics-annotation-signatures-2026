#!/bin/bash
#SBATCH --job-name=cg_simulation
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=logs/simulation_%j.out
#SBATCH --error=logs/simulation_%j.err

# Step 09 - Simulation: generate mutations from known SBS1/SBS7c mixtures in hg19 chr12
# exons and test how well the fit recovers the true fractions.
#   1. simulate_positions.py   random exonic positions with their trinucleotide
#   2. simulate_mutations.py   four VCFs with known mixtures + their SBS96 matrix
#   3. evaluate_simulation.R   fit SBS1 + SBS7c, compare inferred vs generated

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0
module load R/4.3.2-foss-2021a

test -s "$HG19.fai" && test -s "$GENCODE_CHR12" && test -s "$COSMIC_REF"

python3 "$PROJECT/analysis/simulate_positions.py"
python3 "$PROJECT/analysis/simulate_mutations.py"
Rscript "$PROJECT/analysis/evaluate_simulation.R"

# Output (results/mutational_signatures/simulation/):
#   hg19_chr12_exons.bed, random_positions.tsv   candidate positions
#   n100_mix70_30.vcf ... n500_mix50_50.vcf      simulated samples
#   simulation_truth.tsv, simulation_sbs96_matrix.tsv
#   simulation_comparison.tsv                    generated vs inferred fractions, absolute error
