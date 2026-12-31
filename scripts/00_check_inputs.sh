#!/bin/bash
#SBATCH --job-name=cg_check_inputs
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/check_inputs_%j.out
#SBATCH --error=logs/check_inputs_%j.err

# Step 00 - Sanity checks before running the analysis steps:
#   * all course inputs, containers and the Practical 1 PASS VCF exist
#   * R loads on the compute node and MutationalPatterns is installed (step 01 otherwise)
#   * python3 and samtools are available
# R must be tested here (sbatch): the R module crashes on the login node
# ("Illegal instruction"), because it is built for the compute-node CPUs.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0
module load R/4.3.2-foss-2021a

for f in "$PASS_VCF" "$REF38" "$CLINVAR_VCF" "$VEP_SIF" "$VEP_CACHE" \
         "$SIG_VCF_DIR" "$GENCODE_CHR12"; do
    if [ -r "$f" ]; then echo "OK      $f"; else echo "MISSING or not readable $f"; fi
done

echo; echo "== PASS variants in the Practical 1 VCF"
zcat "$PASS_VCF" | grep -vc '^#' || true

echo; echo "== Signature VCFs"
ls "$SIG_VCF_DIR"

echo; echo "== Tools"
python3 --version
samtools --version | head -1
Rscript -e 'cat("R", R.version.string, "\n")'
Rscript -e 'if (requireNamespace("MutationalPatterns", quietly = TRUE)) cat("MutationalPatterns", as.character(packageVersion("MutationalPatterns")), "\n") else cat("MutationalPatterns NOT installed -> run 01_install_r_packages.sh\n")'
if [ -e "$HG19.fai" ]; then echo "OK      $HG19 (indexed)"; else echo "hg19 not yet downloaded -> run 02_prepare_hg19.sh"; fi

# Output:
#   logs/check_inputs_<jobid>.out   OK/MISSING per input, PASS count, tool versions, R package status
