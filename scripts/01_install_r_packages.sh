#!/bin/bash
#SBATCH --job-name=cg_install_r
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/install_r_%j.out
#SBATCH --error=logs/install_r_%j.err

# Step 01 - Install MutationalPatterns (Bioconductor) into the personal R library,
# as in the course installation.R. Only needed once; skipped if already installed.
# Runs as a job because the R module does not start on the login node.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load R/4.3.2-foss-2021a

mkdir -p "$R_LIBS_USER"
rm -rf "$R_LIBS_USER"/00LOCK-*   # leftovers of interrupted installs block new ones

Rscript -e '
lib <- Sys.getenv("R_LIBS_USER")
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 4)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
if (!requireNamespace("MutationalPatterns", quietly = TRUE))
    BiocManager::install("MutationalPatterns", lib = lib, update = FALSE, ask = FALSE)
library(MutationalPatterns)
cat("MutationalPatterns", as.character(packageVersion("MutationalPatterns")), "installed in", lib, "\n")
'
test -s "$COSMIC_REF" && echo "COSMIC reference file found: $COSMIC_REF"

# Output:
#   $R_LIBS_USER/MutationalPatterns   R package incl. COSMIC v3.2 reference signatures
