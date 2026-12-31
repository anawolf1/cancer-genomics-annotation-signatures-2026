#!/bin/bash
#SBATCH --job-name=cg_install_r
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=03:00:00
#SBATCH --output=logs/install_r_%j.out
#SBATCH --error=logs/install_r_%j.err

# Step 01 - Install MutationalPatterns (Bioconductor) into the personal R library,
# as in the course installation.R. Only needed once; skipped if already installed.
# Runs as a job because the R module does not start on the login node.
# lattice, Matrix and MASS are missing from the R 4.3.2 module and their current CRAN
# releases need R >= 4.4, so R 4.3-compatible versions are installed from the CRAN
# archive first.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load R/4.3.2-foss-2021a
export MAKEFLAGS="-j2"

mkdir -p "$R_LIBS_USER"
rm -rf "$R_LIBS_USER"/00LOCK-*   # leftovers of interrupted installs block new ones

Rscript - <<'RSCRIPT'
lib <- Sys.getenv("R_LIBS_USER")
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 1200)
archive <- "https://cran.r-project.org/src/contrib/Archive/"

for (pkg in c("lattice/lattice_0.22-6", "Matrix/Matrix_1.6-5", "MASS/MASS_7.3-60.0.1")) {
    name <- sub("/.*", "", pkg)
    if (!requireNamespace(name, quietly = TRUE))
        install.packages(paste0(archive, pkg, ".tar.gz"), repos = NULL, type = "source", lib = lib)
    stopifnot(requireNamespace(name, quietly = TRUE))
    cat(name, as.character(packageVersion(name)), "\n")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
if (!requireNamespace("MutationalPatterns", quietly = TRUE))
    BiocManager::install("MutationalPatterns", lib = lib, update = FALSE, ask = FALSE, Ncpus = 2)
library(MutationalPatterns)
cat("MutationalPatterns", as.character(packageVersion("MutationalPatterns")), "installed in", lib, "\n")
RSCRIPT

test -s "$COSMIC_REF" && echo "COSMIC reference file found: $COSMIC_REF"

# Output:
#   $R_LIBS_USER/MutationalPatterns   R package incl. COSMIC v3.2 reference signatures
