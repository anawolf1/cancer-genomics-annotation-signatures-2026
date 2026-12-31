#!/bin/bash
#SBATCH --job-name=cg_prepare_hg19
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=logs/prepare_hg19_%j.out
#SBATCH --error=logs/prepare_hg19_%j.err

# Step 02 - Download the UCSC hg19 genome and index it (samtools faidx).
# The signature VCFs use hg19 coordinates; steps 06, 07 and 09 read the base
# and trinucleotide context of each mutation from it. Skipped if already present.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0

mkdir -p "$(dirname "$HG19")"

if [ ! -s "$HG19.fai" ]; then
    curl -fL --retry 3 \
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz" \
        -o "$HG19.gz"
    gzip -t "$HG19.gz"                 # stop if the download is incomplete
    gzip -dc "$HG19.gz" > "$HG19"
    rm "$HG19.gz"
    samtools faidx "$HG19"
fi

echo "hg19 contigs: $(wc -l < "$HG19.fai")"
head -3 "$HG19.fai"

# Output:
#   references/hg19.fa (+ .fai)   hg19 reference and index (not in git)
