# Shared paths for all scripts. Sourced by every step; edit here only.

COURSE="/data/courses/cancergenomics"

# Somatic PASS calls from Practical 1 (Mutect2, HCC1395 tumor vs HCC1395 BL normal,
# whole exome, chr6 + chr17, GRCh38)
PASS_VCF="${PASS_VCF:-/data/users/$USER/CancerGenomics_Practicals/results/variants/somatic.filtered.PASS.vcf.gz}"

# GRCh38 reference of Practical 1 (chr6 + chr17); VEP needs it for HGVS notation
REF38="$COURSE/VAR_CALLING/reference/ref_genome.fa"

# ClinVar (GRCh38, chromosomes named 6/17 without "chr")
CLINVAR_VCF="$COURSE/VAR_CALLING/resources/clinvar/clinvar.vcf.gz"

# VEP container and offline cache provided by the course
VEP_SIF="$COURSE/2026/VEP/vep.sif"
VEP_CACHE="$COURSE/2026/VEP/vep_data"

# Mutational signatures: nine course VCFs (GRCh37/hg19) and the GENCODE hg19 chr12
# annotation used to place simulated mutations in exons
SIG_VCF_DIR="$COURSE/2026/mutational_signatures/input"
GENCODE_CHR12="$COURSE/check_and_delete/Transcriptomics/Data/GENCODE/GENCODE_hg19_chr12.gtf"

# Project folder (this repository) and outputs
PROJECT="${PROJECT:-/data/users/$USER/cancer-genomics-annotation-signatures-2026}"
RESULTS="$PROJECT/results"
HG19="$PROJECT/references/hg19.fa"   # downloaded by 02_prepare_hg19.sh (not in git)

# Personal R library with MutationalPatterns (installed by 01_install_r_packages.sh);
# COSMIC v3.2 GRCh37 reference signatures ship with the package
R_LIBS_USER="${R_LIBS_USER:-/data/users/$USER/R/4.3}"
COSMIC_REF="$R_LIBS_USER/MutationalPatterns/extdata/signatures/snv_COSMIC_v3.2_reference_GRCh37.txt"

# The Python/R programs in analysis/ read their paths from these variables
export PROJECT RESULTS PASS_VCF CLINVAR_VCF SIG_VCF_DIR GENCODE_CHR12 HG19 R_LIBS_USER COSMIC_REF

# --- Head and neck sample AD2881 (WGS, Mutect2 PASS calls provided by the course, GRCh38) ---
AD2881_VCF="$COURSE/2026/VEP/input/Panagiotis_Chouvardas_2026/AD2881.PASS.vcf.gz"
REF_HG38="$COURSE/2026/references/Homo_sapiens_assembly38.fasta"   # reference of the AD2881 alignment
CANCER_GENES="$COURSE/2026/VEP/cancerGeneList.txt"                 # OncoKB cancer gene list (course copy)
COSMIC_REF38="$R_LIBS_USER/MutationalPatterns/extdata/signatures/snv_COSMIC_v3.2_reference_GRCh38.txt"
export AD2881_VCF REF_HG38 CANCER_GENES COSMIC_REF38
