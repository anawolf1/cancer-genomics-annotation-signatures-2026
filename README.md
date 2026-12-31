# Cancer Genomics: variant annotation and mutational signatures

Individual analysis for the Cancer Genomics course (University of Bern, HS2026) · Ana Wolf Ruiz

1. **Annotation** of the somatic PASS variants from Practical 1 (HCC1395 tumor vs. matched normal,
   whole exome, chr6 + chr17, GRCh38): Ensembl VEP, ClinVar matching, prioritization.
2. **Mutational signatures** of nine course VCFs (GRCh37/hg19): SBS96 matrix, COSMIC v3.2 fitting
   with MutationalPatterns, and a simulation with known SBS1/SBS7c mixtures.

## Structure

```text
scripts/    SLURM scripts, numbered in run order; config.sh holds all paths
analysis/   Python/R programs called by the SLURM scripts
figures/    figures used in the report
results/    outputs (not in git)
references/ hg19 FASTA downloaded by step 02 (not in git)
```

| Step | Script | What it does |
| --- | --- | --- |
| 00 | `00_check_inputs.sh` | Inputs exist; R, MutationalPatterns, samtools available |
| 01 | `01_install_r_packages.sh` | Install MutationalPatterns into the personal R library (once) |
| 02 | `02_prepare_hg19.sh` | Download + index hg19 (once) |
| 03 | `03_vep.sh` | VEP, course container + offline cache |
| 04 | `04_clinvar.sh` | Exact-allele ClinVar matching |
| 05 | `05_prioritize.sh` | Combine VEP + ClinVar, rank variants |
| 06 | `06_validate_hg19.sh` | Check signature VCFs against hg19 |
| 07 | `07_sbs96.sh` | SBS96 matrix + profile plots |
| 08 | `08_fit_cosmic.sh` | COSMIC v3.2 signature fitting |
| 09 | `09_simulation.sh` | Simulated SBS1/SBS7c mixtures + recovery |
| 10 | `10_figures.sh` | Summary figures |

## Running

From the repository root on the cluster (the R module only works on compute nodes, so everything
runs through `sbatch`):

```bash
mkdir -p logs
sbatch scripts/00_check_inputs.sh                                   # read logs/check_inputs_*.out first

r=$(sbatch --parsable scripts/01_install_r_packages.sh)
h=$(sbatch --parsable scripts/02_prepare_hg19.sh)
v=$(sbatch --parsable scripts/03_vep.sh)
c=$(sbatch --parsable --dependency=afterok:$v scripts/04_clinvar.sh)
p=$(sbatch --parsable --dependency=afterok:$c scripts/05_prioritize.sh)
sbatch --dependency=afterok:$h scripts/06_validate_hg19.sh
s=$(sbatch --parsable --dependency=afterok:$h scripts/07_sbs96.sh)
f=$(sbatch --parsable --dependency=afterok:$s:$r scripts/08_fit_cosmic.sh)
sbatch --dependency=afterok:$h:$r scripts/09_simulation.sh
sbatch --dependency=afterok:$p:$f scripts/10_figures.sh
```

Edit `scripts/config.sh` if the data or the repository are elsewhere.

The code is adapted from the group practical repository
([glcerc/CancerGenomics_Practicals](https://github.com/glcerc/CancerGenomics_Practicals)):
same analysis logic, with paths moved to `config.sh`, VEP run offline with the course container,
and the scripts renumbered in run order.
