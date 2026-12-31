#!/usr/bin/env python3
"""SBS96 matrix and profile plot for AD2881 (GRCh38).

Takes the PASS SNVs from the AD2881 VCF, reads all trinucleotide contexts from the GRCh38
alignment reference in one samtools faidx call, checks the middle base against REF, converts
purine REF alleles to the pyrimidine strand and counts the 96 channels (same logic as
build_sbs96.py). The profile is drawn with the plot function of plot_sbs96.py.
Outputs (results/ad2881/signatures/): sbs96_AD2881.tsv, sbs96_qc.txt; figures/AD2881_sbs96.svg
"""

import gzip
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

# Paths come from scripts/config.sh (exported environment variables)
VCF = os.environ["AD2881_VCF"]
REFERENCE = os.environ["REF_HG38"]
OUT = Path(os.environ["RESULTS"]) / "ad2881/signatures"
FIGURES = Path(os.environ["PROJECT"]) / "figures"
OUT.mkdir(parents=True, exist_ok=True)

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SUBSTITUTIONS = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
CHANNELS = ["{}[{}]{}".format(l, s, r) for s in SUBSTITUTIONS for l in BASES for r in BASES]

# 1. SNVs from the VCF (single-base REF and ALT; other records are counted and skipped)
snvs, other = [], 0
with gzip.open(VCF, "rt") as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        f = line.split("\t", 6)
        ref, alt = f[3].upper(), f[4].upper()
        if len(ref) == 1 and len(alt) == 1 and ref in BASES and alt in BASES and ref != alt:
            snvs.append((f[0], int(f[1]), ref, alt))
        else:
            other += 1

# 2. All 3-base contexts in one samtools call (regions file, one region per SNV)
regions = OUT / "sbs96_regions.txt"
regions.write_text("".join("{}:{}-{}\n".format(c, p - 1, p + 1) for c, p, _, _ in snvs))
fasta = subprocess.run(["samtools", "faidx", "-r", str(regions), REFERENCE],
                       stdout=subprocess.PIPE, check=True, universal_newlines=True).stdout
contexts, seq = [], None
for line in fasta.splitlines():
    if line.startswith(">"):
        if seq is not None:
            contexts.append(seq.upper())
        seq = ""
    else:
        seq += line.strip()
contexts.append(seq.upper())
if len(contexts) != len(snvs):
    sys.exit("Context count does not match SNV count")

# 3. Count channels
counts, mismatched, invalid = Counter(), 0, 0
for (chrom, pos, ref, alt), context in zip(snvs, contexts):
    if len(context) != 3 or any(b not in BASES for b in context):
        invalid += 1
        continue
    if context[1] != ref:
        mismatched += 1
        continue
    if ref in "AG":
        context = context.translate(COMPLEMENT)[::-1]
        ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
    counts["{}[{}>{}]{}".format(context[0], ref, alt, context[2])] += 1

with (OUT / "sbs96_AD2881.tsv").open("w") as handle:
    handle.write("MutationType\tAD2881\n")
    for channel in CHANNELS:
        handle.write("{}\t{}\n".format(channel, counts[channel]))

by_class = Counter()
for channel, n in counts.items():
    by_class[channel[2:5]] += n
qc = ["SNVs: {}".format(len(snvs)), "Other records (indels, MNVs, multi-allelic): {}".format(other),
      "Assigned to SBS96: {}".format(sum(counts.values())),
      "REF mismatch with GRCh38: {}".format(mismatched), "Invalid context: {}".format(invalid),
      "By substitution class: " + ", ".join("{} {}".format(k, by_class[k]) for k in SUBSTITUTIONS)]
(OUT / "sbs96_qc.txt").write_text("\n".join(qc) + "\n")
print("\n".join(qc))

# 4. Profile plot with the existing plot function
sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_sbs96  # noqa: E402
plot_sbs96.OUTPUT = str(FIGURES)
plot_sbs96.draw_plot("AD2881", CHANNELS, [counts[c] for c in CHANNELS])
