#!/usr/bin/env python3
"""Match VEP-annotated PASS variants to ClinVar by exact allele.

Key = (chromosome without "chr", position, REF, ALT). For each match the ClinVar
ID, clinical significance (CLNSIG) and condition (CLNDN) are recorded.
Output: results/annotation/clinvar_annotation.tsv
"""
import gzip
import csv
import os
from pathlib import Path

# Paths come from scripts/config.sh (exported environment variables)
results = Path(os.environ["RESULTS"])
input_vcf = results / "annotation/vep_annotated.vcf"
clinvar_vcf = Path(os.environ["CLINVAR_VCF"])
output_dir = results / "annotation"
output_dir.mkdir(parents=True, exist_ok=True)

variants = {}
headers = []

with input_vcf.open() as handle:
    for line in handle:
        if line.startswith("#"):
            headers.append(line)
            continue

        fields = line.rstrip("\n").split("\t")
        chrom = fields[0].removeprefix("chr") if hasattr(
            str, "removeprefix"
        ) else fields[0].replace("chr", "", 1)
        for alt in fields[4].split(","):
            key = (chrom, fields[1], fields[3], alt)
            variants[key] = {
                "fields": fields,
                "clinvar_id": ".",
                "clnsig": ".",
                "clndn": "."
            }

def parse_info(info):
    values = {}
    for item in info.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            values[key] = value
    return values

matched = set()

with gzip.open(clinvar_vcf, "rt") as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        chrom, pos, record_id, ref, alt_field = (
            fields[0], fields[1], fields[2], fields[3], fields[4]
        )

        info = parse_info(fields[7])

        for alt in alt_field.split(","):
            key = (chrom, pos, ref, alt)

            if key in variants:
                variants[key]["clinvar_id"] = record_id
                variants[key]["clnsig"] = info.get("CLNSIG", ".")
                variants[key]["clndn"] = info.get("CLNDN", ".")
                matched.add(key)

output = output_dir / "clinvar_annotation.tsv"

with output.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow([
        "CHROM", "POS", "REF", "ALT",
        "ClinVar_ID", "CLNSIG", "CLNDN"
    ])

    for key, record in variants.items():
        chrom, pos, ref, alt = key
        writer.writerow([
            chrom, pos, ref, alt,
            record["clinvar_id"],
            record["clnsig"],
            record["clndn"]
        ])

print("Input variants:", len(variants))
print("Matched ClinVar alleles:", len(matched))
print("Unmatched variants:", len(variants) - len(matched))
print("Output:", output)
