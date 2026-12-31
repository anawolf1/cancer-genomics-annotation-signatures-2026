#!/usr/bin/env python3
"""Summarise the VEP annotation of AD2881 (all PASS variants and the filtered candidates).

Reads VEP's default output (annotations as key=value pairs in the Extra column, one line per
variant because of --pick) and reports variant classes, consequences, impact, SIFT, PolyPhen,
ClinVar, gnomAD frequency and chromosomes. Filtered variants in OncoKB cancer genes are listed
with their tumor allele fraction taken from the PASS VCF.
Outputs (results/ad2881/): summary.txt, cancer_gene_hits.tsv; figures/ad2881_*.svg
"""

import csv
import gzip
import os
from collections import Counter
from html import escape
from pathlib import Path

# Paths come from scripts/config.sh (exported environment variables)
RESULTS = Path(os.environ["RESULTS"]) / "ad2881"
FIGURES = Path(os.environ["PROJECT"]) / "figures"
VCF = Path(os.environ["AD2881_VCF"])
CANCER_GENES = Path(os.environ["CANCER_GENES"])
FIGURES.mkdir(exist_ok=True)


def read_vep(path):
    """VEP default format -> list of dicts (fixed columns + Extra key=value pairs)."""
    rows, header = [], None
    with open(path) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = [h.lstrip("#") for h in fields]
                continue
            row = dict(zip(header, fields))
            for item in row.get("Extra", "").split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    row[key] = value
            rows.append(row)
    return rows


def label(value):
    """'deleterious(0.01)' -> 'deleterious'; missing -> 'none'."""
    return value.split("(")[0] if value and value != "-" else "none"


def af_bin(value):
    try:
        af = float(value)
    except (TypeError, ValueError):
        return "not in gnomAD"
    if af < 0.001:
        return "< 0.1%"
    if af < 0.01:
        return "0.1-1%"
    return ">= 1%"


def tumor_vaf():
    """(chrom, pos) -> (alt reads, depth, allele fraction) for the tumor sample."""
    vaf, tumor, samples = {}, None, []
    with gzip.open(str(VCF), "rt") as handle:
        for line in handle:
            if line.startswith("##tumor_sample="):
                tumor = line.strip().split("=", 1)[1]
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = fields[9:]
                continue
            index = samples.index(tumor) if tumor in samples else 0
            fmt = fields[8].split(":")
            values = dict(zip(fmt, fields[9 + index].split(":")))
            ad = values.get("AD", "").split(",")
            alt = int(ad[1]) if len(ad) > 1 and ad[1].isdigit() else None
            depth = sum(int(x) for x in ad if x.isdigit()) if alt is not None else None
            vaf[(fields[0], int(fields[1]))] = (alt, depth, values.get("AF", "NA"))
    return vaf


def cancer_genes():
    """OncoKB gene list -> {symbol: role}."""
    genes = {}
    with CANCER_GENES.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        cols = reader.fieldnames
        sym = next(c for c in cols if "Hugo" in c or c.lower() == "gene")
        onc = next((c for c in cols if "Oncogene" in c), None)
        tsg = next((c for c in cols if "Tumor Suppressor" in c), None)
        for row in reader:
            role = []
            if onc and row[onc].strip().lower() in ("yes", "true"):
                role.append("oncogene")
            if tsg and row[tsg].strip().lower() in ("yes", "true"):
                role.append("tumor suppressor")
            genes[row[sym].strip()] = "/".join(role) or "cancer gene"
    return genes


def bar_chart(filename, title, data, note=""):
    """Horizontal bar chart as SVG (same style as make_figures.py)."""
    width, left, bar_width, row_height, top = 920, 330, 460, 34, 90
    height = top + len(data) * row_height + 80
    maximum = max([v for _, v in data] + [1]) * 1.15
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="{0}" height="{1}" '
        'viewBox="0 0 {0} {1}">'.format(width, height),
        '<rect width="100%" height="100%" fill="white"/>',
        '<text x="35" y="45" font-size="22" font-weight="bold" font-family="Arial" '
        'fill="#172b4d">{}</text>'.format(escape(title)),
    ]
    for i, (name, value) in enumerate(data):
        y = top + i * row_height
        length = bar_width * value / maximum
        parts += [
            '<text x="{}" y="{}" text-anchor="end" font-size="14" font-family="Arial" '
            'fill="#334155">{}</text>'.format(left - 12, y + 17, escape(str(name))),
            '<rect x="{}" y="{}" width="{:.1f}" height="22" rx="4" fill="#2563eb"/>'.format(left, y, length),
            '<text x="{:.1f}" y="{}" font-size="14" font-family="Arial" fill="#172b4d">{}</text>'.format(
                left + length + 8, y + 16, value),
        ]
    if note:
        parts.append('<text x="35" y="{}" font-size="13" font-family="Arial" fill="#64748b">{}</text>'.format(
            height - 25, escape(note)))
    parts.append("</svg>")
    (FIGURES / filename).write_text("\n".join(parts) + "\n")


def summarise(rows):
    s = {
        "variant class": Counter(r.get("VARIANT_CLASS", "NA") for r in rows),
        "impact": Counter(r.get("IMPACT", "NA") for r in rows),
        "consequence": Counter(c for r in rows for c in r["Consequence"].split(",")),
        "SIFT": Counter(label(r.get("SIFT")) for r in rows),
        "PolyPhen": Counter(label(r.get("PolyPhen")) for r in rows),
        "ClinVar": Counter(r.get("ClinVar_CLNSIG", "not in ClinVar") for r in rows),
        "gnomAD exome AF": Counter(af_bin(r.get("gnomADe_AF")) for r in rows),
        "chromosome": Counter(r["Location"].split(":")[0] for r in rows),
    }
    return s


all_rows = read_vep(RESULTS / "AD2881_PASS_annotated.txt")
filtered = read_vep(RESULTS / "AD2881_PASS_filtered.txt")
s_all, s_filt = summarise(all_rows), summarise(filtered)

lines = ["AD2881 VEP SUMMARY", "==================",
         "Annotated variants (PASS): {}".format(len(all_rows)),
         "After filter:              {}".format(len(filtered)), ""]
for key in s_all:
    lines.append("== {} (all | filtered)".format(key.upper()))
    for name, count in s_all[key].most_common():
        lines.append("{:<45} {:>8} | {:>6}".format(name, count, s_filt[key].get(name, 0)))
    lines.append("")

# Filtered variants in OncoKB cancer genes, with tumor allele fraction
genes, vaf = cancer_genes(), tumor_vaf()
hits = []
for r in filtered:
    symbol = r.get("SYMBOL", "")
    if symbol not in genes:
        continue
    chrom, pos = r["Location"].split(":")[0], int(r["Location"].split(":")[1].split("-")[0])
    alt, depth, af = vaf.get((chrom, pos)) or vaf.get((chrom, pos - 1)) or (None, None, "NA")
    hits.append({
        "Location": r["Location"], "Allele": r["Allele"], "SYMBOL": symbol,
        "OncoKB_role": genes[symbol], "Consequence": r["Consequence"],
        "IMPACT": r.get("IMPACT", ""), "HGVSp": r.get("HGVSp", ""), "SIFT": r.get("SIFT", ""),
        "PolyPhen": r.get("PolyPhen", ""), "ClinVar_CLNSIG": r.get("ClinVar_CLNSIG", ""),
        "gnomADe_AF": r.get("gnomADe_AF", ""), "tumor_alt_reads": alt, "tumor_depth": depth,
        "tumor_AF": af,
    })
with (RESULTS / "cancer_gene_hits.tsv").open("w", newline="") as handle:
    columns = ["Location", "Allele", "SYMBOL", "OncoKB_role", "Consequence", "IMPACT", "HGVSp",
               "SIFT", "PolyPhen", "ClinVar_CLNSIG", "gnomADe_AF", "tumor_alt_reads",
               "tumor_depth", "tumor_AF"]
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    writer.writerows(hits)

lines.append("== FILTERED VARIANTS IN ONCOKB CANCER GENES: {}".format(len(hits)))
for h in hits:
    lines.append("{SYMBOL} ({OncoKB_role}) {Location} {Consequence} {IMPACT} {HGVSp} "
                 "SIFT={SIFT} PolyPhen={PolyPhen} ClinVar={ClinVar_CLNSIG} "
                 "tumorAF={tumor_AF} ({tumor_alt_reads}/{tumor_depth})".format(**h))
(RESULTS / "summary.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

# Figures
n = "{} filtered of {} PASS variants".format(len(filtered), len(all_rows))
bar_chart("ad2881_variant_class.svg", "AD2881 - variant classes (all PASS)",
          s_all["variant class"].most_common(), "{} PASS variants".format(len(all_rows)))
bar_chart("ad2881_consequences_all.svg", "AD2881 - consequences (all PASS, top 12)",
          s_all["consequence"].most_common(12), "Most severe consequence per variant (--pick)")
bar_chart("ad2881_consequences_filtered.svg", "AD2881 - consequences (filtered)",
          s_filt["consequence"].most_common(12), n)
bar_chart("ad2881_sift_polyphen_filtered.svg", "AD2881 - SIFT and PolyPhen (filtered)",
          [("SIFT " + k, v) for k, v in s_filt["SIFT"].most_common()] +
          [("PolyPhen " + k, v) for k, v in s_filt["PolyPhen"].most_common()], n)
bar_chart("ad2881_clinvar_filtered.svg", "AD2881 - ClinVar (filtered)",
          s_filt["ClinVar"].most_common(10), n)
bar_chart("ad2881_gnomad_filtered.svg", "AD2881 - gnomAD exome frequency (filtered)",
          s_filt["gnomAD exome AF"].most_common(), n)
print("Figures written to", FIGURES)
