#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
02_extract_nssnp_sites.py

Purpose:
  Parse SnpEff ANN fields from an annotated VCF (.vcf or .vcf.gz) to extract
  coding-sequence synonymous and nonsynonymous SNPs, filter to primary chromosomes
  (default: A01-A13, D01-D13; excluding unplaced scaffolds), deduplicate gene-site
  records, and emit a sorted 6-column nonsynonymous site table for gcHap assembly.

Paper Methods Mapping:
  "Functional annotation of variants and construction of the gcHap dataset" &
  "Chromosomal distribution statistics"
  - Nonsynonymous effects: missense_variant, stop_gained, stop_lost, start_lost
  - Synonymous effect:     synonymous_variant

Inputs:
  --vcf               Annotated VCF or VCF.GZ file containing SnpEff ANN INFO tags.

Outputs (inside --outdir):
  nonsynonymous_sites.tsv        6-column headerless TSV (sorted by chrom, pos):
                                 CHROM  POS  REF  ALT  nonsynonymous  GENE
  cds_variants_detailed.tsv      Optional 9-column detailed TSV (with --write-detailed)
  extraction_summary.tsv         Variant and gene count summary
"""

from __future__ import annotations

import argparse
import gzip
import re
from collections import Counter
from pathlib import Path
from typing import TextIO

TARGET_EFFECTS = {
    "synonymous_variant": "synonymous",
    "missense_variant": "nonsynonymous",
    "stop_gained": "nonsynonymous",
    "stop_lost": "nonsynonymous",
    "start_lost": "nonsynonymous",
}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def chrom_sort_key(chrom: str) -> tuple[int, int, str]:
    m = re.match(r"^(?:chr)?([A-Za-z]+)(\d+)$", chrom)
    if not m:
        return (99, 9999, chrom)
    prefix, num = m.group(1).upper(), int(m.group(2))
    order = {"A": 1, "D": 2, "S": 3}
    return (order.get(prefix, 50), num, chrom)


def extract_ann_field(info: str) -> str | None:
    for item in info.split(";"):
        if item.startswith("ANN="):
            return item[4:]
    return None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Extract nonsynonymous (and synonymous) CDS SNP sites from a SnpEff-annotated VCF."
    )
    parser.add_argument("--vcf", type=Path, required=True, help="Input SnpEff-annotated .vcf or .vcf.gz")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory")
    parser.add_argument(
        "--chrom-regex",
        default=r"^(A|D)(0[1-9]|1[0-3])$",
        help="Regex for chromosomes to retain (default: '^(A|D)(0[1-9]|1[0-3])$'; pass '.*' to keep all)",
    )
    parser.add_argument(
        "--strip-transcript-suffix",
        action="store_true",
        help="Strip isoform suffix from gene ID (e.g. Gh_A01G000400.1 -> Gh_A01G000400)",
    )
    parser.add_argument(
        "--write-detailed",
        action="store_true",
        help="Also write 9-column cds_variants_detailed.tsv including synonymous sites and HGVS annotations",
    )
    parser.add_argument(
        "--with-header",
        action="store_true",
        help="Include column header in nonsynonymous_sites.tsv (default: headerless for direct pipeline use)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.vcf.exists():
        raise FileNotFoundError(f"Input VCF not found: {args.vcf}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    chrom_pattern = re.compile(args.chrom_regex)

    total_vcf_records = 0
    retained_chrom_records = 0
    seen_detailed: set[tuple[str, int, str, str, str, str, str]] = set()
    seen_nonsyn: set[tuple[str, int, str, str, str]] = set()

    cds_unique_sites: set[tuple[str, int, str, str]] = set()
    syn_unique_sites: set[tuple[str, int, str, str]] = set()
    nonsyn_unique_sites: set[tuple[str, int, str, str]] = set()
    nonsyn_genes: set[str] = set()
    effect_counts: Counter[str] = Counter()

    detailed_rows: list[tuple[str, int, str, str, str, str, str, str, str]] = []
    nonsyn_rows: list[tuple[str, int, str, str, str, str]] = []

    with open_text(args.vcf) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            total_vcf_records += 1
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 8:
                continue

            chrom = fields[0]
            if not chrom_pattern.match(chrom):
                continue
            retained_chrom_records += 1

            try:
                pos = int(fields[1])
            except ValueError:
                continue
            ref = fields[3]
            alt = fields[4]
            info = fields[7]

            ann_raw = extract_ann_field(info)
            if not ann_raw:
                continue

            for ann_entry in ann_raw.split(","):
                parts = ann_entry.split("|")
                if len(parts) < 4:
                    continue
                # SnpEff ANN entries may contain composite effects separated by '&'
                sub_effects = [e.strip() for e in parts[1].split("&") if e.strip()]
                matched_effect = next((e for e in sub_effects if e in TARGET_EFFECTS), None)
                if matched_effect is None:
                    continue

                mut_type = TARGET_EFFECTS[matched_effect]
                gene = (parts[3] or (parts[4] if len(parts) > 4 else "")).strip()
                if not gene:
                    continue
                if args.strip_transcript_suffix and "." in gene:
                    gene = gene.split(".", 1)[0]

                hgvs_c = parts[9].strip() if len(parts) > 9 else ""
                hgvs_p = parts[10].strip() if len(parts) > 10 else ""

                cds_unique_sites.add((chrom, pos, ref, alt))
                if mut_type == "synonymous":
                    syn_unique_sites.add((chrom, pos, ref, alt))
                else:
                    nonsyn_unique_sites.add((chrom, pos, ref, alt))
                    nonsyn_genes.add(gene)
                    nonsyn_key = (chrom, pos, ref, alt, gene)
                    if nonsyn_key not in seen_nonsyn:
                        seen_nonsyn.add(nonsyn_key)
                        nonsyn_rows.append((chrom, pos, ref, alt, "nonsynonymous", gene))
                        effect_counts[matched_effect] += 1

                if args.write_detailed:
                    det_key = (chrom, pos, ref, alt, mut_type, matched_effect, gene)
                    if det_key not in seen_detailed:
                        seen_detailed.add(det_key)
                        detailed_rows.append(
                            (chrom, pos, ref, alt, mut_type, matched_effect, gene, hgvs_c, hgvs_p)
                        )

    nonsyn_rows.sort(key=lambda r: (chrom_sort_key(r[0]), r[1], r[5]))
    nonsyn_out = args.outdir / "nonsynonymous_sites.tsv"
    with nonsyn_out.open("w", encoding="utf-8", newline="\n") as out:
        if args.with_header:
            out.write("CHROM\tPOS\tREF\tALT\tMUTATION_TYPE\tGENE\n")
        for chrom, pos, ref, alt, mut_type, gene in nonsyn_rows:
            out.write(f"{chrom}\t{pos}\t{ref}\t{alt}\t{mut_type}\t{gene}\n")

    if args.write_detailed:
        detailed_rows.sort(key=lambda r: (chrom_sort_key(r[0]), r[1], r[6], r[4]))
        det_out = args.outdir / "cds_variants_detailed.tsv"
        with det_out.open("w", encoding="utf-8", newline="\n") as out:
            out.write("CHROM\tPOS\tREF\tALT\tMUTATION_TYPE\tEFFECT\tGENE\tHGVS_C\tHGVS_P\n")
            for row in detailed_rows:
                out.write("\t".join(map(str, row)) + "\n")

    summary_out = args.outdir / "extraction_summary.tsv"
    with summary_out.open("w", encoding="utf-8", newline="\n") as out:
        out.write("Metric\tValue\n")
        out.write(f"Total_VCF_records\t{total_vcf_records}\n")
        out.write(f"Retained_chromosome_records\t{retained_chrom_records}\n")
        out.write(f"Unique_CDS_SNPs\t{len(cds_unique_sites)}\n")
        out.write(f"Unique_synonymous_SNPs\t{len(syn_unique_sites)}\n")
        out.write(f"Unique_nonsynonymous_SNPs\t{len(nonsyn_unique_sites)}\n")
        out.write(f"Nonsynonymous_gene_site_pairs\t{len(nonsyn_rows)}\n")
        out.write(f"Genes_with_nsSNPs\t{len(nonsyn_genes)}\n")
        for eff in sorted(effect_counts):
            out.write(f"Effect_{eff}\t{effect_counts[eff]}\n")

    print(
        f"[02_extract_nssnp_sites] Done: {len(nonsyn_unique_sites)} unique nsSNPs "
        f"({len(nonsyn_rows)} gene-site records) across {len(nonsyn_genes)} genes -> {nonsyn_out}"
    )


if __name__ == "__main__":
    main()
