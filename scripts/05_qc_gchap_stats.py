#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
05_qc_gchap_stats.py

Purpose:
  Quality-control validation and chromosomal distribution summary of the constructed
  gcHap dataset (cleaned & refactored from the original statistics script to use
  pure Python stdlib and explicit CLI arguments).

Paper Methods & Results Mapping:
  "Chromosomal distribution statistics"
  - Validates consistent site length within each gene gcHap file.
  - Filters to target chromosomes (default: A01-A13, D01-D13; excluding scaffolds).
  - Summarizes total genes, total gcHaps, total nsSNP sites, per-gene distributions,
    and binned counts (1, 2, 3, 4, 5, 6-7, 8-10, >10) by chromosome and subgenome.

Inputs:
  --gchap-dir         Directory containing per-gene `*.txt` gcHap files.

Outputs (inside --outdir):
  01_per_gene_gchap_and_site_statistics.tsv
  02_chromosome_gchap_and_site_summary.tsv
  03_gchap_category_gene_counts_by_chromosome.tsv
  04_gchap_category_gene_proportions_by_chromosome.tsv
  05_site_category_gene_counts_by_chromosome.tsv
  06_site_category_gene_proportions_by_chromosome.tsv
  07_overall_summary.tsv
"""

from __future__ import annotations

import argparse
import csv
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

CATEGORY_ORDER = ["1", "2", "3", "4", "5", "6-7", "8-10", ">10"]


def classify_bin(n: int) -> str:
    if n == 1:
        return "1"
    if n == 2:
        return "2"
    if n == 3:
        return "3"
    if n == 4:
        return "4"
    if n == 5:
        return "5"
    if 6 <= n <= 7:
        return "6-7"
    if 8 <= n <= 10:
        return "8-10"
    return ">10"


def extract_chromosome(gene_name: str) -> str:
    m = re.search(r"Gh_([A-Za-z]\d{2})G", gene_name)
    if m:
        return m.group(1)
    m2 = re.search(r"([AD]\d{2})", gene_name)
    return m2.group(1) if m2 else "Unknown"


def chrom_sort_key(chrom: str) -> tuple[int, int, str]:
    m = re.match(r"^([A-Za-z]+)(\d+)$", chrom)
    if not m:
        return (99, 999, chrom)
    prefix, num = m.group(1).upper(), int(m.group(2))
    order = {"A": 1, "D": 2, "S": 3}
    return (order.get(prefix, 50), num, chrom)


def inspect_gene_file(file_path: Path) -> tuple[int, int, int, bool] | None:
    """Return (gchap_count, site_count, total_sample_count, length_consistent) or None."""
    hap_count = 0
    total_samples = 0
    seq_lengths: set[int] = set()

    with file_path.open("r", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            return None
        reader.fieldnames = [c.strip() if c else c for c in reader.fieldnames]
        if not {"Hap", "Sequence"}.issubset(set(reader.fieldnames)):
            return None

        for row in reader:
            hap_id = (row.get("Hap") or "").strip()
            seq = (row.get("Sequence") or "").strip()
            if not hap_id and not seq:
                continue
            hap_count += 1
            seq_lengths.add(len(seq))

            sc_raw = (row.get("SampleCount") or "").strip()
            if sc_raw:
                try:
                    total_samples += int(sc_raw)
                except ValueError:
                    pass
            else:
                samples_raw = (row.get("Samples") or "").strip()
                if samples_raw:
                    total_samples += len([s for s in samples_raw.split("|") if s])

    if hap_count == 0 or not seq_lengths:
        return None
    site_count = max(seq_lengths)
    return hap_count, site_count, total_samples, (len(seq_lengths) == 1)


def summarize_values(vals: list[int]) -> tuple[int, int, float, float, int, int]:
    if not vals:
        return 0, 0, 0.0, 0.0, 0, 0
    return (
        len(vals),
        sum(vals),
        sum(vals) / len(vals),
        float(statistics.median(vals)),
        min(vals),
        max(vals),
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="QC and summarize per-gene gcHap and nsSNP distributions across chromosomes."
    )
    parser.add_argument("--gchap-dir", type=Path, required=True, help="Directory containing per-gene *.txt gcHap files")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory for QC summary tables")
    parser.add_argument(
        "--chrom-regex",
        default=r"^(A|D)(0[1-9]|1[0-3])$",
        help="Regex for chromosomes included in summary (default: '^(A|D)(0[1-9]|1[0-3])$'; '.*' for all)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.gchap_dir.is_dir():
        raise NotADirectoryError(f"gcHap directory not found: {args.gchap_dir}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    chrom_re = re.compile(args.chrom_regex)

    gene_records: list[dict[str, object]] = []
    skipped_files = 0
    inconsistent_len_genes = 0

    for fp in sorted(args.gchap_dir.glob("*.txt")):
        if fp.name == "build_summary.tsv":
            continue
        gene_id = fp.stem
        chrom = extract_chromosome(gene_id)
        if not chrom_re.match(chrom):
            continue
        parsed = inspect_gene_file(fp)
        if parsed is None:
            skipped_files += 1
            continue
        gchap_count, site_count, sample_count, consistent = parsed
        if not consistent:
            inconsistent_len_genes += 1
        gene_records.append(
            {
                "Gene": gene_id,
                "Chromosome": chrom,
                "Subgenome": chrom[0] if chrom and chrom[0] in {"A", "D"} else "Other",
                "gcHap_Count": gchap_count,
                "Site_Count": site_count,
                "Total_Sample_Count": sample_count,
                "gcHap_Category": classify_bin(gchap_count),
                "Site_Category": classify_bin(site_count),
                "Length_Consistent": consistent,
            }
        )

    if not gene_records:
        raise RuntimeError("No valid gene gcHap files matched the target chromosomes.")

    gene_records.sort(key=lambda r: (chrom_sort_key(str(r["Chromosome"])), str(r["Gene"])))

    # 01: Per-gene table
    per_gene_cols = [
        "Gene",
        "Chromosome",
        "Subgenome",
        "gcHap_Count",
        "Site_Count",
        "Total_Sample_Count",
        "gcHap_Category",
        "Site_Category",
        "Length_Consistent",
    ]
    with (args.outdir / "01_per_gene_gchap_and_site_statistics.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("\t".join(per_gene_cols) + "\n")
        for r in gene_records:
            out.write("\t".join(str(r[c]) for c in per_gene_cols) + "\n")

    # Group by chromosome
    by_chrom: dict[str, list[dict[str, object]]] = defaultdict(list)
    for r in gene_records:
        by_chrom[str(r["Chromosome"])].append(r)

    chrom_order = sorted(by_chrom.keys(), key=chrom_sort_key)

    # 02: Chromosome summary
    with (args.outdir / "02_chromosome_gchap_and_site_summary.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write(
            "Chromosome\tGene_Count\tTotal_gcHaps\tMean_gcHaps_per_gene\tMedian_gcHaps_per_gene\t"
            "Min_gcHaps_per_gene\tMax_gcHaps_per_gene\tTotal_Sites\tMean_Sites_per_gene\t"
            "Median_Sites_per_gene\tMin_Sites_per_gene\tMax_Sites_per_gene\n"
        )
        for chrom in chrom_order:
            recs = by_chrom[chrom]
            g_vals = [int(r["gcHap_Count"]) for r in recs]
            s_vals = [int(r["Site_Count"]) for r in recs]
            n_genes, g_sum, g_mean, g_med, g_min, g_max = summarize_values(g_vals)
            _, s_sum, s_mean, s_med, s_min, s_max = summarize_values(s_vals)
            out.write(
                f"{chrom}\t{n_genes}\t{g_sum}\t{g_mean:.4f}\t{g_med:.2f}\t{g_min}\t{g_max}\t"
                f"{s_sum}\t{s_mean:.4f}\t{s_med:.2f}\t{s_min}\t{s_max}\n"
            )

    # 03-06: Binned counts and proportions
    def write_category_tables(field: str, count_name: str, prop_name: str) -> None:
        with (args.outdir / count_name).open("w", encoding="utf-8", newline="\n") as c_out, (
            args.outdir / prop_name
        ).open("w", encoding="utf-8", newline="\n") as p_out:
            hdr = "Chromosome\t" + "\t".join(CATEGORY_ORDER) + "\tTotal_Genes\n"
            c_out.write(hdr)
            p_out.write(hdr)
            for chrom in chrom_order:
                recs = by_chrom[chrom]
                cnt = Counter(str(r[field]) for r in recs)
                total = len(recs)
                c_vals = [str(cnt[cat]) for cat in CATEGORY_ORDER]
                p_vals = [f"{cnt[cat] / total:.6f}" if total else "0.000000" for cat in CATEGORY_ORDER]
                c_out.write(f"{chrom}\t" + "\t".join(c_vals) + f"\t{total}\n")
                p_out.write(f"{chrom}\t" + "\t".join(p_vals) + "\t1.000000\n")

    write_category_tables(
        "gcHap_Category",
        "03_gchap_category_gene_counts_by_chromosome.tsv",
        "04_gchap_category_gene_proportions_by_chromosome.tsv",
    )
    write_category_tables(
        "Site_Category",
        "05_site_category_gene_counts_by_chromosome.tsv",
        "06_site_category_gene_proportions_by_chromosome.tsv",
    )

    # 07: Overall summary
    all_g = [int(r["gcHap_Count"]) for r in gene_records]
    all_s = [int(r["Site_Count"]) for r in gene_records]
    n_genes, g_sum, g_mean, g_med, g_min, g_max = summarize_values(all_g)
    _, s_sum, s_mean, s_med, s_min, s_max = summarize_values(all_s)
    a_genes = [r for r in gene_records if r["Subgenome"] == "A"]
    d_genes = [r for r in gene_records if r["Subgenome"] == "D"]

    with (args.outdir / "07_overall_summary.tsv").open("w", encoding="utf-8", newline="\n") as out:
        out.write("Item\tValue\n")
        items = [
            ("Total_Genes", n_genes),
            ("A_Subgenome_Genes", len(a_genes)),
            ("D_Subgenome_Genes", len(d_genes)),
            ("Total_gcHaps", g_sum),
            ("Mean_gcHaps_per_gene", f"{g_mean:.4f}"),
            ("Median_gcHaps_per_gene", f"{g_med:.2f}"),
            ("Min_gcHaps_per_gene", g_min),
            ("Max_gcHaps_per_gene", g_max),
            ("Total_nsSNP_Sites", s_sum),
            ("Mean_Sites_per_gene", f"{s_mean:.4f}"),
            ("Median_Sites_per_gene", f"{s_med:.2f}"),
            ("Min_Sites_per_gene", s_min),
            ("Max_Sites_per_gene", s_max),
            ("Length_Inconsistent_Genes", inconsistent_len_genes),
            ("Skipped_Invalid_Files", skipped_files),
        ]
        for k, v in items:
            out.write(f"{k}\t{v}\n")

    print(
        f"[05_qc_gchap_stats] QC summary complete: {n_genes} genes, {g_sum} gcHaps, "
        f"{s_sum} nsSNP sites, {inconsistent_len_genes} inconsistent files -> {args.outdir}"
    )


if __name__ == "__main__":
    main()
