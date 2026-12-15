#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
04_build_gchap_matrix.py

Purpose:
  Convert per-gene gcHap files (Hap / Sequence / SampleCount / Samples) into
  accession-level dataset representations:
    1) Gene x Sample summary matrix (`gchap_gene_sample_matrix.tsv`), where each
       cell stores `<HapID>:<Sequence>` (e.g., `Hap3:TGA-`).
    2) Optional per-sample TSV profiles (`per_sample/<Sample>.tsv`) if requested.

Inputs:
  --gchap-dir         Directory containing per-gene `*.txt` gcHap files.
  --samples           Optional sample order / subset file (one sample ID per line).

Outputs (inside --outdir):
  gchap_gene_sample_matrix.tsv   Gene-by-sample gcHap genotype matrix
  per_sample/<Sample>.tsv        Optional per-sample transposed profiles
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def gene_sort_key(path: Path) -> tuple[int, int, str]:
    name = path.stem
    m = re.search(r"Gh_([A-Za-z]+)(\d+)G(\d+)", name)
    if not m:
        return (99, 9999, name)
    prefix = m.group(1).upper()
    chrom_num = int(m.group(2))
    order = {"A": 1, "D": 2, "S": 3}
    return (order.get(prefix, 50), chrom_num, name)


def parse_gene_file(path: Path) -> dict[str, str]:
    sample_to_gchap: dict[str, str] = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            return sample_to_gchap
        reader.fieldnames = [c.strip() if c else c for c in reader.fieldnames]
        for row in reader:
            hap_id = (row.get("Hap") or row.get("HapID") or "").strip()
            seq = (row.get("Sequence") or "").strip()
            samples_raw = (row.get("Samples") or "").strip()
            if not hap_id or not seq or not samples_raw:
                continue
            label = f"{hap_id}:{seq}"
            for sample in samples_raw.split("|"):
                s = sample.strip()
                if s:
                    sample_to_gchap[s] = label
    return sample_to_gchap


def discover_samples(gene_files: list[Path], samples_file: Path | None) -> list[str]:
    if samples_file is not None:
        if not samples_file.exists():
            raise FileNotFoundError(f"Samples file not found: {samples_file}")
        with samples_file.open("r", encoding="utf-8") as handle:
            samples = [line.strip().split("\t")[0] for line in handle if line.strip() and not line.startswith("#")]
        return samples

    # Infer union of sample IDs from the first file (or all files if needed)
    sample_set: set[str] = set()
    for gf in gene_files:
        mapping = parse_gene_file(gf)
        if mapping:
            sample_set.update(mapping.keys())
            break
    return sorted(sample_set)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert per-gene gcHap tables into a Gene x Sample summary matrix."
    )
    parser.add_argument("--gchap-dir", type=Path, required=True, help="Directory with per-gene *.txt gcHap files")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory")
    parser.add_argument("--samples", type=Path, default=None, help="Optional sample list file (one ID per line)")
    parser.add_argument("--missing-label", default="NA", help="Cell value if a sample is absent in a gene file")
    parser.add_argument(
        "--write-per-sample",
        action="store_true",
        help="Also write transposed per-sample TSV files (use cautiously for >10k genes in memory)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.gchap_dir.is_dir():
        raise NotADirectoryError(f"gcHap directory not found: {args.gchap_dir}")

    gene_files = sorted(
        [p for p in args.gchap_dir.glob("*.txt") if p.name != "build_summary.tsv"],
        key=gene_sort_key,
    )
    if not gene_files:
        raise RuntimeError(f"No *.txt gcHap files found in {args.gchap_dir}")

    samples = discover_samples(gene_files, args.samples)
    if not samples:
        raise RuntimeError("No sample IDs discovered.")

    args.outdir.mkdir(parents=True, exist_ok=True)
    matrix_path = args.outdir / "gchap_gene_sample_matrix.tsv"

    gene_names: list[str] = []
    per_sample_rows: dict[str, list[str]] = {s: [] for s in samples} if args.write_per_sample else {}

    with matrix_path.open("w", encoding="utf-8", newline="\n") as out:
        out.write("Gene\t" + "\t".join(samples) + "\n")
        for gf in gene_files:
            gene_id = gf.stem
            mapping = parse_gene_file(gf)
            if not mapping:
                continue
            gene_names.append(gene_id)
            row_vals = [mapping.get(s, args.missing_label) for s in samples]
            out.write(gene_id + "\t" + "\t".join(row_vals) + "\n")
            if args.write_per_sample:
                for s, val in zip(samples, row_vals):
                    per_sample_rows[s].append(val)

    if args.write_per_sample:
        ps_dir = args.outdir / "per_sample"
        ps_dir.mkdir(parents=True, exist_ok=True)
        header = "Sample\t" + "\t".join(gene_names) + "\n"
        for s in samples:
            with (ps_dir / f"{s}.tsv").open("w", encoding="utf-8", newline="\n") as pf:
                pf.write(header)
                pf.write(s + "\t" + "\t".join(per_sample_rows[s]) + "\n")

    print(
        f"[04_build_gchap_matrix] Wrote matrix ({len(gene_names)} genes x {len(samples)} samples) -> {matrix_path}"
    )


if __name__ == "__main__":
    main()
