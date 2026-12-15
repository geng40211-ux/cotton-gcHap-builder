#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
03_build_gchap.py

Purpose:
  Assemble gene-CDS-haplotypes (gcHaps) per gene from nonsynonymous SNP sites and
  either per-chromosome HapMap files or a VCF/VCF.GZ genotype file.

  This replaces the legacy single-gene Perl script and 27 per-chromosome Slurm copies
  with a single-pass, chromosome-indexed Python builder that:
    1) Reads each chromosome's genotype data only once.
    2) Orders each gene's nsSNP sites by ascending physical coordinate.
    3) Encodes homozygous, heterozygous (standard IUPAC ambiguity), and missing
       genotypes (default: 'N', matching the manuscript Methods; configurable to '-').
    4) Assigns deterministic Hap1, Hap2, ... labels without frequency filtering.

Paper Methods Mapping:
  "Functional annotation of variants and construction of the gcHap dataset"

Outputs (inside --outdir):
  per_gene/<GENE>.txt      Tab-delimited table: Hap, Sequence, SampleCount, Samples (| separated)
  build_summary.tsv        Per-gene summary: Gene, Chrom, Site_Count, gcHap_Count, Sample_Count
"""

from __future__ import annotations

import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import TextIO

IUPAC_MAP = {
    frozenset(("A",)): "A",
    frozenset(("C",)): "C",
    frozenset(("G",)): "G",
    frozenset(("T",)): "T",
    frozenset(("A", "G")): "R",
    frozenset(("C", "T")): "Y",
    frozenset(("G", "C")): "S",
    frozenset(("A", "T")): "W",
    frozenset(("G", "T")): "K",
    frozenset(("A", "C")): "M",
}

VALID_IUPAC = set("ACGTURYSWKMBDHV")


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


def load_nssnp_sites(
    sites_file: Path,
    target_chroms: set[str] | None,
) -> dict[str, dict[str, list[int]]]:
    """Return chrom -> gene -> sorted unique list of nsSNP positions."""
    raw: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    with open_text(sites_file) as handle:
        for line_no, line in enumerate(handle, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if line_no == 1 and parts[0].upper() in {"CHROM", "CHR", "#CHROM"}:
                continue
            if len(parts) < 6:
                raise ValueError(
                    f"Expected >= 6 tab-delimited columns in {sites_file} line {line_no}: {line}"
                )
            chrom = parts[0].strip()
            if target_chroms is not None and chrom not in target_chroms:
                continue
            pos = int(parts[1])
            gene = parts[5].strip()
            raw[chrom][gene].add(pos)

    ordered: dict[str, dict[str, list[int]]] = {}
    for chrom, genes in raw.items():
        ordered[chrom] = {gene: sorted(positions) for gene, positions in sorted(genes.items())}
    return ordered


def encode_hapmap_call(raw_gt: str, missing_char: str) -> str:
    gt = raw_gt.strip().upper()
    if gt in {"", ".", "./.", ".|.", "-", "--", "N", "NN", "NA"}:
        return missing_char
    if len(gt) == 1:
        return gt if gt in VALID_IUPAC else missing_char
    if len(gt) == 2:
        a, b = gt[0], gt[1]
        if a in {"N", "-", "."} or b in {"N", "-", "."}:
            return missing_char
        if a == b:
            return a if a in VALID_IUPAC else missing_char
        return IUPAC_MAP.get(frozenset((a, b)), missing_char)
    return missing_char


def encode_vcf_call(gt_field: str, alleles: list[str], missing_char: str) -> str:
    gt_token = gt_field.split(":", 1)[0]
    if "." in gt_token or not gt_token:
        return missing_char
    sep = "/" if "/" in gt_token else ("|" if "|" in gt_token else None)
    try:
        if sep is None:
            idx = int(gt_token)
            base = alleles[idx].upper()
            return base if len(base) == 1 and base in VALID_IUPAC else missing_char
        a_idx, b_idx = (int(x) for x in gt_token.split(sep, 1))
        a_base = alleles[a_idx].upper()
        b_base = alleles[b_idx].upper()
    except (ValueError, IndexError):
        return missing_char

    if len(a_base) != 1 or len(b_base) != 1:
        return missing_char
    if a_base == b_base:
        return a_base if a_base in VALID_IUPAC else missing_char
    return IUPAC_MAP.get(frozenset((a_base, b_base)), missing_char)


def resolve_hapmap_file(hapmap_path: Path, chrom: str, pattern: str | None) -> Path | None:
    if hapmap_path.is_file():
        return hapmap_path
    candidates: list[Path] = []
    if pattern:
        candidates.append(hapmap_path / pattern.format(chrom=chrom))
    candidates.extend(
        [
            hapmap_path / f"{chrom}.M5M8.snp.vcf.hapmap",
            hapmap_path / f"{chrom}.hapmap",
            hapmap_path / f"{chrom}.hapmap.gz",
        ]
    )
    for cand in candidates:
        if cand.exists():
            return cand
    matches = sorted(hapmap_path.glob(f"{chrom}.*hapmap*"))
    return matches[0] if matches else None


def read_hapmap_positions(
    hapmap_file: Path,
    target_chrom: str,
    needed_positions: set[int],
    missing_char: str,
) -> tuple[list[str], dict[int, list[str]]]:
    samples: list[str] = []
    pos_calls: dict[int, list[str]] = {}
    with open_text(hapmap_file) as handle:
        header = handle.readline()
        if not header:
            return [], {}
        header_cols = header.rstrip("\r\n").split("\t")
        if len(header_cols) < 12:
            raise ValueError(f"Invalid HapMap header (<12 columns) in {hapmap_file}")
        samples = header_cols[11:]

        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 12:
                continue
            if fields[2] != target_chrom:
                continue
            try:
                pos = int(fields[3])
            except ValueError:
                continue
            if pos not in needed_positions:
                continue
            calls = [
                encode_hapmap_call(fields[11 + i] if (11 + i) < len(fields) else "", missing_char)
                for i in range(len(samples))
            ]
            pos_calls[pos] = calls
    return samples, pos_calls


def read_vcf_positions(
    vcf_file: Path,
    needed_by_chrom: dict[str, set[int]],
    missing_char: str,
) -> tuple[list[str], dict[str, dict[int, list[str]]]]:
    samples: list[str] = []
    calls_by_chrom: dict[str, dict[int, list[str]]] = defaultdict(dict)
    with open_text(vcf_file) as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header_cols = line.rstrip("\r\n").split("\t")
                if len(header_cols) < 10:
                    raise ValueError(f"VCF has no sample columns: {vcf_file}")
                samples = header_cols[9:]
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 10:
                continue
            chrom = fields[0]
            target_set = needed_by_chrom.get(chrom)
            if not target_set:
                continue
            try:
                pos = int(fields[1])
            except ValueError:
                continue
            if pos not in target_set:
                continue

            alleles = [fields[3]] + fields[4].split(",")
            gt_idx = 0
            fmt_parts = fields[8].split(":")
            if "GT" in fmt_parts:
                gt_idx = fmt_parts.index("GT")

            row_calls: list[str] = []
            for raw_sample in fields[9:]:
                sub = raw_sample.split(":")
                gt_val = sub[gt_idx] if gt_idx < len(sub) else "."
                row_calls.append(encode_vcf_call(gt_val, alleles, missing_char))
            calls_by_chrom[chrom][pos] = row_calls
    return samples, calls_by_chrom


def write_gene_gchap(
    out_file: Path,
    samples: list[str],
    gene_positions: list[int],
    pos_calls: dict[int, list[str]],
    sort_by: str,
    missing_char: str,
) -> tuple[int, int]:
    """Assemble and write gcHaps for one gene; return (n_sites_found, n_gchaps)."""
    found_positions = [p for p in gene_positions if p in pos_calls]
    if not found_positions:
        return 0, 0

    n_samples = len(samples)
    hap_groups: dict[str, list[str]] = defaultdict(list)
    for idx in range(n_samples):
        seq = "".join(pos_calls[p][idx] for p in found_positions)
        hap_groups[seq].append(samples[idx])

    if sort_by == "count":
        ordered_items = sorted(hap_groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    else:
        ordered_items = sorted(hap_groups.items(), key=lambda kv: kv[0])

    with out_file.open("w", encoding="utf-8", newline="\n") as out:
        out.write("Hap\tSequence\tSampleCount\tSamples\n")
        for hap_idx, (seq, hap_samples) in enumerate(ordered_items, 1):
            out.write(f"Hap{hap_idx}\t{seq}\t{len(hap_samples)}\t{'|'.join(hap_samples)}\n")

    return len(found_positions), len(ordered_items)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build per-gene gcHap files from nsSNP coordinates and HapMap or VCF genotypes."
    )
    parser.add_argument(
        "--sites",
        type=Path,
        required=True,
        help="6-column nonsynonymous_sites.tsv generated by 02_extract_nssnp_sites.py",
    )
    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="Input genotype source: directory of per-chromosome .hapmap files, single .hapmap, or .vcf/.vcf.gz",
    )
    parser.add_argument(
        "--input-format",
        choices=["auto", "hapmap", "vcf"],
        default="auto",
        help="Genotype input format (default: auto)",
    )
    parser.add_argument(
        "--hapmap-pattern",
        default=None,
        help="Optional HapMap filename template when --input is a directory, e.g. '{chrom}.example.hapmap'",
    )
    parser.add_argument(
        "--chrom",
        default=None,
        help="Optional comma-separated chromosome filter (e.g. A01 or A01,D05) for parallel HPC runs",
    )
    parser.add_argument(
        "--missing-char",
        choices=["N", "-"],
        default="N",
        help="Character used to encode missing genotypes (default: N, matching manuscript Methods)",
    )
    parser.add_argument(
        "--sort-by",
        choices=["sequence", "count"],
        default="sequence",
        help="Ordering rule for Hap1, Hap2, ... labels (default: sequence)",
    )
    parser.add_argument("--min-sites", type=int, default=1, help="Minimum matched nsSNPs per gene (default: 1)")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory")
    return parser.parse_args()


def infer_format(input_path: Path, fmt: str) -> str:
    if fmt != "auto":
        return fmt
    name = input_path.name.lower()
    if input_path.is_file() and (name.endswith(".vcf") or name.endswith(".vcf.gz")):
        return "vcf"
    return "hapmap"


def main() -> None:
    args = parse_args()
    if not args.sites.exists():
        raise FileNotFoundError(f"nsSNP sites file not found: {args.sites}")
    if not args.input.exists():
        raise FileNotFoundError(f"Genotype input not found: {args.input}")

    target_chroms = (
        {c.strip() for c in args.chrom.split(",") if c.strip()} if args.chrom else None
    )
    sites_by_chrom = load_nssnp_sites(args.sites, target_chroms)
    if not sites_by_chrom:
        raise RuntimeError("No nsSNP sites loaded for the requested chromosomes.")

    per_gene_dir = args.outdir / "per_gene"
    per_gene_dir.mkdir(parents=True, exist_ok=True)

    fmt = infer_format(args.input, args.input_format)
    summary_rows: list[tuple[str, str, int, int, int]] = []

    if fmt == "vcf":
        needed_by_chrom = {
            chrom: {pos for positions in genes.values() for pos in positions}
            for chrom, genes in sites_by_chrom.items()
        }
        samples, calls_by_chrom = read_vcf_positions(args.input, needed_by_chrom, args.missing_char)
        for chrom in sorted(sites_by_chrom, key=chrom_sort_key):
            pos_calls = calls_by_chrom.get(chrom, {})
            for gene, gene_positions in sites_by_chrom[chrom].items():
                matched_count = sum(1 for p in gene_positions if p in pos_calls)
                if matched_count < args.min_sites:
                    continue
                n_sites, n_haps = write_gene_gchap(
                    per_gene_dir / f"{gene}.txt",
                    samples,
                    gene_positions,
                    pos_calls,
                    args.sort_by,
                    args.missing_char,
                )
                if n_sites >= args.min_sites:
                    summary_rows.append((gene, chrom, n_sites, n_haps, len(samples)))
    else:
        for chrom in sorted(sites_by_chrom, key=chrom_sort_key):
            hm_file = resolve_hapmap_file(args.input, chrom, args.hapmap_pattern)
            if hm_file is None:
                print(f"[Warning] No HapMap file found for chromosome {chrom}; skipping.")
                continue
            needed = {pos for positions in sites_by_chrom[chrom].values() for pos in positions}
            samples, pos_calls = read_hapmap_positions(hm_file, chrom, needed, args.missing_char)
            if not samples or not pos_calls:
                print(f"[Warning] No matching nsSNP sites found in {hm_file} for {chrom}.")
                continue
            for gene, gene_positions in sites_by_chrom[chrom].items():
                matched_count = sum(1 for p in gene_positions if p in pos_calls)
                if matched_count < args.min_sites:
                    continue
                n_sites, n_haps = write_gene_gchap(
                    per_gene_dir / f"{gene}.txt",
                    samples,
                    gene_positions,
                    pos_calls,
                    args.sort_by,
                    args.missing_char,
                )
                if n_sites >= args.min_sites:
                    summary_rows.append((gene, chrom, n_sites, n_haps, len(samples)))

    summary_file = args.outdir / "build_summary.tsv"
    with summary_file.open("w", encoding="utf-8", newline="\n") as out:
        out.write("Gene\tChrom\tSite_Count\tgcHap_Count\tSample_Count\n")
        for gene, chrom, n_sites, n_haps, n_samp in summary_rows:
            out.write(f"{gene}\t{chrom}\t{n_sites}\t{n_haps}\t{n_samp}\n")

    print(
        f"[03_build_gchap] Built gcHap files for {len(summary_rows)} genes "
        f"({sum(r[3] for r in summary_rows)} total gcHaps) -> {per_gene_dir}"
    )


if __name__ == "__main__":
    main()
