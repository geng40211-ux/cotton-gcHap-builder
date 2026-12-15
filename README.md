# cotton-gcHap-builder

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-%3E%3D3.9-brightgreen.svg)](requirements.txt)
<!-- [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->

Reproducible **gene-CDS-haplotype (gcHap)** dataset construction, format conversion, and quality-control pipeline accompanying the manuscript:

> **A gene-CDS-haplotype atlas of cotton reveals population differentiation and geographic dispersal**  
> *Genome Biology* (Research article)

---

## Overview

This repository provides the core, end-to-end codebase for constructing the cotton **gcHap** dataset from quality-controlled resequencing variants:

1. **Variant QC & Functional Annotation (`scripts/01_vcf_qc_and_snpeff.sh`)**: Filters biallelic SNPs (`MAF > 0.05`, missing rate `< 0.2`) and annotates coding consequences using **SnpEff v4.5**.
2. **Nonsynonymous CDS SNP Extraction (`scripts/02_extract_nssnp_sites.py`)**: Streams SnpEff `ANN` fields from `.vcf` / `.vcf.gz`, extracts nonsynonymous coding variants (`missense_variant`, `stop_gained`, `stop_lost`, `start_lost`) on the 26 primary chromosomes (`A01–A13`, `D01–D13`), and outputs a deduplicated, coordinate-sorted nsSNP table.
3. **Per-Gene gcHap Assembly (`scripts/03_build_gchap.py`)**: Single-pass, chromosome-indexed Python assembler supporting both **HapMap** and **VCF/VCF.GZ** inputs. For each gene, nsSNP sites are ordered by ascending physical position, sample genotypes are concatenated (homozygotes, IUPAC heterozygotes, and missing encoded as `N` by default; `-` optionally supported), and distinct alleles are labeled `Hap1`, `Hap2`, ... without haplotype-frequency filtering.
4. **Dataset Representation Conversion (`scripts/04_build_gchap_matrix.py`)**: Converts per-gene gcHap tables into a unified `Gene × Sample` genotype matrix (`HapX:Sequence`) and optional per-sample accession profiles for downstream population and association workflows.
5. **Dataset QC & Chromosomal Summary (`scripts/05_qc_gchap_stats.py`)**: Audits sequence-length consistency across genes and summarizes gene counts, total gcHaps, total nsSNPs, and per-gene site/gcHap distributions across `A01–A13` and `D01–D13`.

> **Design Note**: All Python scripts (`02`–`05`) depend exclusively on the Python (`>=3.9`) standard library for portability and speed on both workstations and HPC clusters.

---

## Repository Structure

```text
cotton-gcHap-builder/
├── README.md
├── LICENSE
├── CITATION.cff
├── environment.yml
├── requirements.txt
├── .gitignore
├── run_example.sh
├── docs/
│   ├── DATA_AVAILABILITY.md
│   └── hpc_submit_template.sh
├── example_data/
│   ├── sample_annotated.vcf
│   ├── samples.txt
│   └── hapmap/
│       ├── A01.example.hapmap
│       └── D05.example.hapmap
└── scripts/
    ├── 01_vcf_qc_and_snpeff.sh
    ├── 02_extract_nssnp_sites.py
    ├── 03_build_gchap.py
    ├── 04_build_gchap_matrix.py
    └── 05_qc_gchap_stats.py
```

---

## Software Requirements

| Tool | Version Used in Manuscript | Role |
|---|---|---|
| Python | >= 3.9 (tested on 3.11.5) | Core nsSNP extraction, gcHap assembly, matrix conversion & QC |
| VCFtools | v0.1.16 | Site/sample SNP quality control (`--maf`, `--max-missing`) |
| BCFtools | >= v1.9 | Region/exon filtering & VCF manipulation |
| htslib (`bgzip`/`tabix`) | >= v1.9 | Block compression & indexing |
| SnpEff | v4.5 | Functional annotation (`ANN` field) against TM-1_CRI |

To install the CLI dependencies via Mamba/Conda:

```bash
mamba env create -f environment.yml
conda activate cotton-gchap-builder
```

---

## Quick Start (Synthetic Example Verification)

Run the self-contained verification test (~1 second, no external packages required):

```bash
bash run_example.sh
```

This runs Steps `02`–`05` on `example_data/`, verifies that VCF mode and HapMap mode produce identical per-gene gcHap files, generates the `Gene × Sample` matrix, and prints the dataset QC summary.

---

## Full-Scale Pipeline Usage

### Step 1: SNP Quality Control & SnpEff Annotation

```bash
bash scripts/01_vcf_qc_and_snpeff.sh \
  --vcf raw_variants.vcf.gz \
  --remove low_depth_samples.txt \
  --maf 0.05 \
  --max-missing 0.8 \
  --snpeff-jar /path/to/snpEff.jar \
  --snpeff-config /path/to/snpEff.config \
  --genome TM-1 \
  --threads 8 \
  --outdir results/01_qc_snpeff
```

*(If you already have a SnpEff-annotated VCF, skip directly to Step 2.)*

### Step 2: Extract Nonsynonymous CDS SNPs

```bash
python3 scripts/02_extract_nssnp_sites.py \
  --vcf results/01_qc_snpeff/annotated_variants.vcf.gz \
  --chrom-regex '^(A|D)(0[1-9]|1[0-3])$' \
  --write-detailed \
  --outdir results/02_nssnp
```

Key output: `results/02_nssnp/nonsynonymous_sites.tsv` (6-column coordinate-sorted nsSNP table).

### Step 3: Build Per-Gene gcHaps

From a **VCF/VCF.GZ** file:

```bash
python3 scripts/03_build_gchap.py \
  --sites results/02_nssnp/nonsynonymous_sites.tsv \
  --input results/01_qc_snpeff/annotated_variants.vcf.gz \
  --input-format vcf \
  --missing-char N \
  --outdir results/03_gchap
```

Or from a directory of **per-chromosome HapMap** files (or submit across chromosomes via `docs/hpc_submit_template.sh`):

```bash
python3 scripts/03_build_gchap.py \
  --sites results/02_nssnp/nonsynonymous_sites.tsv \
  --input path/to/hapmap_dir \
  --input-format hapmap \
  --missing-char N \
  --outdir results/03_gchap
```

Each output file `results/03_gchap/per_gene/<GENE>.txt` contains:

```text
Hap	Sequence	SampleCount	Samples
Hap1	AAA	2	ACC01|ACC06
Hap2	ARA	1	ACC02
...
```

### Step 4: Convert to Accession-Level Matrix (Optional)

To reshape per-gene files into a unified `Gene × Sample` table (`HapX:Sequence`) and optional per-sample profiles:

```bash
python3 scripts/04_build_gchap_matrix.py \
  --gchap-dir results/03_gchap/per_gene \
  --samples path/to/accessions.txt \
  --outdir results/04_matrix
```

### Step 5: Dataset Quality Control & Chromosomal Summary

To audit site-length consistency and generate per-gene, per-chromosome, and overall counts:

```bash
python3 scripts/05_qc_gchap_stats.py \
  --gchap-dir results/03_gchap/per_gene \
  --outdir results/05_qc
```

---

## Data Availability & Contact

See [docs/DATA_AVAILABILITY.md](docs/DATA_AVAILABILITY.md) for details on accessing the 3K-TCG panel and `Additional file 2` (`Supplementary Tables S1–S3`).

For correspondence regarding the study or dataset:
- Xiongming Du (`duxiongming@caas.cn`)
- Hongge Li (`lihongge@caas.cn`)
- Shoupu He (`heshoupu@caas.cn`)

## Citation

If you use this pipeline, please cite the manuscript and associated software archive (see [CITATION.cff](CITATION.cff)).
