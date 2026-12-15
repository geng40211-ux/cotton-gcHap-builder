# Data Availability

Large raw sequencing, VCF, and HapMap files are excluded from this Git repository to keep it lightweight and reproducible.

## Source Genomic Data

- **3K-TCG cotton germplasm panel**: Raw sequencing reads and initial variant resources are obtained from the 3K-TCG cotton germplasm resource cited in the manuscript (3,278 accessions; 3,277 accessions retained after removing one low-depth accession, yielding 6,711,614 high-quality SNPs after site QC with MAF > 0.05 and missing rate < 0.2).
- **Reference genome**: *Gossypium hirsutum* TM-1 (CRI assembly and annotation) used for SnpEff v4.5 database construction (`TM-1`).
- **Accession metadata & summary tables**: Machine-readable accession passport, subpopulation assignments, and chromosomal gcHap summary tables are provided in `Additional file 2` (`Supplementary Tables S1–S3`) accompanying the manuscript.

## Synthetic Verification Data

A self-contained synthetic test dataset is included under `example_data/` (`8` accessions, `3` primary-chromosome genes on `A01` and `D05`, plus non-coding and scaffold `S01` negative controls) so users can verify the complete gcHap construction, matrix conversion, and QC pipeline without downloading multi-gigabyte VCF files.
