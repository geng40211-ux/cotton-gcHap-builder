#!/usr/bin/env bash
# ==============================================================================
# 01_vcf_qc_and_snpeff.sh
#
# Purpose:
#   Step 1 of the cotton gcHap dataset construction pipeline:
#     1) Sample- and site-level SNP quality control (biallelic SNPs, MAF, missing rate).
#     2) Functional variant annotation with SnpEff v4.5.
#     3) Optional subsetting to exonic / coding-sequence regions.
#
# Paper Methods Mapping:
#   "Plant materials, resequencing variants, and quality control" and
#   "Functional annotation of variants and construction of the gcHap dataset"
#   (MAF > 0.05, missing rate < 0.2, 3,277 accessions, 6,711,614 SNPs, SnpEff v4.5).
#
# Dependencies:
#   - vcftools (>= 0.1.16)
#   - bcftools (>= 1.9)
#   - bgzip / tabix (htslib)
#   - Java + SnpEff (v4.5)
# ==============================================================================

set -euo pipefail

VCF=""
OUTDIR="./results_01_qc_snpeff"
KEEP_SAMPLES=""
REMOVE_SAMPLES=""
MAF="0.05"
MAX_MISSING="0.8"          # VCFtools --max-missing 0.8 corresponds to missing rate < 0.2
EXON_BED=""
SNPEFF_JAR=""
SNPEFF_CONFIG=""
SNPEFF_GENOME="TM-1"
JAVA_MEM="8g"
THREADS="4"
SKIP_QC="false"
SKIP_SNPEFF="false"

usage() {
    cat <<EOF
Usage: $0 --vcf <input.vcf.gz> [options]

Required:
  --vcf FILE              Input raw or pre-filtered VCF/VCF.GZ file

Optional QC & Annotation Parameters:
  --outdir DIR            Output directory (default: ./results_01_qc_snpeff)
  --keep FILE             Sample IDs to keep (one per line)
  --remove FILE           Sample IDs to exclude (e.g., low-depth accessions)
  --maf FLOAT             Minimum minor allele frequency (default: 0.05)
  --max-missing FLOAT     VCFtools min non-missing proportion, 1 - missing_rate (default: 0.8)
  --exon-bed FILE         Optional sorted BED file to filter exonic intervals
  --snpeff-jar FILE       Path to snpEff.jar (required unless --skip-snpeff)
  --snpeff-config FILE    Path to snpEff.config (optional if beside snpEff.jar)
  --genome STR            SnpEff genome database name (default: TM-1)
  --java-mem STR          Java heap size for SnpEff (default: 8g)
  --threads INT           Compression/bcftools threads (default: 4)
  --skip-qc               Skip VCFtools QC and annotate --vcf directly
  --skip-snpeff           Run QC only and skip SnpEff annotation
  -h, --help              Show this help message
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --vcf) VCF="$2"; shift 2 ;;
        --outdir) OUTDIR="$2"; shift 2 ;;
        --keep) KEEP_SAMPLES="$2"; shift 2 ;;
        --remove) REMOVE_SAMPLES="$2"; shift 2 ;;
        --maf) MAF="$2"; shift 2 ;;
        --max-missing) MAX_MISSING="$2"; shift 2 ;;
        --exon-bed) EXON_BED="$2"; shift 2 ;;
        --snpeff-jar) SNPEFF_JAR="$2"; shift 2 ;;
        --snpeff-config) SNPEFF_CONFIG="$2"; shift 2 ;;
        --genome) SNPEFF_GENOME="$2"; shift 2 ;;
        --java-mem) JAVA_MEM="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --skip-qc) SKIP_QC="true"; shift ;;
        --skip-snpeff) SKIP_SNPEFF="true"; shift ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Error: Unknown argument: $1" >&2; usage; exit 1 ;;
    esac
done

if [[ -z "$VCF" || ! -f "$VCF" ]]; then
    echo "Error: Input --vcf file is required and must exist." >&2
    exit 1
fi

mkdir -p "$OUTDIR"
CURRENT_VCF="$VCF"

# 1. Sample & Site Quality Control
if [[ "$SKIP_QC" == "false" ]]; then
    command -v vcftools >/dev/null 2>&1 || { echo "Error: vcftools not found in PATH" >&2; exit 1; }
    command -v bgzip >/dev/null 2>&1 || { echo "Error: bgzip not found in PATH" >&2; exit 1; }
    command -v tabix >/dev/null 2>&1 || { echo "Error: tabix not found in PATH" >&2; exit 1; }

    QC_PREFIX="${OUTDIR}/qc_filtered"
    VCF_FLAG="--vcf"
    if [[ "$CURRENT_VCF" == *.gz ]]; then
        VCF_FLAG="--gzvcf"
    fi

    QC_ARGS=(
        "$VCF_FLAG" "$CURRENT_VCF"
        --min-alleles 2 --max-alleles 2 --remove-indels
        --maf "$MAF"
        --max-missing "$MAX_MISSING"
        --recode --recode-INFO-all
        --stdout
    )
    if [[ -n "$KEEP_SAMPLES" ]]; then
        QC_ARGS+=(--keep "$KEEP_SAMPLES")
    fi
    if [[ -n "$REMOVE_SAMPLES" ]]; then
        QC_ARGS+=(--remove "$REMOVE_SAMPLES")
    fi

    echo "[Step 1/3] Running VCFtools QC (MAF > ${MAF}, max-missing >= ${MAX_MISSING})..."
    vcftools "${QC_ARGS[@]}" | bgzip -@ "$THREADS" -c > "${QC_PREFIX}.vcf.gz"
    tabix -p vcf "${QC_PREFIX}.vcf.gz"
    CURRENT_VCF="${QC_PREFIX}.vcf.gz"
    echo "  -> QC VCF written to: ${CURRENT_VCF}"
fi

# 2. Functional Annotation with SnpEff
if [[ "$SKIP_SNPEFF" == "false" ]]; then
    if [[ -z "$SNPEFF_JAR" || ! -f "$SNPEFF_JAR" ]]; then
        echo "Error: --snpeff-jar must point to an existing snpEff.jar (or pass --skip-snpeff)." >&2
        exit 1
    fi
    command -v java >/dev/null 2>&1 || { echo "Error: java not found in PATH" >&2; exit 1; }
    command -v bgzip >/dev/null 2>&1 || { echo "Error: bgzip not found in PATH" >&2; exit 1; }
    command -v tabix >/dev/null 2>&1 || { echo "Error: tabix not found in PATH" >&2; exit 1; }

    ANNOT_VCF="${OUTDIR}/annotated_variants.vcf.gz"
    SNPEFF_ARGS=(-Xmx"${JAVA_MEM}" -jar "$SNPEFF_JAR" -v)
    if [[ -n "$SNPEFF_CONFIG" ]]; then
        SNPEFF_ARGS+=(-c "$SNPEFF_CONFIG")
    fi
    SNPEFF_ARGS+=("$SNPEFF_GENOME" "$CURRENT_VCF")

    echo "[Step 2/3] Running SnpEff annotation (genome: ${SNPEFF_GENOME})..."
    java "${SNPEFF_ARGS[@]}" | bgzip -@ "$THREADS" -c > "$ANNOT_VCF"
    tabix -p vcf "$ANNOT_VCF"
    CURRENT_VCF="$ANNOT_VCF"
    echo "  -> Annotated VCF written to: ${CURRENT_VCF}"
fi

# 3. Optional Exonic Filtering via BED
if [[ -n "$EXON_BED" ]]; then
    command -v bcftools >/dev/null 2>&1 || { echo "Error: bcftools not found in PATH" >&2; exit 1; }
    EXON_VCF="${OUTDIR}/exonic_annotated_variants.vcf.gz"
    echo "[Step 3/3] Filtering exonic regions using ${EXON_BED}..."
    bcftools view --threads "$THREADS" -R "$EXON_BED" -Oz -o "$EXON_VCF" "$CURRENT_VCF"
    tabix -p vcf "$EXON_VCF"
    echo "  -> Exonic VCF written to: ${EXON_VCF}"
fi

echo "Done."
