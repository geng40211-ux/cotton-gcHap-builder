#!/usr/bin/env bash
# ==============================================================================
# hpc_submit_template.sh
#
# Purpose:
#   Parameterized HPC job template (Slurm / SkyForm CSUB compatible) to run
#   03_build_gchap.py in parallel across chromosomes (A01-A13, D01-D13),
#   replacing 27 separate per-chromosome job scripts.
#
# Usage (Slurm array):
#   sbatch --array=0-25 docs/hpc_submit_template.sh \
#     --sites results/02_nssnp/nonsynonymous_sites.tsv \
#     --input path/to/hapmap_or_vcf \
#     --outdir results/03_gchap
#
# Usage (Local / single-node loop):
#   bash docs/hpc_submit_template.sh --chrom A01 --sites ... --input ... --outdir ...
# ==============================================================================
#SBATCH --job-name=gchap_build
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/gchap_%A_%a.out
#SBATCH --error=logs/gchap_%A_%a.err

set -euo pipefail

CHROMS=(
  A01 A02 A03 A04 A05 A06 A07 A08 A09 A10 A11 A12 A13
  D01 D02 D03 D04 D05 D06 D07 D08 D09 D10 D11 D12 D13
)

SITES=""
INPUT=""
OUTDIR="./results_gchap"
CHROM=""
MISSING_CHAR="N"
SCRIPT_PATH="scripts/03_build_gchap.py"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --sites) SITES="$2"; shift 2 ;;
        --input) INPUT="$2"; shift 2 ;;
        --outdir) OUTDIR="$2"; shift 2 ;;
        --chrom) CHROM="$2"; shift 2 ;;
        --missing-char) MISSING_CHAR="$2"; shift 2 ;;
        --script) SCRIPT_PATH="$2"; shift 2 ;;
        -h|--help)
            sed -n '1,25p' "$0"
            exit 0
            ;;
        *) echo "Unknown argument: $1" >&2; exit 1 ;;
    esac
done

if [[ -z "$CHROM" ]]; then
    if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
        CHROM="${CHROMS[$SLURM_ARRAY_TASK_ID]}"
    else
        CHROM="$(IFS=,; echo "${CHROMS[*]}")"
    fi
fi

if [[ -z "$SITES" || -z "$INPUT" ]]; then
    echo "Error: --sites and --input are required." >&2
    exit 1
fi

mkdir -p "$(dirname "$OUTDIR")" logs
python3 "$SCRIPT_PATH" \
    --sites "$SITES" \
    --input "$INPUT" \
    --chrom "$CHROM" \
    --missing-char "$MISSING_CHAR" \
    --outdir "${OUTDIR}/chr_${CHROM//,/_}"
