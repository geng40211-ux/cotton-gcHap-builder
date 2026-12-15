#!/usr/bin/env bash
# End-to-end verification run using the synthetic example dataset.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_ROOT="${1:-${SCRIPT_DIR}/example_output}"

echo "=== Step 1: Extract nonsynonymous CDS sites from SnpEff-annotated VCF ==="
python3 "${SCRIPT_DIR}/scripts/02_extract_nssnp_sites.py" \
    --vcf "${SCRIPT_DIR}/example_data/sample_annotated.vcf" \
    --outdir "${OUT_ROOT}/02_nssnp" \
    --write-detailed

echo "=== Step 2A: Build per-gene gcHaps directly from VCF ==="
python3 "${SCRIPT_DIR}/scripts/03_build_gchap.py" \
    --sites "${OUT_ROOT}/02_nssnp/nonsynonymous_sites.tsv" \
    --input "${SCRIPT_DIR}/example_data/sample_annotated.vcf" \
    --input-format vcf \
    --missing-char N \
    --outdir "${OUT_ROOT}/03_gchap_from_vcf"

echo "=== Step 2B: Build per-gene gcHaps from HapMap directory ==="
python3 "${SCRIPT_DIR}/scripts/03_build_gchap.py" \
    --sites "${OUT_ROOT}/02_nssnp/nonsynonymous_sites.tsv" \
    --input "${SCRIPT_DIR}/example_data/hapmap" \
    --input-format hapmap \
    --hapmap-pattern "{chrom}.example.hapmap" \
    --missing-char N \
    --outdir "${OUT_ROOT}/03_gchap_from_hapmap"

echo "=== Verify VCF and HapMap modes produce identical gcHap files ==="
diff -ru "${OUT_ROOT}/03_gchap_from_vcf/per_gene" "${OUT_ROOT}/03_gchap_from_hapmap/per_gene"
echo "  -> Verified: VCF and HapMap outputs are identical."

echo "=== Step 3: Convert per-gene gcHaps into Gene x Sample matrix ==="
python3 "${SCRIPT_DIR}/scripts/04_build_gchap_matrix.py" \
    --gchap-dir "${OUT_ROOT}/03_gchap_from_vcf/per_gene" \
    --samples "${SCRIPT_DIR}/example_data/samples.txt" \
    --outdir "${OUT_ROOT}/04_matrix" \
    --write-per-sample

echo "=== Step 4: Run dataset QC & chromosomal summary ==="
python3 "${SCRIPT_DIR}/scripts/05_qc_gchap_stats.py" \
    --gchap-dir "${OUT_ROOT}/03_gchap_from_vcf/per_gene" \
    --outdir "${OUT_ROOT}/05_qc"

echo ""
echo "=== Overall QC Summary ==="
cat "${OUT_ROOT}/05_qc/07_overall_summary.tsv"
