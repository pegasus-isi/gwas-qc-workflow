#!/bin/bash
#
# Manual test script for GWAS QC workflow
# Tests each pipeline step locally before running with Pegasus.
#
# Usage:
#   ./run_manual.sh [--use-container] [--skip-download]
#

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TEST_DATA_DIR="${SCRIPT_DIR}/test_data"
OUTPUT_DIR="${SCRIPT_DIR}/test_output"
CONTAINER_SIF="${CONTAINER_SIF:-Apptainer/GWAS_QC_Container.sif}"

# Parse arguments
USE_CONTAINER=false
SKIP_DOWNLOAD=false

while [[ $# -gt 0 ]]; do
    case $1 in
        --use-container)
            USE_CONTAINER=true
            shift
            ;;
        --skip-download)
            SKIP_DOWNLOAD=true
            shift
            ;;
        *)
            echo "Unknown argument: $1"
            echo "Usage: $0 [--use-container] [--skip-download]"
            exit 1
            ;;
    esac
done

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m'

log_info()    { echo -e "${BLUE}[INFO]${NC} $1"; }
log_success() { echo -e "${GREEN}[SUCCESS]${NC} $1"; }
log_warning() { echo -e "${YELLOW}[WARNING]${NC} $1"; }
log_error()   { echo -e "${RED}[ERROR]${NC} $1"; }
log_step()    { echo ""; echo -e "${GREEN}========================================${NC}"; echo -e "${GREEN}STEP: $1${NC}"; echo -e "${GREEN}========================================${NC}"; }

# Apptainer runner. --bind replaces docker's -v, --pwd replaces -w.
run_cmd() {
    if [ "$USE_CONTAINER" = true ]; then
        apptainer exec \
            --bind "${TEST_DATA_DIR}:/data" \
            --bind "${OUTPUT_DIR}:/output" \
            --pwd /output \
            "${SCRIPT_DIR}/${CONTAINER_SIF}" \
            "$@"
    else
        "$@"
    fi
}

echo ""
echo "=============================================="
echo "  GWAS QC Workflow Manual Test"
echo "=============================================="
echo ""
echo "Configuration:"
echo "  Use container: ${USE_CONTAINER}"
echo "  Skip Download: ${SKIP_DOWNLOAD}"
echo "  Test Data Dir: ${TEST_DATA_DIR}"
echo "  Output Dir:    ${OUTPUT_DIR}"
echo ""

mkdir -p "${TEST_DATA_DIR}" "${OUTPUT_DIR}"

# ==============================================================
# Step 0: Generate synthetic test data
# ==============================================================
log_step "Preparing test data"

if [ "$SKIP_DOWNLOAD" = false ]; then
    log_info "Generating synthetic PLINK test data..."

    # Generate minimal test files if they don't exist
    if [ ! -f "${TEST_DATA_DIR}/test.bed" ]; then
        log_info "Creating synthetic BED/BIM/FAM/MAP files..."

        # Create a minimal FAM file (6 columns: FID IID PID MID SEX PHENO)
        cat > "${TEST_DATA_DIR}/test.fam" << 'FAMEOF'
FAM1 IND1 0 0 1 1
FAM2 IND2 0 0 2 2
FAM3 IND3 0 0 1 1
FAM4 IND4 0 0 2 2
FAM5 IND5 0 0 1 1
FAMEOF

        # Create a minimal BIM file (6 columns: CHR SNP CM BP A1 A2)
        cat > "${TEST_DATA_DIR}/test.bim" << 'BIMEOF'
1	rs001	0	100	A	G
1	rs002	0	200	C	T
1	rs003	0	300	A	C
2	rs004	0	100	G	T
2	rs005	0	200	A	T
BIMEOF

        # Create a minimal MAP file (4 columns: CHR SNP CM BP)
        cat > "${TEST_DATA_DIR}/test.map" << 'MAPEOF'
1	rs001	0	100
1	rs002	0	200
1	rs003	0	300
2	rs004	0	100
2	rs005	0	200
MAPEOF

        # Create a minimal BED file (binary, use plink if available)
        if command -v plink &> /dev/null; then
            log_info "Using PLINK to generate BED file..."
            cd "${TEST_DATA_DIR}"
            plink --fam test.fam --bim test.bim --make-bed --out test 2>/dev/null || true
            cd "${SCRIPT_DIR}"
        else
            log_warning "PLINK not found - creating placeholder BED file"
            # Create minimal valid BED header (magic bytes)
            printf '\x6c\x1b\x01' > "${TEST_DATA_DIR}/test.bed"
            # Add 2 bytes per SNP (5 samples = ceil(5/4) = 2 bytes)
            for i in 1 2 3 4 5; do
                printf '\x00\x00' >> "${TEST_DATA_DIR}/test.bed"
            done
        fi

        # Create a placeholder reference panel
        cp "${TEST_DATA_DIR}/test.bed" "${TEST_DATA_DIR}/ref_panel.bed" 2>/dev/null || \
            printf '\x6c\x1b\x01\x00\x00' > "${TEST_DATA_DIR}/ref_panel.bed"
    fi

    log_info "Test data ready"
else
    log_info "Skipping data generation (--skip-download)"
fi

# ==============================================================
# Step 1: MAP file security
# ==============================================================
log_step "1. MAP File Security Check"

log_info "Running map_file_security..."
run_cmd python3 "${SCRIPT_DIR}/bin/map_file_security.py" \
    --map "${TEST_DATA_DIR}/test.map" \
    --bim "${TEST_DATA_DIR}/test.bim" \
    --output-map "${OUTPUT_DIR}/validated_map.map" \
    --output-report "${OUTPUT_DIR}/map_security_report.json"

if [ -f "${OUTPUT_DIR}/validated_map.map" ]; then
    log_success "Step 1 completed"
else
    log_error "Step 1 failed — no output"
    exit 1
fi

# ==============================================================
# Step 2: Auto-map clean
# ==============================================================
log_step "2. Auto-Map Clean and ID Regeneration"

log_info "Running auto_map_clean..."
run_cmd python3 "${SCRIPT_DIR}/bin/auto_map_clean.py" \
    --bed "${TEST_DATA_DIR}/test.bed" \
    --bim "${TEST_DATA_DIR}/test.bim" \
    --fam "${TEST_DATA_DIR}/test.fam" \
    --validated-map "${OUTPUT_DIR}/validated_map.map" \
    --output-bed "${OUTPUT_DIR}/cleaned.bed" \
    --output-bim "${OUTPUT_DIR}/cleaned.bim" \
    --output-fam "${OUTPUT_DIR}/cleaned.fam" \
    --output-id-mapping "${OUTPUT_DIR}/id_mapping.csv"

if [ -f "${OUTPUT_DIR}/id_mapping.csv" ]; then
    log_success "Step 2 completed"
else
    log_warning "Step 2 may have failed (PLINK required for full test)"
fi

# ==============================================================
# Steps 3-6: Left branch (Genotype QC) — requires PLINK
# ==============================================================
log_step "3-6. Genotype QC Branch (requires PLINK)"

if command -v plink &> /dev/null && [ -f "${OUTPUT_DIR}/cleaned.bed" ]; then
    log_info "Running plink_call_rates..."
    run_cmd python3 "${SCRIPT_DIR}/bin/plink_call_rates.py" \
        --bed "${OUTPUT_DIR}/cleaned.bed" \
        --bim "${OUTPUT_DIR}/cleaned.bim" \
        --fam "${OUTPUT_DIR}/cleaned.fam" \
        --output-sample-rates "${OUTPUT_DIR}/sample_call_rates.txt" \
        --output-snp-rates "${OUTPUT_DIR}/snp_call_rates.txt"

    if [ -f "${OUTPUT_DIR}/sample_call_rates.txt" ]; then
        log_success "Step 3 (plink_call_rates) completed"
    fi

    log_info "Running calculate_missing_rate..."
    run_cmd python3 "${SCRIPT_DIR}/bin/calculate_missing_rate.py" \
        --sample-rates "${OUTPUT_DIR}/sample_call_rates.txt" \
        --snp-rates "${OUTPUT_DIR}/snp_call_rates.txt" \
        --threshold 0.95 \
        --output-report "${OUTPUT_DIR}/missing_rate_report.json" \
        --output-filtered-snps "${OUTPUT_DIR}/filtered_snps.txt"

    if [ -f "${OUTPUT_DIR}/missing_rate_report.json" ]; then
        log_success "Step 4 (calculate_missing_rate) completed"
    fi
else
    log_warning "Skipping PLINK-dependent steps (PLINK not available or no cleaned data)"
fi

# ==============================================================
# Summary
# ==============================================================
echo ""
echo "=============================================="
echo "  TEST COMPLETED"
echo "=============================================="
echo ""
echo "Output files in: ${OUTPUT_DIR}"
echo ""
ls -lh "${OUTPUT_DIR}" 2>/dev/null || echo "(no output files)"
echo ""
log_success "Manual test finished. Full pipeline requires PLINK for all steps."
