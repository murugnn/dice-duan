#!/bin/bash

# ============================================================================
# DiCE-Duan Complete Pipeline
# Integrates KEGG/BioGRID networks with gene expression for differential
# centrality analysis using the Duan 2025 SSSP algorithm
# ============================================================================

set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Log functions
log_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

log_warn() {
    echo -e "${YELLOW}[WARN]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# ============================================================================
# Configuration
# ============================================================================

# Project root
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$PROJECT_ROOT"

# Directories
DATA_DIR="$PROJECT_ROOT/data"
RAW_DIR="$DATA_DIR/raw"
PROCESSED_DIR="$DATA_DIR/processed"
RESULTS_DIR="$DATA_DIR/results"

KEGG_DIR="$RAW_DIR/kegg"
BIOGRID_FILE="$RAW_DIR/biogrid/BIOGRID-ALL-5.0.253.tab2.txt"
EXPR_DIR="$RAW_DIR/expression"

# Python and C++ binaries
PYTHON="python3"
CPP_BIN="$PROJECT_ROOT/build/dice_analyzer"

# Create directories
mkdir -p "$PROCESSED_DIR/networks" "$PROCESSED_DIR/weighted" "$RESULTS_DIR"

# ============================================================================
# Parse command line arguments
# ============================================================================

MODE="full"  # full, test, or custom
USE_DUMMY=false
SKIP_BUILD=false

while [[ $# -gt 0 ]]; do
    case $1 in
        --test)
            MODE="test"
            USE_DUMMY=true
            shift
            ;;
        --skip-build)
            SKIP_BUILD=true
            shift
            ;;
        --help)
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --test          Run with dummy data"
            echo "  --skip-build    Skip C++ compilation"
            echo "  --help          Show this help message"
            exit 0
            ;;
        *)
            log_error "Unknown option: $1"
            exit 1
            ;;
    esac
done

# ============================================================================
# Step 0: Build C++ Engine
# ============================================================================

if [ "$SKIP_BUILD" = false ]; then
    log_info "Building C++ Duan engine..."
    
    mkdir -p build
    cd build
    cmake -DCMAKE_BUILD_TYPE=Release ..
    make -j$(nproc)
    cd "$PROJECT_ROOT"
    
    if [ ! -f "$CPP_BIN" ]; then
        log_error "Failed to build C++ engine"
        exit 1
    fi
    
    log_info "C++ engine built successfully"
else
    log_warn "Skipping C++ build"
fi

# ============================================================================
# Step 0.5: Generate dummy data if in test mode
# ============================================================================

if [ "$USE_DUMMY" = true ]; then
    log_info "Generating dummy data for testing..."
    
    $PYTHON src/python/generate_dummy_data.py \
        --output-dir "$DATA_DIR/dummy" \
        --n-genes 100 \
        --n-samples 30
    
    # Update paths to use dummy data
    KEGG_DIR="$DATA_DIR/dummy/kegg"
    BIOGRID_FILE="$DATA_DIR/dummy/biogrid/BIOGRID-dummy.tab2.txt"
    EXPR_DIR="$DATA_DIR/dummy/expression"
fi

# ============================================================================
# Phase 1: Data Engineering - Network Construction
# ============================================================================

log_info "=== Phase 1: Network Construction ==="

# Step 1.1: Parse KEGG
log_info "Parsing KEGG pathways..."
KEGG_OUTPUT="$PROCESSED_DIR/networks/kegg_interactions.txt"

$PYTHON src/python/parse_kegg.py \
    --kegg-dir "$KEGG_DIR" \
    --output "$KEGG_OUTPUT"

if [ ! -f "$KEGG_OUTPUT" ]; then
    log_error "KEGG parsing failed"
    exit 1
fi

# Step 1.2: Parse BioGRID
log_info "Parsing BioGRID interactions..."
BIOGRID_OUTPUT="$PROCESSED_DIR/networks/biogrid_interactions.txt"

$PYTHON src/python/parse_biogrid.py \
    --input "$BIOGRID_FILE" \
    --output "$BIOGRID_OUTPUT" \
    --organism 9606

# Step 1.3: Merge networks
log_info "Merging KEGG and BioGRID networks..."
MERGED_NETWORK="$PROCESSED_DIR/networks/merged_network.txt"

$PYTHON src/python/merge_networks.py \
    --kegg "$KEGG_OUTPUT" \
    --biogrid "$BIOGRID_OUTPUT" \
    --output "$MERGED_NETWORK"

if [ ! -f "$MERGED_NETWORK" ]; then
    log_error "Network merging failed"
    exit 1
fi

# ============================================================================
# Phase 2: Network Weighting with Expression Data
# ============================================================================

log_info "=== Phase 2: Network Weighting ==="

# Check for expression files
NORMAL_EXPR="$EXPR_DIR/expression_normal.txt"
TUMOR_EXPR="$EXPR_DIR/expression_tumor.txt"

if [ ! -f "$NORMAL_EXPR" ]; then
    log_error "Normal expression file not found: $NORMAL_EXPR"
    log_info "Please provide gene expression data"
    exit 1
fi

if [ ! -f "$TUMOR_EXPR" ]; then
    log_error "Tumor expression file not found: $TUMOR_EXPR"
    log_info "Please provide gene expression data"
    exit 1
fi

# Step 2.1: Weight network with normal expression
log_info "Weighting network with normal expression..."
NORMAL_WEIGHTED="$PROCESSED_DIR/weighted/network_normal.txt"

$PYTHON src/python/weight_network.py \
    --network "$MERGED_NETWORK" \
    --expression "$NORMAL_EXPR" \
    --output "$NORMAL_WEIGHTED" \
    --scale 1000

# Step 2.2: Weight network with tumor expression
log_info "Weighting network with tumor expression..."
TUMOR_WEIGHTED="$PROCESSED_DIR/weighted/network_tumor.txt"

$PYTHON src/python/weight_network.py \
    --network "$MERGED_NETWORK" \
    --expression "$TUMOR_EXPR" \
    --output "$TUMOR_WEIGHTED" \
    --scale 1000

# ============================================================================
# Phase 3: Centrality Computation (C++ Engine)
# ============================================================================

log_info "=== Phase 3: Computing Network Centralities ==="

NORMAL_INT="${NORMAL_WEIGHTED/.txt/_int.txt}"
TUMOR_INT="${TUMOR_WEIGHTED/.txt/_int.txt}"

if [ ! -f "$CPP_BIN" ]; then
    log_error "C++ engine not found. Please build first."
    exit 1
fi

log_info "Running Duan 2025 algorithm on normal and tumor networks..."

$CPP_BIN \
    "$NORMAL_INT" \
    "$TUMOR_INT" \
    "$RESULTS_DIR"

if [ $? -ne 0 ]; then
    log_error "C++ analysis failed"
    exit 1
fi

# ============================================================================
# Phase 4: Differential Centrality Analysis
# ============================================================================

log_info "=== Phase 4: Differential Centrality Analysis ==="

NORMAL_CENTRALITY="$RESULTS_DIR/centrality_normal.txt"
TUMOR_CENTRALITY="$RESULTS_DIR/centrality_tumor.txt"

if [ ! -f "$NORMAL_CENTRALITY" ] || [ ! -f "$TUMOR_CENTRALITY" ]; then
    log_error "Centrality files not found"
    exit 1
fi

log_info "Computing differential centrality..."
DICE_GENES="$RESULTS_DIR/dice_genes.txt"

$PYTHON src/python/differential_centrality.py \
    --normal "$NORMAL_CENTRALITY" \
    --tumor "$TUMOR_CENTRALITY" \
    --output "$DICE_GENES" \
    --top-n 500

if [ ! -f "$DICE_GENES" ]; then
    log_error "Differential centrality analysis failed"
    exit 1
fi

# ============================================================================
# Phase 5: Virtual Knockout Analysis (Optional)
# ============================================================================

log_info "=== Phase 5: Virtual Knockout Analysis ==="

# Create gene list from top DiCE genes
TOP_GENES="$RESULTS_DIR/genes_for_knockout.txt"
tail -n +2 "$RESULTS_DIR/dice_genes_top500.txt" | cut -f1 | head -50 > "$TOP_GENES"

log_info "Running virtual knockout analysis on top 50 DiCE genes..."

$CPP_BIN \
    "$NORMAL_INT" \
    "$TUMOR_INT" \
    "$RESULTS_DIR" \
    "$TOP_GENES"

# ============================================================================
# Summary
# ============================================================================

log_info "=== Pipeline Complete ==="
echo ""
echo "Results saved in: $RESULTS_DIR/"
echo ""
echo "Output files:"
echo "  - dice_genes.txt                  Full DiCE gene list with ranks"
echo "  - dice_genes_top500.txt           Top 500 DiCE genes"
echo "  - centrality_normal.txt           Normal network centralities"
echo "  - centrality_tumor.txt            Tumor network centralities"
if [ -f "$RESULTS_DIR/knockout_analysis.txt" ]; then
echo "  - knockout_analysis.txt           Virtual knockout vitality scores"
fi
echo ""

# Display top 10 DiCE genes
echo "Top 10 DiCE genes:"
echo "==================="
head -11 "$RESULTS_DIR/dice_genes_top500.txt" | tail -10 | \
    awk '{printf "  %2d. %s (score: %.6f)\n", NR, $1, $4}'
echo ""

log_info "Next steps:"
echo "  1. Review DiCE genes in $RESULTS_DIR/dice_genes.txt"
echo "  2. Perform functional enrichment analysis (GO/KEGG)"
echo "  3. Visualize network in Cytoscape"
echo "  4. Validate top candidates experimentally"
echo ""
