# Quick Start Guide - DiCE-Duan Project

## Immediate Test Run (5 minutes)

This guide will get you running the complete pipeline with dummy data in under 5 minutes.

### Step 1: Setup Environment (1 minute)

```bash
# Navigate to project
cd dice_duan_project

# Install Python dependencies
pip install -r requirements.txt

# Verify installation
python3 -c "import pandas, numpy, scipy; print('✓ Python packages OK')"
```

### Step 2: Build C++ Engine (2 minutes)

```bash
# Build with CMake
mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc)
cd ..

# Verify build
if [ -f build/dice_analyzer ]; then
    echo "✓ C++ engine built successfully"
else
    echo "✗ Build failed - check compiler"
fi
```

### Step 3: Run Test Pipeline (2 minutes)

```bash
# Execute with dummy data
./run_pipeline.sh --test
```

**What happens**:
1. Generates 100 synthetic genes with realistic correlations
2. Creates dummy KEGG/BioGRID networks
3. Computes weighted networks for "normal" and "tumor"
4. Runs Duan 2025 algorithm to compute centralities
5. Identifies top DiCE genes
6. Performs virtual knockout analysis

### Step 4: View Results

```bash
# Check output directory
ls -lh data/results/

# View top 20 DiCE genes
head -21 data/results/dice_genes_top500.txt | column -t

# Visualize results
python3 src/python/post_analysis.py \
    --dice-file data/results/dice_genes_top500.txt \
    --visualize \
    --output-dir figures
```

## Expected Output

```
=== Top 20 DiCE Genes ===
gene    final_rank  ensemble_score  delta_betweenness  delta_eigenvector
GENE42  1           0.9876          0.0234             0.0456
GENE17  2           0.9654          0.0198             0.0432
GENE89  3           0.9543          0.0211             0.0389
...
```

## Troubleshooting Quick Fixes

### "pip install failed"
```bash
# Use virtual environment
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

### "CMake not found"
```bash
# Ubuntu/Debian
sudo apt-get install cmake build-essential

# macOS
brew install cmake
```

### "g++ too old"
```bash
# Check version
g++ --version  # Need 9.0+

# Ubuntu - install newer version
sudo apt-get install g++-11
export CXX=g++-11
```

## Next Steps - Real Data

Once the test run completes successfully:

### 1. Download Real Data

```bash
# Create data directories
mkdir -p data/raw/{kegg,biogrid,expression}

# Download BioGRID (required)
cd data/raw/biogrid
wget "https://downloads.thebiogrid.org/Download/BioGRID/Latest-Release/BIOGRID-ALL-LATEST.tab2.zip"
unzip BIOGRID-ALL-LATEST.tab2.zip
cd ../../..

# For KEGG and expression data, see main README.md
```

### 2. Run Real Pipeline

```bash
# Place your data files:
# - data/raw/kegg/*.xml
# - data/raw/biogrid/BIOGRID-ALL-*.tab2.txt
# - data/raw/expression/expression_normal.txt
# - data/raw/expression/expression_tumor.txt

# Run full analysis
./run_pipeline.sh
```

### 3. Analyze Results

```bash
# Generate visualizations
python3 src/python/post_analysis.py \
    --dice-file data/results/dice_genes_top500.txt \
    --visualize

# Export for enrichment analysis
python3 src/python/post_analysis.py \
    --dice-file data/results/dice_genes_top500.txt \
    --export-enrichr enrichr_genes.txt \
    --top-n 200

# Upload enrichr_genes.txt to:
# - https://maayanlab.cloud/Enrichr/
# - https://david.ncifcrf.gov/
# - https://biit.cs.ut.ee/gprofiler/
```

## Performance Expectations

| Dataset Size | Runtime | Memory |
|--------------|---------|--------|
| Test (100 genes) | ~30 sec | ~100 MB |
| Small (1K genes) | ~2 min | ~200 MB |
| Medium (5K genes) | ~15 min | ~500 MB |
| Large (20K genes) | ~2 hours | ~2 GB |

## Common Issues

**Issue**: "ModuleNotFoundError: No module named 'pandas'"
**Fix**: `pip install pandas numpy scipy`

**Issue**: "Permission denied: ./run_pipeline.sh"
**Fix**: `chmod +x run_pipeline.sh`

**Issue**: "C++ compilation error"
**Fix**: Check g++ version ≥ 9.0, cmake ≥ 3.10

**Issue**: "Out of memory"
**Fix**: Use smaller dataset or increase swap space

## Validation

Your test run is successful if you see:

```
[INFO] === Pipeline Complete ===

Results saved in: data/results/

Output files:
  - dice_genes.txt
  - dice_genes_top500.txt
  - centrality_normal.txt
  - centrality_tumor.txt
  - knockout_analysis.txt

Top 10 DiCE genes:
  1. GENE42 (score: 0.987654)
  2. GENE17 (score: 0.965432)
  ...
```

## Getting Help

1. Check main **README.md** for detailed documentation
2. Review error messages in terminal output
3. Verify data file formats match specifications
4. Open an issue on GitHub with error logs

## What's Next?

After successful test:
1. ✅ Download real biological data (see README.md)
2. ✅ Run full pipeline with your cancer type
3. ✅ Perform enrichment analysis on DiCE genes
4. ✅ Validate top candidates with literature
5. ✅ Visualize networks in Cytoscape
6. ✅ Plan experimental validation

Good luck with your analysis! 🧬🔬
