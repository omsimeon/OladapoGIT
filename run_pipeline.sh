#!/bin/bash

################################################################################
# Master Pipeline Script for Water Metagenomic Analysis
# This script runs the complete analysis pipeline
################################################################################

set -euo pipefail

echo "============================================================"
echo "Water Metagenomic Analysis Pipeline"
echo "============================================================"
echo "Date: $(date)"
echo ""

# Check if data directories exist
if [ ! -d "data/2022_samples" ] || [ ! -d "data/2023_samples" ]; then
    echo "ERROR: Data directories not found!"
    echo "Please ensure symbolic links are created:"
    echo "  ln -s '/path/to/2022/data' data/2022_samples"
    echo "  ln -s '/path/to/2023/data' data/2023_samples"
    exit 1
fi

# Function to print section headers
print_section() {
    echo ""
    echo "============================================================"
    echo "$1"
    echo "============================================================"
    echo ""
}

# Step 1: Quality Control
print_section "STEP 1: Quality Control"
echo "Running FastQC and quality filtering..."
if bash scripts/01_quality_control.sh; then
    echo "✓ Quality control completed successfully"
else
    echo "✗ Quality control failed"
    exit 1
fi

# Step 2: Taxonomic Classification
print_section "STEP 2: Taxonomic Classification"
echo "Running Kraken2 and Bracken for taxonomic profiling..."
echo ""
echo "NOTE: This step requires Kraken2 database to be installed."
echo "Update the database path in scripts/02_taxonomic_classification.sh"
echo ""
read -p "Have you configured the Kraken2 database path? (y/n) " -n 1 -r
echo
if [[ $REPLY =~ ^[Yy]$ ]]; then
    if bash scripts/02_taxonomic_classification.sh; then
        echo "✓ Taxonomic classification completed successfully"
    else
        echo "✗ Taxonomic classification failed"
        exit 1
    fi
else
    echo "Skipping taxonomic classification. Please configure database and run manually."
fi

# Step 3: Diversity Analysis
print_section "STEP 3: Diversity Analysis"
echo "Running diversity analysis (alpha and beta diversity)..."
if command -v Rscript &> /dev/null; then
    if Rscript scripts/03_diversity_analysis.R; then
        echo "✓ Diversity analysis completed successfully"
    else
        echo "✗ Diversity analysis failed"
        exit 1
    fi
else
    echo "WARNING: R not found. Skipping diversity analysis."
    echo "Install R and required packages, then run: Rscript scripts/03_diversity_analysis.R"
fi

# Step 4: Comparative Analysis
print_section "STEP 4: Comparative Analysis"
echo "Running comparative analysis (temporal and spatial patterns)..."
if python3 scripts/04_comparative_analysis.py; then
    echo "✓ Comparative analysis completed successfully"
else
    echo "✗ Comparative analysis failed"
    exit 1
fi

# Summary
print_section "PIPELINE COMPLETE!"
echo "Results have been saved to:"
echo "  - results/qc/              : Quality control reports"
echo "  - results/taxonomy/        : Taxonomic classification"
echo "  - results/diversity/       : Diversity analysis"
echo "  - results/figures/         : Visualization plots"
echo ""
echo "Next steps:"
echo "  1. Review QC reports: results/qc/multiqc_*.html"
echo "  2. Check taxonomic profiles: results/taxonomy/abundance_tables/"
echo "  3. Explore diversity results: results/diversity/"
echo "  4. View figures: results/figures/"
echo "  5. Interactive analysis: jupyter notebook notebooks/"
echo ""
echo "============================================================"
