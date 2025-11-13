#!/bin/bash

################################################################################
# Functional Profiling with HUMAnN3
# This script performs functional annotation of metagenomic data including:
# - Gene family profiling (UniRef90)
# - Pathway abundance (MetaCyc)
# - Taxonomic stratification of functions
################################################################################

set -euo pipefail

# Configuration
MANIFEST="sample_manifest.csv"
THREADS=16
OUTPUT_DIR="results/functional"
INPUT_DIR="results/qc/cleaned_reads"

# HUMAnN3 database paths (UPDATE THESE!)
CHOCOPHLAN_DB="/path/to/chocophlan"  # ~5.5GB
UNIREF_DB="/path/to/uniref90"        # ~9GB (or uniref50 ~3.5GB)
UTILITY_MAPPING="/path/to/utility_mapping"  # ~600MB

# Create output directories
mkdir -p ${OUTPUT_DIR}/{humann3,merged_tables,stratified,unstratified}

echo "========================================="
echo "Starting Functional Profiling (HUMAnN3)"
echo "========================================="
echo "Date: $(date)"
echo "Threads: ${THREADS}"
echo ""

# Check if databases exist
echo "Checking databases..."
if [ ! -d "${CHOCOPHLAN_DB}" ]; then
    echo "ERROR: ChocoPhlAn database not found at ${CHOCOPHLAN_DB}"
    echo "Download with: humann_databases --download chocophlan full ${CHOCOPHLAN_DB}"
    exit 1
fi

if [ ! -d "${UNIREF_DB}" ]; then
    echo "ERROR: UniRef database not found at ${UNIREF_DB}"
    echo "Download with: humann_databases --download uniref uniref90_diamond ${UNIREF_DB}"
    echo "Or for faster analysis: humann_databases --download uniref uniref50_diamond ${UNIREF_DB}"
    exit 1
fi

echo "✓ Databases found"
echo ""

# Function to process a sample
run_humann3() {
    local SAMPLE_ID=$1
    local READ1=${INPUT_DIR}/${SAMPLE_ID}_R1_clean.fastq.gz
    local READ2=${INPUT_DIR}/${SAMPLE_ID}_R2_clean.fastq.gz

    echo "Processing: ${SAMPLE_ID}"

    # Check if input files exist
    if [ ! -f "${READ1}" ] || [ ! -f "${READ2}" ]; then
        echo "  WARNING: Cleaned reads not found for ${SAMPLE_ID}. Skipping..."
        return
    fi

    # Concatenate paired-end reads for HUMAnN3
    echo "  - Concatenating paired-end reads..."
    cat ${READ1} ${READ2} > ${OUTPUT_DIR}/humann3/${SAMPLE_ID}_concat.fastq.gz

    # Run HUMAnN3
    echo "  - Running HUMAnN3 (this may take 1-2 hours per sample)..."
    humann \
        --input ${OUTPUT_DIR}/humann3/${SAMPLE_ID}_concat.fastq.gz \
        --output ${OUTPUT_DIR}/humann3/${SAMPLE_ID} \
        --nucleotide-database ${CHOCOPHLAN_DB} \
        --protein-database ${UNIREF_DB} \
        --threads ${THREADS} \
        --memory-use maximum \
        --remove-temp-output

    # Clean up concatenated file
    rm ${OUTPUT_DIR}/humann3/${SAMPLE_ID}_concat.fastq.gz

    echo "  ✓ Completed: ${SAMPLE_ID}"
    echo ""
}

export -f run_humann3
export OUTPUT_DIR INPUT_DIR CHOCOPHLAN_DB UNIREF_DB THREADS

# Process samples (one at a time due to memory requirements)
echo "Processing samples from ${MANIFEST}..."
echo ""

tail -n +2 ${MANIFEST} | while IFS=',' read -r sample_id rest; do
    run_humann3 ${sample_id}
done

# ============================================================================
# Merge HUMAnN3 Output Tables
# ============================================================================

echo "========================================="
echo "Merging HUMAnN3 Output Tables"
echo "========================================="
echo ""

# Merge gene families
echo "Merging gene families..."
humann_join_tables \
    --input ${OUTPUT_DIR}/humann3 \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_all.tsv \
    --file_name genefamilies

# Merge pathways
echo "Merging pathway abundances..."
humann_join_tables \
    --input ${OUTPUT_DIR}/humann3 \
    --output ${OUTPUT_DIR}/merged_tables/pathabundance_all.tsv \
    --file_name pathabundance

# Merge pathway coverage
echo "Merging pathway coverage..."
humann_join_tables \
    --input ${OUTPUT_DIR}/humann3 \
    --output ${OUTPUT_DIR}/merged_tables/pathcoverage_all.tsv \
    --file_name pathcoverage

echo "✓ Tables merged"
echo ""

# ============================================================================
# Normalize Tables
# ============================================================================

echo "========================================="
echo "Normalizing Tables"
echo "========================================="
echo ""

# Normalize gene families to CPM (copies per million)
echo "Normalizing gene families..."
humann_renorm_table \
    --input ${OUTPUT_DIR}/merged_tables/genefamilies_all.tsv \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_cpm.tsv \
    --units cpm

# Normalize pathways to relative abundance
echo "Normalizing pathway abundances..."
humann_renorm_table \
    --input ${OUTPUT_DIR}/merged_tables/pathabundance_all.tsv \
    --output ${OUTPUT_DIR}/merged_tables/pathabundance_relab.tsv \
    --units relab

echo "✓ Tables normalized"
echo ""

# ============================================================================
# Stratify Tables (by taxonomy)
# ============================================================================

echo "========================================="
echo "Stratifying and Unstratifying Tables"
echo "========================================="
echo ""

# Split stratified and unstratified
for table in genefamilies_cpm pathabundance_relab pathcoverage_all; do
    echo "Processing ${table}..."

    # Extract stratified
    humann_split_stratified_table \
        --input ${OUTPUT_DIR}/merged_tables/${table}.tsv \
        --output ${OUTPUT_DIR}/stratified

    # The unstratified version is automatically created
done

echo "✓ Stratification complete"
echo ""

# ============================================================================
# Regroup and Rename Tables for Functional Categories
# ============================================================================

echo "========================================="
echo "Regrouping to Functional Categories"
echo "========================================="
echo ""

# Regroup gene families to different functional classifications
GENE_TABLE="${OUTPUT_DIR}/merged_tables/genefamilies_cpm.tsv"

# GO terms
echo "Regrouping to GO terms..."
humann_regroup_table \
    --input ${GENE_TABLE} \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_go.tsv \
    --groups uniref90_go

# KEGG Orthology (KO)
echo "Regrouping to KEGG KO..."
humann_regroup_table \
    --input ${GENE_TABLE} \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_ko.tsv \
    --groups uniref90_ko

# COG/eggNOG
echo "Regrouping to eggNOG..."
humann_regroup_table \
    --input ${GENE_TABLE} \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_eggnog.tsv \
    --groups uniref90_eggnog

# Enzyme Commission (EC)
echo "Regrouping to EC numbers..."
humann_regroup_table \
    --input ${GENE_TABLE} \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_ec.tsv \
    --groups uniref90_level4ec

echo "✓ Regrouping complete"
echo ""

# ============================================================================
# Rename Tables for Readable Names
# ============================================================================

echo "========================================="
echo "Renaming to Readable Names"
echo "========================================="
echo ""

# Rename MetaCyc pathways
echo "Renaming MetaCyc pathways..."
humann_rename_table \
    --input ${OUTPUT_DIR}/merged_tables/pathabundance_relab.tsv \
    --output ${OUTPUT_DIR}/merged_tables/pathabundance_relab_names.tsv \
    --names metacyc-pwy

# Rename KO to KEGG pathways
echo "Renaming KEGG pathways..."
humann_rename_table \
    --input ${OUTPUT_DIR}/merged_tables/genefamilies_ko.tsv \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_ko_names.tsv \
    --names kegg-orthology

# Rename GO terms
echo "Renaming GO terms..."
humann_rename_table \
    --input ${OUTPUT_DIR}/merged_tables/genefamilies_go.tsv \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_go_names.tsv \
    --names go

# Rename EC numbers
echo "Renaming EC numbers..."
humann_rename_table \
    --input ${OUTPUT_DIR}/merged_tables/genefamilies_ec.tsv \
    --output ${OUTPUT_DIR}/merged_tables/genefamilies_ec_names.tsv \
    --names ec

echo "✓ Renaming complete"
echo ""

# ============================================================================
# Generate Summary Statistics
# ============================================================================

echo "========================================="
echo "Generating Summary Statistics"
echo "========================================="
echo ""

python3 << 'EOF'
import pandas as pd
from pathlib import Path

output_dir = Path("results/functional/merged_tables")

# Read pathway abundance
pathways = pd.read_csv(output_dir / "pathabundance_relab_names.tsv", sep="\t", index_col=0)

# Remove UNMAPPED/UNINTEGRATED rows
pathways = pathways[~pathways.index.str.contains("UNMAPPED|UNINTEGRATED")]

print("Functional Profiling Summary")
print("=" * 80)
print(f"Total MetaCyc pathways detected: {len(pathways)}")
print(f"Total samples: {len(pathways.columns)}")
print(f"\nTop 20 most abundant pathways across all samples:")
print("-" * 80)

top_pathways = pathways.mean(axis=1).nlargest(20)
for pathway, abundance in top_pathways.items():
    print(f"{pathway[:70]:70s}: {abundance:>8.4f}")

print("\n" + "=" * 80)
print("Summary saved to: results/functional/merged_tables/")
print("\nOutput files:")
print("  - genefamilies_cpm.tsv          : Gene family abundances (CPM)")
print("  - pathabundance_relab_names.tsv : Pathway abundances (named)")
print("  - genefamilies_ko_names.tsv     : KEGG orthology")
print("  - genefamilies_go_names.tsv     : GO terms")
print("  - genefamilies_ec_names.tsv     : Enzyme classifications")
print("  - genefamilies_eggnog.tsv       : eggNOG categories")
EOF

echo ""
echo "========================================="
echo "Functional Profiling Complete!"
echo "========================================="
echo "Results saved in: ${OUTPUT_DIR}"
echo ""
echo "Next steps:"
echo "  1. Run pathway analysis: python3 scripts/06_pathway_analysis.py"
echo "  2. Explore results: jupyter notebook notebooks/04_functional_analysis.ipynb"
echo "  3. Compare with 16S taxonomy results"
