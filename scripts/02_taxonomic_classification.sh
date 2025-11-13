#!/bin/bash

################################################################################
# Taxonomic Classification Script for Metagenomic Data
# This script performs:
# 1. Kraken2 taxonomic classification
# 2. Bracken abundance estimation
# 3. Generation of classification reports and visualizations
################################################################################

set -euo pipefail

# Configuration
MANIFEST="sample_manifest.csv"
KRAKEN2_DB="/path/to/kraken2_db"  # UPDATE THIS PATH!
THREADS=8
CONFIDENCE=0.1
BRACKEN_READ_LENGTH=150  # Adjust based on your sequencing
OUTPUT_DIR="results/taxonomy"
INPUT_DIR="results/qc/cleaned_reads"

# Create output directories
mkdir -p ${OUTPUT_DIR}/{kraken2,bracken,reports,abundance_tables}

echo "========================================="
echo "Starting Taxonomic Classification"
echo "========================================="
echo "Date: $(date)"
echo "Threads: ${THREADS}"
echo "Kraken2 DB: ${KRAKEN2_DB}"
echo ""

# Check if Kraken2 database exists
if [ ! -d "${KRAKEN2_DB}" ]; then
    echo "ERROR: Kraken2 database not found at ${KRAKEN2_DB}"
    echo "Please download or build a Kraken2 database and update the path."
    echo ""
    echo "Quick setup options:"
    echo "1. Download pre-built database:"
    echo "   wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20230605.tar.gz"
    echo "   mkdir -p kraken2_db && tar -xzf k2_standard_20230605.tar.gz -C kraken2_db"
    echo ""
    echo "2. Or use a smaller database for testing:"
    echo "   kraken2-build --download-library bacteria --db mini_kraken_db"
    echo "   kraken2-build --build --db mini_kraken_db"
    echo ""
    exit 1
fi

# Function to classify a sample
classify_sample() {
    local SAMPLE_ID=$1
    local READ1=${INPUT_DIR}/${SAMPLE_ID}_R1_clean.fastq.gz
    local READ2=${INPUT_DIR}/${SAMPLE_ID}_R2_clean.fastq.gz

    echo "Processing: ${SAMPLE_ID}"

    # Check if input files exist
    if [ ! -f "${READ1}" ] || [ ! -f "${READ2}" ]; then
        echo "  WARNING: Cleaned reads not found for ${SAMPLE_ID}. Skipping..."
        return
    fi

    # 1. Kraken2 classification
    echo "  - Running Kraken2..."
    kraken2 \
        --db ${KRAKEN2_DB} \
        --threads 2 \
        --confidence ${CONFIDENCE} \
        --paired ${READ1} ${READ2} \
        --report ${OUTPUT_DIR}/kraken2/${SAMPLE_ID}_report.txt \
        --output ${OUTPUT_DIR}/kraken2/${SAMPLE_ID}_output.txt \
        --use-names \
        --gzip-compressed

    # 2. Bracken abundance estimation at different taxonomic levels
    echo "  - Running Bracken (Species level)..."
    bracken \
        -d ${KRAKEN2_DB} \
        -i ${OUTPUT_DIR}/kraken2/${SAMPLE_ID}_report.txt \
        -o ${OUTPUT_DIR}/bracken/${SAMPLE_ID}_bracken_species.txt \
        -w ${OUTPUT_DIR}/bracken/${SAMPLE_ID}_bracken_species_report.txt \
        -r ${BRACKEN_READ_LENGTH} \
        -l S \
        -t 10

    echo "  - Running Bracken (Genus level)..."
    bracken \
        -d ${KRAKEN2_DB} \
        -i ${OUTPUT_DIR}/kraken2/${SAMPLE_ID}_report.txt \
        -o ${OUTPUT_DIR}/bracken/${SAMPLE_ID}_bracken_genus.txt \
        -w ${OUTPUT_DIR}/bracken/${SAMPLE_ID}_bracken_genus_report.txt \
        -r ${BRACKEN_READ_LENGTH} \
        -l G \
        -t 10

    echo "  - Running Bracken (Phylum level)..."
    bracken \
        -d ${KRAKEN2_DB} \
        -i ${OUTPUT_DIR}/kraken2/${SAMPLE_ID}_report.txt \
        -o ${OUTPUT_DIR}/bracken/${SAMPLE_ID}_bracken_phylum.txt \
        -w ${OUTPUT_DIR}/bracken/${SAMPLE_ID}_bracken_phylum_report.txt \
        -r ${BRACKEN_READ_LENGTH} \
        -l P \
        -t 10

    echo "  ✓ Completed: ${SAMPLE_ID}"
    echo ""
}

export -f classify_sample
export KRAKEN2_DB THREADS CONFIDENCE BRACKEN_READ_LENGTH OUTPUT_DIR INPUT_DIR

# Process all samples in parallel
echo "Classifying samples from ${MANIFEST}..."
echo ""

tail -n +2 ${MANIFEST} | parallel -j $(( THREADS / 2 )) --colsep ',' \
    classify_sample {1}

# Combine reports into abundance tables
echo "========================================="
echo "Generating Abundance Tables"
echo "========================================="

python3 << 'EOF'
import pandas as pd
from pathlib import Path
import re

def parse_bracken_output(file_path):
    """Parse Bracken output file"""
    df = pd.read_csv(file_path, sep='\t')
    return df

def create_abundance_table(bracken_dir, level, manifest_file):
    """Create abundance table from Bracken outputs"""

    # Read sample manifest
    manifest = pd.read_csv(manifest_file)
    sample_ids = manifest['sample_id'].tolist()

    # Initialize abundance matrix
    abundance_data = {}

    for sample_id in sample_ids:
        bracken_file = bracken_dir / f"{sample_id}_bracken_{level}.txt"

        if not bracken_file.exists():
            print(f"  Warning: {bracken_file} not found, skipping...")
            continue

        try:
            df = parse_bracken_output(bracken_file)
            # Create dictionary of taxon: fraction
            sample_data = dict(zip(df['name'], df['fraction_total_reads']))
            abundance_data[sample_id] = sample_data
        except Exception as e:
            print(f"  Error processing {sample_id}: {e}")
            continue

    # Convert to DataFrame
    abundance_df = pd.DataFrame(abundance_data).fillna(0)

    return abundance_df

# Generate abundance tables for each taxonomic level
output_dir = Path("results/taxonomy")
bracken_dir = output_dir / "bracken"
abundance_dir = output_dir / "abundance_tables"

print("\nGenerating abundance tables...")

for level in ['species', 'genus', 'phylum']:
    print(f"  - {level.capitalize()} level...")

    try:
        abundance_df = create_abundance_table(bracken_dir, level, "sample_manifest.csv")

        # Save abundance table
        output_file = abundance_dir / f"abundance_{level}.csv"
        abundance_df.to_csv(output_file)

        # Save relative abundance (as percentages)
        rel_abundance_df = abundance_df.div(abundance_df.sum(axis=0), axis=1) * 100
        rel_output_file = abundance_dir / f"relative_abundance_{level}.csv"
        rel_abundance_df.to_csv(rel_output_file)

        print(f"    Saved: {output_file}")
        print(f"    Saved: {rel_output_file}")
        print(f"    Dimensions: {abundance_df.shape[0]} taxa × {abundance_df.shape[1]} samples")

    except Exception as e:
        print(f"    Error generating {level} table: {e}")

print("\n✓ Abundance tables generated successfully!")

# Generate summary statistics
print("\nGenerating classification summary...")

manifest = pd.read_csv("sample_manifest.csv")
summary_data = []

for _, row in manifest.iterrows():
    sample_id = row['sample_id']
    report_file = output_dir / "kraken2" / f"{sample_id}_report.txt"

    if not report_file.exists():
        continue

    try:
        # Parse Kraken2 report
        with open(report_file) as f:
            lines = f.readlines()

        # First line contains unclassified reads
        unclassified_line = lines[0]
        unclassified_pct = float(unclassified_line.split()[0])

        # Extract classified reads percentage
        classified_pct = 100 - unclassified_pct

        summary_data.append({
            'Sample': sample_id,
            'Year': row['year'],
            'Site': row['site'],
            'Classified_Pct': f"{classified_pct:.2f}",
            'Unclassified_Pct': f"{unclassified_pct:.2f}"
        })
    except Exception as e:
        print(f"  Error processing {sample_id}: {e}")

summary_df = pd.DataFrame(summary_data)
summary_file = output_dir / "reports" / "classification_summary.csv"
summary_df.to_csv(summary_file, index=False)

print("\nClassification Summary:")
print(summary_df.to_string(index=False))
print(f"\nSummary saved to: {summary_file}")

EOF

echo ""
echo "========================================="
echo "Taxonomic Classification Complete!"
echo "========================================="
echo "Results saved in: ${OUTPUT_DIR}"
echo "  - Kraken2 reports: ${OUTPUT_DIR}/kraken2"
echo "  - Bracken outputs: ${OUTPUT_DIR}/bracken"
echo "  - Abundance tables: ${OUTPUT_DIR}/abundance_tables"
echo "  - Summary: ${OUTPUT_DIR}/reports/classification_summary.csv"
echo ""
echo "Next step: Run diversity analysis with scripts/03_diversity_analysis.R"
