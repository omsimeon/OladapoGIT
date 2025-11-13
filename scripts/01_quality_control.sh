#!/bin/bash

################################################################################
# Quality Control Script for Metagenomic Data
# This script performs:
# 1. FastQC analysis on raw reads
# 2. Adapter trimming and quality filtering with fastp
# 3. FastQC on cleaned reads
# 4. MultiQC report generation
################################################################################

set -euo pipefail

# Configuration
MANIFEST="sample_manifest.csv"
THREADS=8
MIN_LENGTH=50
MIN_QUALITY=20
OUTPUT_DIR="results/qc"

# Create output directories
mkdir -p ${OUTPUT_DIR}/{fastqc_raw,fastqc_clean,cleaned_reads,fastp_reports}

echo "========================================="
echo "Starting Quality Control Analysis"
echo "========================================="
echo "Date: $(date)"
echo "Threads: ${THREADS}"
echo ""

# Function to run QC on a sample
run_qc() {
    local SAMPLE_ID=$1
    local READ1=$2
    local READ2=$3

    echo "Processing: ${SAMPLE_ID}"

    # 1. FastQC on raw reads
    echo "  - Running FastQC on raw reads..."
    fastqc -t 2 -o ${OUTPUT_DIR}/fastqc_raw ${READ1} ${READ2} --quiet

    # 2. Quality filtering and adapter trimming with fastp
    echo "  - Running fastp for quality filtering..."
    fastp \
        --in1 ${READ1} \
        --in2 ${READ2} \
        --out1 ${OUTPUT_DIR}/cleaned_reads/${SAMPLE_ID}_R1_clean.fastq.gz \
        --out2 ${OUTPUT_DIR}/cleaned_reads/${SAMPLE_ID}_R2_clean.fastq.gz \
        --detect_adapter_for_pe \
        --qualified_quality_phred ${MIN_QUALITY} \
        --length_required ${MIN_LENGTH} \
        --thread 2 \
        --html ${OUTPUT_DIR}/fastp_reports/${SAMPLE_ID}_fastp.html \
        --json ${OUTPUT_DIR}/fastp_reports/${SAMPLE_ID}_fastp.json \
        2>&1 | grep -v "^Detecting"

    # 3. FastQC on cleaned reads
    echo "  - Running FastQC on cleaned reads..."
    fastqc -t 2 -o ${OUTPUT_DIR}/fastqc_clean \
        ${OUTPUT_DIR}/cleaned_reads/${SAMPLE_ID}_R1_clean.fastq.gz \
        ${OUTPUT_DIR}/cleaned_reads/${SAMPLE_ID}_R2_clean.fastq.gz \
        --quiet

    echo "  ✓ Completed: ${SAMPLE_ID}"
    echo ""
}

export -f run_qc
export OUTPUT_DIR MIN_LENGTH MIN_QUALITY

# Process all samples in parallel
echo "Processing samples from ${MANIFEST}..."
echo ""

# Skip header and process each sample
tail -n +2 ${MANIFEST} | parallel -j $(( THREADS / 2 )) --colsep ',' \
    run_qc {1} {6} {7}

# Generate MultiQC reports
echo "========================================="
echo "Generating MultiQC Reports"
echo "========================================="

echo "Generating MultiQC report for raw reads..."
multiqc ${OUTPUT_DIR}/fastqc_raw \
    -o ${OUTPUT_DIR} \
    -n multiqc_raw_reads \
    --quiet

echo "Generating MultiQC report for cleaned reads..."
multiqc ${OUTPUT_DIR}/fastqc_clean ${OUTPUT_DIR}/fastp_reports \
    -o ${OUTPUT_DIR} \
    -n multiqc_cleaned_reads \
    --quiet

# Generate summary statistics
echo ""
echo "========================================="
echo "QC Summary Statistics"
echo "========================================="

python3 << 'EOF'
import json
import pandas as pd
from pathlib import Path

# Parse fastp JSON reports
fastp_dir = Path("results/qc/fastp_reports")
summary_data = []

for json_file in sorted(fastp_dir.glob("*_fastp.json")):
    with open(json_file) as f:
        data = json.load(f)

    sample = json_file.stem.replace("_fastp", "")
    before = data['summary']['before_filtering']
    after = data['summary']['after_filtering']

    summary_data.append({
        'Sample': sample,
        'Raw_Reads': before['total_reads'],
        'Raw_Bases': before['total_bases'],
        'Clean_Reads': after['total_reads'],
        'Clean_Bases': after['total_bases'],
        'Reads_Passed_Pct': f"{(after['total_reads']/before['total_reads']*100):.2f}",
        'GC_Content_Pct': f"{after['gc_content']*100:.2f}",
        'Q30_Rate_Pct': f"{after['q30_rate']*100:.2f}"
    })

df = pd.DataFrame(summary_data)
df.to_csv("results/qc/qc_summary.csv", index=False)

print(df.to_string(index=False))
print(f"\nTotal samples processed: {len(df)}")
print(f"\nSummary saved to: results/qc/qc_summary.csv")
EOF

echo ""
echo "========================================="
echo "Quality Control Complete!"
echo "========================================="
echo "Results saved in: ${OUTPUT_DIR}"
echo "  - FastQC reports: ${OUTPUT_DIR}/fastqc_raw and ${OUTPUT_DIR}/fastqc_clean"
echo "  - Cleaned reads: ${OUTPUT_DIR}/cleaned_reads"
echo "  - MultiQC reports: ${OUTPUT_DIR}/multiqc_*.html"
echo "  - Summary statistics: ${OUTPUT_DIR}/qc_summary.csv"
echo ""
echo "Next step: Run taxonomic classification with scripts/02_taxonomic_classification.sh"
