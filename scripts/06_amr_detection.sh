#!/bin/bash

################################################################################
# Antibiotic Resistance Gene Detection
# This script uses multiple tools to detect AMR genes:
# - AMRFinderPlus (NCBI)
# - ABRicate with CARD database
# - DeepARG (optional, machine learning based)
################################################################################

set -euo pipefail

# Configuration
MANIFEST="sample_manifest.csv"
THREADS=16
OUTPUT_DIR="results/amr"
INPUT_DIR="results/qc/cleaned_reads"

# Database paths
AMRFINDER_DB="/path/to/amrfinderplus/data"  # Auto-downloaded by AMRFinderPlus
ABRICATE_DB="card"  # Options: card, resfinder, ncbi, argannot

# Create output directories
mkdir -p ${OUTPUT_DIR}/{amrfinderplus,abricate,summary,assemblies}

echo "========================================="
echo "Antibiotic Resistance Gene Detection"
echo "========================================="
echo "Date: $(date)"
echo "Threads: ${THREADS}"
echo ""

# Update AMRFinderPlus database
echo "Updating AMRFinderPlus database..."
amrfinder --update
echo ""

# Function to assemble reads (required for AMRFinderPlus)
assemble_sample() {
    local SAMPLE_ID=$1
    local READ1=${INPUT_DIR}/${SAMPLE_ID}_R1_clean.fastq.gz
    local READ2=${INPUT_DIR}/${SAMPLE_ID}_R2_clean.fastq.gz

    echo "  - Assembling ${SAMPLE_ID} with MEGAHIT..."

    megahit \
        -1 ${READ1} \
        -2 ${READ2} \
        -o ${OUTPUT_DIR}/assemblies/${SAMPLE_ID} \
        --min-contig-len 500 \
        --k-min 21 \
        --k-max 141 \
        --k-step 20 \
        -t ${THREADS} \
        --out-prefix ${SAMPLE_ID}

    # Copy final assembly
    cp ${OUTPUT_DIR}/assemblies/${SAMPLE_ID}/${SAMPLE_ID}.contigs.fa \
       ${OUTPUT_DIR}/assemblies/${SAMPLE_ID}_contigs.fa
}

# Function to run AMRFinderPlus
run_amrfinder() {
    local SAMPLE_ID=$1
    local ASSEMBLY=${OUTPUT_DIR}/assemblies/${SAMPLE_ID}_contigs.fa

    echo "Processing ${SAMPLE_ID} with AMRFinderPlus..."

    if [ ! -f "${ASSEMBLY}" ]; then
        echo "  WARNING: Assembly not found for ${SAMPLE_ID}. Skipping..."
        return
    fi

    amrfinder \
        --nucleotide ${ASSEMBLY} \
        --threads ${THREADS} \
        --organism Generic \
        --plus \
        --output ${OUTPUT_DIR}/amrfinderplus/${SAMPLE_ID}_amr.tsv

    echo "  ✓ Completed: ${SAMPLE_ID}"
}

# Function to run ABRicate
run_abricate() {
    local SAMPLE_ID=$1
    local ASSEMBLY=${OUTPUT_DIR}/assemblies/${SAMPLE_ID}_contigs.fa

    echo "Processing ${SAMPLE_ID} with ABRicate (${ABRICATE_DB})..."

    if [ ! -f "${ASSEMBLY}" ]; then
        echo "  WARNING: Assembly not found for ${SAMPLE_ID}. Skipping..."
        return
    fi

    abricate \
        --db ${ABRICATE_DB} \
        --threads ${THREADS} \
        ${ASSEMBLY} \
        > ${OUTPUT_DIR}/abricate/${SAMPLE_ID}_abricate.tsv

    echo "  ✓ Completed: ${SAMPLE_ID}"
}

export -f assemble_sample run_amrfinder run_abricate
export OUTPUT_DIR INPUT_DIR THREADS ABRICATE_DB

# ============================================================================
# Step 1: Assembly
# ============================================================================

echo "========================================="
echo "Step 1: Assembling Reads"
echo "========================================="
echo ""

tail -n +2 ${MANIFEST} | while IFS=',' read -r sample_id rest; do
    assemble_sample ${sample_id}
done

# ============================================================================
# Step 2: AMR Detection with AMRFinderPlus
# ============================================================================

echo ""
echo "========================================="
echo "Step 2: Running AMRFinderPlus"
echo "========================================="
echo ""

tail -n +2 ${MANIFEST} | parallel -j 4 --colsep ',' \
    run_amrfinder {1}

# ============================================================================
# Step 3: AMR Detection with ABRicate
# ============================================================================

echo ""
echo "========================================="
echo "Step 3: Running ABRicate"
echo "========================================="
echo ""

tail -n +2 ${MANIFEST} | parallel -j 4 --colsep ',' \
    run_abricate {1}

# ============================================================================
# Step 4: Summarize Results
# ============================================================================

echo ""
echo "========================================="
echo "Step 4: Summarizing Results"
echo "========================================="
echo ""

# Summarize ABRicate results
echo "Summarizing ABRicate results..."
abricate --summary ${OUTPUT_DIR}/abricate/*_abricate.tsv \
    > ${OUTPUT_DIR}/summary/abricate_summary.tsv

# Merge AMRFinderPlus results
echo "Merging AMRFinderPlus results..."
python3 << 'EOF'
import pandas as pd
from pathlib import Path
import glob

output_dir = Path("results/amr")

# Read all AMRFinderPlus results
amr_files = glob.glob(str(output_dir / "amrfinderplus" / "*_amr.tsv"))

all_results = []
for file in amr_files:
    sample_id = Path(file).stem.replace("_amr", "")
    try:
        df = pd.read_csv(file, sep="\t")
        df['Sample'] = sample_id
        all_results.append(df)
    except Exception as e:
        print(f"Error reading {file}: {e}")

if all_results:
    combined = pd.concat(all_results, ignore_index=True)
    combined.to_csv(output_dir / "summary" / "amrfinderplus_combined.tsv", sep="\t", index=False)

    print("\nAMRFinderPlus Summary")
    print("=" * 80)
    print(f"Total AMR genes detected: {len(combined)}")
    print(f"Samples with AMR genes: {combined['Sample'].nunique()}")
    print(f"\nTop 20 most common AMR genes:")
    print("-" * 80)

    top_genes = combined['Gene symbol'].value_counts().head(20)
    for gene, count in top_genes.items():
        print(f"{gene:40s}: {count:>4d} occurrences")

    print("\nAMR classes detected:")
    print("-" * 80)
    classes = combined['Class'].value_counts()
    for cls, count in classes.items():
        print(f"{cls:40s}: {count:>4d} genes")
else:
    print("No AMRFinderPlus results found")

# Read ABRicate summary
print("\n" + "=" * 80)
print("ABRicate Summary")
print("=" * 80)

abricate_summary = pd.read_csv(output_dir / "summary" / "abricate_summary.tsv", sep="\t")
print(f"Total unique AMR genes across samples: {len(abricate_summary.columns) - 2}")
print(f"Samples analyzed: {len(abricate_summary)}")

# Create presence/absence matrix
print("\nCreating AMR gene presence/absence matrix...")
amr_matrix = abricate_summary.set_index('#FILE').drop('NUM_FOUND', axis=1)
amr_matrix = (amr_matrix > 0).astype(int)
amr_matrix.to_csv(output_dir / "summary" / "amr_presence_absence.csv")

print("\nSummary files saved:")
print("  - amrfinderplus_combined.tsv")
print("  - abricate_summary.tsv")
print("  - amr_presence_absence.csv")
EOF

echo ""
echo "========================================="
echo "AMR Detection Complete!"
echo "========================================="
echo "Results saved in: ${OUTPUT_DIR}"
echo ""
echo "Key outputs:"
echo "  - ${OUTPUT_DIR}/amrfinderplus/     : AMRFinderPlus results per sample"
echo "  - ${OUTPUT_DIR}/abricate/          : ABRicate results per sample"
echo "  - ${OUTPUT_DIR}/summary/           : Combined summaries and matrices"
echo ""
echo "Next steps:"
echo "  1. Review AMR gene presence/absence matrix"
echo "  2. Compare AMR profiles between years/sites"
echo "  3. Visualize in notebook: notebooks/05_amr_analysis.ipynb"
