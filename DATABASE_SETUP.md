# Database Setup Guide for Functional Metagenomic Analysis

This guide provides step-by-step instructions and download links for all databases needed for functional analysis of metagenomic data.

## Table of Contents
1. [HUMAnN3 Databases](#humann3-databases)
2. [Kraken2 Databases (Optional)](#kraken2-databases)
3. [AMR Databases](#amr-databases)
4. [Storage Requirements](#storage-requirements)
5. [Quick Setup Commands](#quick-setup-commands)

---

## HUMAnN3 Databases

### 1. ChocoPhlAn (Pangenome Database)

**Purpose**: Species-level pangenome database for nucleotide-level functional profiling

**Size**: ~5.5 GB (compressed), ~17 GB (uncompressed)

**Download Options:**

#### Option A: Full Database (Recommended)
```bash
# Create databases directory
mkdir -p databases/humann3
cd databases/humann3

# Download using HUMAnN3
humann_databases --download chocophlan full ./chocophlan

# Or manual download
wget http://humann.gavinlab.org/humann_data/chocophlan/full_chocophlan.v296_201901b.tar.gz
tar -xzf full_chocophlan.v296_201901b.tar.gz
```

**Direct Link**: http://humann.gavinlab.org/humann_data/chocophlan/

### 2. UniRef90/UniRef50 (Protein Database)

**Purpose**: Protein family database for functional annotation

**Download Options:**

#### Option A: UniRef90 (Recommended for comprehensive analysis)
**Size**: ~9 GB (compressed), ~20.7 GB (DIAMOND index)

```bash
# Download using HUMAnN3
humann_databases --download uniref uniref90_diamond ./uniref90

# Or manual download
wget http://humann.gavinlab.org/humann_data/uniprot/uniref_annotated/uniref90_annotated_v201901b.tar.gz
tar -xzf uniref90_annotated_v201901b.tar.gz
```

#### Option B: UniRef50 (Faster, less sensitive)
**Size**: ~3.5 GB (compressed), ~6.8 GB (DIAMOND index)

```bash
# Download using HUMAnN3
humann_databases --download uniref uniref50_diamond ./uniref50

# Or manual download
wget http://humann.gavinlab.org/humann_data/uniprot/uniref_annotated/uniref50_annotated_v201901b.tar.gz
tar -xzf uniref50_annotated_v201901b.tar.gz
```

**Direct Link**: http://humann.gavinlab.org/humann_data/uniprot/uniref_annotated/

### 3. Utility Mapping Files

**Purpose**: Mapping files for regrouping and renaming (GO, KEGG, EC, etc.)

**Size**: ~600 MB total

```bash
# Download all utility mapping files
humann_databases --download utility_mapping full ./utility_mapping

# Or download specific mappings
# GO terms
wget http://humann.gavinlab.org/humann_data/utility_mapping/map_go_uniref90.txt.gz

# KEGG Orthology
wget http://humann.gavinlab.org/humann_data/utility_mapping/map_ko_uniref90.txt.gz

# EC numbers
wget http://humann.gavinlab.org/humann_data/utility_mapping/map_level4ec_uniref90.txt.gz

# eggNOG
wget http://humann.gavinlab.org/humann_data/utility_mapping/map_eggnog_uniref90.txt.gz

# MetaCyc pathways (for renaming)
wget http://humann.gavinlab.org/humann_data/utility_mapping/map_metacyc-pwy_name.txt.gz
```

**Direct Link**: http://humann.gavinlab.org/humann_data/utility_mapping/

### HUMAnN3 Database Configuration

After downloading, update the paths in your script:

```bash
# Edit scripts/05_functional_profiling_humann3.sh
CHOCOPHLAN_DB="/path/to/databases/humann3/chocophlan"
UNIREF_DB="/path/to/databases/humann3/uniref90"  # or uniref50
UTILITY_MAPPING="/path/to/databases/humann3/utility_mapping"
```

Or set environment variables:
```bash
export HUMAnN_NUCLEOTIDE_DATABASE=/path/to/chocophlan
export HUMAnN_PROTEIN_DATABASE=/path/to/uniref90
export HUMAnN_UTILITY_MAPPING=/path/to/utility_mapping
```

---

## Kraken2 Databases (Optional - for taxonomic validation)

If you want to compare MGS taxonomy with your 16S results:

### 1. Standard Database (Recommended)

**Size**: ~50 GB

**Download:**
```bash
mkdir -p databases/kraken2_standard
cd databases/kraken2_standard

# Download pre-built database (as of 2023)
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20230605.tar.gz
tar -xzf k2_standard_20230605.tar.gz
```

### 2. PlusPF Database (More comprehensive)

**Size**: ~40 GB

**Includes**: Standard + protozoa + fungi

```bash
mkdir -p databases/kraken2_pluspf
cd databases/kraken2_pluspf

wget https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_20230605.tar.gz
tar -xzf k2_pluspf_20230605.tar.gz
```

### 3. MiniKraken (For testing)

**Size**: ~8 GB

```bash
mkdir -p databases/kraken2_mini
cd databases/kraken2_mini

wget https://genome-idx.s3.amazonaws.com/kraken/minikraken2_v2_8GB_201904.tgz
tar -xzf minikraken2_v2_8GB_201904.tgz
```

**All Kraken2 databases**: https://benlangmead.github.io/aws-indexes/k2

---

## AMR Databases

### 1. AMRFinderPlus (NCBI)

**Purpose**: Comprehensive AMR gene detection

**Size**: ~500 MB

**Download:**
```bash
# AMRFinderPlus auto-updates its database
amrfinder --update

# Default location: ~/.local/share/amrfinder_plus/latest/
```

**Manual download** (if needed):
```bash
wget https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/AMRFinder.tar.gz
mkdir -p databases/amrfinderplus
tar -xzf AMRFinder.tar.gz -C databases/amrfinderplus
```

### 2. ABRicate Databases

**Purpose**: Multiple AMR gene databases

**Size**: ~100 MB per database

**Download:**
```bash
# ABRicate comes with multiple databases
# Update/download all databases
abricate-get_db --db all

# Or specific databases:
# CARD (Comprehensive Antibiotic Resistance Database)
abricate-get_db --db card

# ResFinder
abricate-get_db --db resfinder

# NCBI
abricate-get_db --db ncbi

# ARG-ANNOT
abricate-get_db --db argannot
```

**Manual CARD download**:
```bash
wget https://card.mcmaster.ca/latest/data
# Extract and format for ABRicate
```

**CARD Database**: https://card.mcmaster.ca/

---

## Storage Requirements

### Minimum Setup (Testing/Small Projects)
- ChocoPhlAn: 17 GB
- UniRef50: 7 GB
- Utility mapping: 0.6 GB
- AMRFinderPlus: 0.5 GB
- **Total: ~25 GB**

### Recommended Setup (Full Analysis)
- ChocoPhlAn: 17 GB
- UniRef90: 21 GB
- Utility mapping: 0.6 GB
- Kraken2 (MiniKraken): 8 GB
- AMRFinderPlus: 0.5 GB
- ABRicate databases: 0.5 GB
- **Total: ~48 GB**

### Comprehensive Setup (Research Grade)
- ChocoPhlAn: 17 GB
- UniRef90: 21 GB
- Utility mapping: 0.6 GB
- Kraken2 (Standard): 50 GB
- AMRFinderPlus: 0.5 GB
- ABRicate databases: 0.5 GB
- **Total: ~90 GB**

### Disk Space for Analysis
- Raw FASTQ files: ~5-10 GB per sample
- QC filtered reads: ~3-7 GB per sample
- Assemblies: ~0.5-2 GB per sample
- HUMAnN3 temp files: ~10-20 GB per sample (deleted after)
- Results: ~1-5 GB per sample

**Recommendation**: Have at least **200-300 GB free** for 20 samples + databases

---

## Quick Setup Commands

### Option 1: Full Setup Script

```bash
#!/bin/bash
# Create database directory
mkdir -p databases/{humann3,kraken2,amr}
cd databases

# HUMAnN3 databases
echo "Downloading HUMAnN3 databases (this will take 1-3 hours)..."
humann_databases --download chocophlan full humann3/chocophlan
humann_databases --download uniref uniref90_diamond humann3/uniref90
humann_databases --download utility_mapping full humann3/utility_mapping

# Kraken2 (optional)
echo "Downloading Kraken2 MiniKraken..."
cd kraken2
wget https://genome-idx.s3.amazonaws.com/kraken/minikraken2_v2_8GB_201904.tgz
tar -xzf minikraken2_v2_8GB_201904.tgz
cd ..

# AMR databases
echo "Updating AMRFinderPlus database..."
amrfinder --update

echo "Updating ABRicate databases..."
abricate-get_db --db card
abricate-get_db --db resfinder

echo "Database setup complete!"
```

### Option 2: Minimal Setup (Testing)

```bash
# Just HUMAnN3 essentials
mkdir -p databases/humann3
cd databases/humann3

# Download smaller UniRef50 instead of UniRef90
humann_databases --download chocophlan full chocophlan
humann_databases --download uniref uniref50_diamond uniref50
humann_databases --download utility_mapping full utility_mapping

# AMR only
amrfinder --update
```

---

## Verifying Database Installation

### Check HUMAnN3 Databases

```bash
# List what HUMAnN3 can find
humann_config --print

# Test with demo data
humann_test
```

### Check Kraken2 Database

```bash
# Inspect database
kraken2-inspect --db /path/to/kraken2_db | head -20

# Test classification
echo ">test" > test.fa
echo "ATCGATCGATCG" >> test.fa
kraken2 --db /path/to/kraken2_db test.fa
```

### Check AMR Databases

```bash
# Check AMRFinderPlus
amrfinder --list_organisms

# Check ABRicate
abricate --list
abricate --check
```

---

## Troubleshooting

### HUMAnN3 download fails
```bash
# Use wget directly with the links above
# Then manually extract to the correct directories
```

### Disk space issues
```bash
# Use UniRef50 instead of UniRef90 (saves 14 GB)
# Use MiniKraken instead of Standard (saves 42 GB)
# Process samples one at a time
# Delete intermediate files after each sample
```

### Database corruption
```bash
# Re-download and verify checksums
md5sum database_file
# Compare with official checksums from source
```

### Permission errors
```bash
# Ensure write permissions
chmod -R 755 databases/
```

---

## Alternative: Pre-downloaded Databases

If you mentioned you already have some databases downloaded, check if they are compatible:

### Where to check:
```bash
# Common HUMAnN3 locations
ls -lh /usr/local/share/humann/
ls -lh ~/.humann/

# Common Kraken2 locations
ls -lh /data/kraken2/
ls -lh ~/databases/kraken2/

# Find large database directories
find / -type d -name "*kraken*" -o -name "*humann*" -o -name "*chocophlan*" 2>/dev/null
```

### Update script paths:
Once you locate your databases, simply update the paths in:
- `scripts/05_functional_profiling_humann3.sh`
- `scripts/02_taxonomic_classification.sh`
- `scripts/06_amr_detection.sh`

---

## Questions?

After you download the databases, update the paths in your scripts and you'll be ready to run the functional analysis!

**Which databases do you already have downloaded?** Let me know and I can help you configure the scripts to use them.
