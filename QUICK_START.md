# Quick Start Guide

## Prerequisites

### 1. Data Setup
Your metagenomic data should be linked to the repository:

```bash
cd ~/Desktop/OladapoGIT
mkdir -p data
ln -s "/Users/admin/Desktop/PhD_Data_analysis/0.2mmMGS DATA_2022" data/2022_samples
ln -s "/Users/admin/Desktop/PhD_Data_analysis/0.2mmMGS DATA_2023" data/2023_samples
```

### 2. Software Installation

#### Option A: Using Conda (Recommended)
```bash
# Create conda environment
conda env create -f environment.yml

# Activate environment
conda activate metagenomics
```

#### Option B: Using pip (Python packages only)
```bash
pip install -r requirements.txt
```

**Note:** You'll still need to install bioinformatics tools separately:
- FastQC, MultiQC, fastp (for QC)
- Kraken2, Bracken (for taxonomic classification)
- R with phyloseq, vegan (for diversity analysis)

### 3. Database Setup

Download Kraken2 database (required for taxonomic classification):

```bash
# Option 1: Standard database (~50GB, comprehensive)
mkdir -p databases/kraken2_standard
cd databases/kraken2_standard
wget https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20230605.tar.gz
tar -xzf k2_standard_20230605.tar.gz

# Option 2: PlusPF database (~40GB, includes protozoa and fungi)
# Download from: https://benlangmead.github.io/aws-indexes/k2

# Option 3: Minikraken (~8GB, for testing)
wget https://genome-idx.s3.amazonaws.com/kraken/minikraken2_v2_8GB_201904.tgz
tar -xzf minikraken2_v2_8GB_201904.tgz
```

Then update the database path in `scripts/02_taxonomic_classification.sh`:
```bash
KRAKEN2_DB="/path/to/your/kraken2_db"
```

## Running the Analysis

### Option 1: Run Complete Pipeline

```bash
# Make scripts executable
chmod +x scripts/*.sh scripts/*.R scripts/*.py run_pipeline.sh

# Run entire pipeline
./run_pipeline.sh
```

### Option 2: Run Step-by-Step

```bash
# Step 1: Quality Control
bash scripts/01_quality_control.sh

# Step 2: Taxonomic Classification (update database path first!)
bash scripts/02_taxonomic_classification.sh

# Step 3: Diversity Analysis
Rscript scripts/03_diversity_analysis.R

# Step 4: Comparative Analysis
python3 scripts/04_comparative_analysis.py
```

### Option 3: Interactive Analysis

```bash
# Launch Jupyter notebook
jupyter notebook

# Open notebooks in order:
# 1. notebooks/01_QC_and_overview.ipynb
# 2. notebooks/02_taxonomic_profiling.ipynb
# 3. notebooks/03_diversity_visualization.ipynb
```

## Troubleshooting

### "Kraken2 database not found"
- Make sure you've downloaded a Kraken2 database
- Update the path in `scripts/02_taxonomic_classification.sh`
- Set: `KRAKEN2_DB="/absolute/path/to/kraken2_db"`

### "Command not found: fastqc/kraken2/etc"
- Install missing tools using conda: `conda install -c bioconda fastqc kraken2`
- Or activate the conda environment: `conda activate metagenomics`

### "R packages not found"
```R
# Install required R packages
install.packages(c("vegan", "ggplot2", "dplyr", "tidyr", "RColorBrewer"))
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("phyloseq", "DESeq2"))
```

### "Cannot find cleaned reads"
- Make sure step 1 (QC) completed successfully
- Check that `results/qc/cleaned_reads/` contains files

### Parallel processing issues
- Adjust thread count in scripts if needed
- Edit `THREADS=8` to match your system (e.g., `THREADS=4`)

## Expected Runtime

On a typical workstation (8 cores, 32GB RAM):
- **QC**: 2-4 hours (20 samples, paired-end)
- **Taxonomic Classification**: 4-8 hours (depends on database size)
- **Diversity Analysis**: 10-30 minutes
- **Comparative Analysis**: 5-10 minutes

**Total**: ~6-12 hours for complete pipeline

## Output Files

```
results/
├── qc/
│   ├── multiqc_raw_reads.html          # QC report for raw data
│   ├── multiqc_cleaned_reads.html      # QC report for cleaned data
│   ├── qc_summary.csv                  # Summary statistics
│   └── cleaned_reads/                  # Quality-filtered FASTQ files
├── taxonomy/
│   ├── kraken2/                        # Kraken2 classification outputs
│   ├── bracken/                        # Bracken abundance estimates
│   ├── abundance_tables/               # Combined abundance matrices
│   │   ├── abundance_species.csv
│   │   ├── abundance_genus.csv
│   │   ├── abundance_phylum.csv
│   │   └── relative_abundance_*.csv
│   └── reports/
│       └── classification_summary.csv
├── diversity/
│   ├── alpha_diversity.csv             # Alpha diversity metrics
│   ├── temporal_comparison_*.csv       # Year-to-year comparisons
│   ├── core_microbiome_genus.csv       # Core taxa
│   └── *.rds                           # R objects for further analysis
└── figures/                            # Publication-ready figures
    ├── alpha_diversity_*.pdf
    ├── pcoa_bray_*.pdf
    ├── composition_*.pdf
    └── volcano_plot_temporal.pdf
```

## Getting Help

1. Check the main README.md for detailed documentation
2. Review comments in individual scripts
3. Check tool documentation:
   - FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
   - Kraken2: https://github.com/DerrickWood/kraken2/wiki
   - Bracken: https://ccb.jhu.edu/software/bracken/
   - phyloseq: https://joey711.github.io/phyloseq/

## Citation

If you use this pipeline, please cite the appropriate tools:
- Kraken2: Wood et al. (2019) Genome Biology
- Bracken: Lu et al. (2017) PeerJ Computer Science
- phyloseq: McMurdie & Holmes (2013) PLOS ONE
- vegan: Oksanen et al. (2020) R package

## Next Steps After Analysis

1. **Review QC reports** to ensure data quality
2. **Examine taxonomic composition** at different levels
3. **Compare diversity** between years and sites
4. **Identify significant differences** using statistical tests
5. **Visualize results** in Jupyter notebooks
6. **Generate publication-ready figures** from results/figures/
7. **Perform additional analyses** as needed:
   - Functional profiling (HUMAnN3)
   - Antibiotic resistance genes (AMRFinderPlus)
   - Pathway analysis (KEGG, MetaCyc)
