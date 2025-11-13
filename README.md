# Water Metagenomic Analysis Pipeline

Analysis of shotgun metagenomic sequencing data from water samples collected in 2022 and 2023.

## Dataset Overview

- **Sample Type**: Water metagenomes (0.2mm filtered)
- **Sequencing**: Illumina paired-end shotgun sequencing
- **Years**: 2022 and 2023
- **Sites**: AC, BS5, GSP1, NEY, WHB, WHC, Wedding Cake (WC)
- **Total Samples**: 20 (10 from 2022, 10 from 2023)

## Project Structure

```
OladapoGIT/
├── data/                          # Symbolic links to raw data (not tracked)
│   ├── 2022_samples/
│   └── 2023_samples/
├── scripts/                       # Analysis scripts
│   ├── 01_quality_control.sh
│   ├── 02_taxonomic_classification.sh
│   ├── 03_diversity_analysis.R
│   └── 04_comparative_analysis.R
├── notebooks/                     # Jupyter/R notebooks for interactive analysis
│   ├── 01_QC_report.ipynb
│   ├── 02_taxonomic_profiling.ipynb
│   └── 03_diversity_visualization.ipynb
├── results/                       # Analysis outputs
│   ├── qc/                       # Quality control reports
│   ├── taxonomy/                 # Taxonomic classification results
│   ├── diversity/                # Diversity analysis
│   └── figures/                  # Publication-ready figures
├── config/                        # Configuration files
│   └── config.yaml
├── sample_manifest.csv           # Sample metadata
└── README.md                     # This file
```

## Analysis Workflow

### 1. Quality Control
- FastQC for raw read quality assessment
- MultiQC for aggregated QC reports
- Trimmomatic/fastp for adapter trimming and quality filtering

### 2. Taxonomic Classification
- **Kraken2/Bracken**: Fast k-mer based classification
- **MetaPhlAn4**: Marker gene-based profiling
- Generate taxonomic profiles at multiple levels (phylum, class, order, family, genus, species)

### 3. Diversity Analysis
- **Alpha diversity**: Shannon, Simpson, Chao1, observed species
- **Beta diversity**: Bray-Curtis, Weighted/Unweighted UniFrac
- PCoA and NMDS ordination
- Statistical testing (PERMANOVA, ANOSIM)

### 4. Comparative Analysis
- Temporal comparison (2022 vs 2023)
- Site-specific patterns
- Core microbiome identification
- Differential abundance analysis

### 5. Functional Analysis (Optional)
- HUMAnN3 for functional profiling
- KEGG pathway analysis
- Antibiotic resistance gene detection

## Requirements

### Software Dependencies
- FastQC (>= 0.11.9)
- MultiQC (>= 1.14)
- fastp (>= 0.23)
- Kraken2 (>= 2.1.2)
- Bracken (>= 2.8)
- Python (>= 3.8) with packages:
  - pandas
  - numpy
  - matplotlib
  - seaborn
  - biopython
  - scipy
- R (>= 4.0) with packages:
  - phyloseq
  - vegan
  - ggplot2
  - dplyr
  - tidyr

### Database Requirements
- Kraken2 standard database (~50GB)
  - Download: `kraken2-build --standard --db kraken2_db`
- Or use smaller databases (MiniKraken, PlusPF, etc.)

## Quick Start

### 1. Set up data links (already done)
```bash
ln -s "/Users/admin/Desktop/PhD_Data_analysis/0.2mmMGS DATA_2022" data/2022_samples
ln -s "/Users/admin/Desktop/PhD_Data_analysis/0.2mmMGS DATA_2023" data/2023_samples
```

### 2. Install dependencies
```bash
# Using conda
conda env create -f environment.yml
conda activate metagenomics

# Or using pip
pip install -r requirements.txt
```

### 3. Run quality control
```bash
bash scripts/01_quality_control.sh
```

### 4. Run taxonomic classification
```bash
bash scripts/02_taxonomic_classification.sh
```

### 5. Analyze diversity
```bash
Rscript scripts/03_diversity_analysis.R
```

### 6. Generate visualizations
```bash
jupyter notebook notebooks/03_diversity_visualization.ipynb
```

## Results

Results will be organized in the `results/` directory:
- `results/qc/`: Quality control reports and filtered reads
- `results/taxonomy/`: Taxonomic classification outputs
- `results/diversity/`: Diversity metrics and ordination
- `results/figures/`: Publication-ready figures

## Citation

If you use this pipeline, please cite the relevant tools:
- FastQC: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
- Kraken2: Wood et al. (2019) Genome Biology
- Bracken: Lu et al. (2017) PeerJ Computer Science
- phyloseq: McMurdie & Holmes (2013) PLOS ONE

## Contact

For questions or issues, please open an issue on GitHub.
