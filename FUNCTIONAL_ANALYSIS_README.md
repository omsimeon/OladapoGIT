# Functional Metagenomic Analysis Pipeline

**Purpose**: Functional profiling of shotgun metagenomic data from water samples to complement existing 16S taxonomic analysis.

## Why Functional Analysis?

Since you already have **16S taxonomic data**, the primary value of your shotgun metagenomic data is **functional analysis**:

| What 16S Provides | What MGS Adds |
|-------------------|---------------|
| ✅ Taxonomic composition | ✅ **Metabolic pathways** |
| ✅ Who's there | ✅ **What they can do** |
| ✅ Bacterial/archaeal diversity | ✅ **Gene functions** |
| ❌ Limited functional prediction | ✅ **Antibiotic resistance genes** |
| ❌ No functional genes | ✅ **Biosynthetic capabilities** |

## Analysis Workflow

```
Raw FASTQ Files
    ↓
[1] Quality Control ← You may have done this
    ↓
[2] Functional Profiling (HUMAnN3)
    ├── Gene families (UniRef90)
    ├── Pathway abundance (MetaCyc)
    └── Functional categories (GO, KEGG, EC)
    ↓
[3] AMR Gene Detection
    ├── AMRFinderPlus
    └── ABRicate (CARD database)
    ↓
[4] Pathway Analysis
    ├── Temporal comparison (2022 vs 2023)
    ├── Site-specific patterns
    └── Biogeochemical cycles
    ↓
[5] Integration with 16S
    └── Link taxonomy to function
```

## Quick Start

### 1. Install Software (Ubuntu)

```bash
# Install conda if not already installed
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh

# Create environment
cd ~/path/to/OladapoGIT
conda env create -f environment.yml
conda activate metagenomics

# Verify installations
humann --version
amrfinder --version
```

### 2. Download Databases

See **[DATABASE_SETUP.md](DATABASE_SETUP.md)** for detailed instructions.

**Minimum required**:
```bash
# HUMAnN3 databases (~25 GB)
humann_databases --download chocophlan full databases/humann3/chocophlan
humann_databases --download uniref uniref90_diamond databases/humann3/uniref90
humann_databases --download utility_mapping full databases/humann3/utility_mapping

# AMR databases
amrfinder --update
```

### 3. Configure Database Paths

Update paths in scripts:

```bash
# Edit scripts/05_functional_profiling_humann3.sh
nano scripts/05_functional_profiling_humann3.sh

# Update these lines:
CHOCOPHLAN_DB="/absolute/path/to/databases/humann3/chocophlan"
UNIREF_DB="/absolute/path/to/databases/humann3/uniref90"
UTILITY_MAPPING="/absolute/path/to/databases/humann3/utility_mapping"
```

### 4. Run Functional Analysis

```bash
# Step 1: Quality control (if not already done)
bash scripts/01_quality_control.sh

# Step 2: Functional profiling (2-4 hours per sample)
bash scripts/05_functional_profiling_humann3.sh

# Step 3: Pathway analysis
python3 scripts/07_pathway_analysis.py

# Step 4: AMR detection (optional)
bash scripts/06_amr_detection.sh
```

### 5. Explore Results

```bash
# Launch Jupyter notebook
jupyter notebook

# Open:
# - notebooks/04_functional_analysis.ipynb
```

## Outputs

### Functional Profiling Results

```
results/functional/
├── merged_tables/
│   ├── genefamilies_cpm.tsv           # Gene family abundances
│   ├── pathabundance_relab_names.tsv  # MetaCyc pathways (MAIN OUTPUT)
│   ├── pathcoverage_all.tsv           # Pathway coverage
│   ├── genefamilies_ko_names.tsv      # KEGG orthologs
│   ├── genefamilies_go_names.tsv      # GO terms
│   └── genefamilies_ec_names.tsv      # Enzyme classifications
├── analysis/
│   ├── temporal_pathway_comparison.csv     # 2022 vs 2023
│   ├── functional_categories_by_year.csv   # Major categories
│   └── pathway_diversity.csv               # Diversity metrics
└── humann3/
    └── [sample]/                      # Per-sample HUMAnN3 outputs
```

### AMR Results

```
results/amr/
├── summary/
│   ├── amrfinderplus_combined.tsv     # All AMR genes detected
│   ├── abricate_summary.tsv           # CARD database results
│   └── amr_presence_absence.csv       # Binary matrix
├── amrfinderplus/                     # Per-sample AMR
└── abricate/                          # Per-sample CARD results
```

### Visualizations

```
results/figures/functional/
├── pathway_heatmap_top30.pdf          # Top pathways across samples
├── functional_categories_comparison.pdf # Categories by year
├── pathway_diversity.pdf              # Functional diversity
└── pathway_volcano_plot.pdf           # Differential abundance
```

## Key Analyses

### 1. Metabolic Pathways

**Files**: `results/functional/merged_tables/pathabundance_relab_names.tsv`

Identifies complete metabolic pathways present in each sample:
- Energy metabolism (TCA cycle, glycolysis, fermentation)
- Nutrient cycling (nitrogen, carbon, sulfur, phosphorus)
- Biosynthesis (amino acids, vitamins, cofactors)
- Degradation pathways (organic compounds)

### 2. Biogeochemical Cycles

Focus on water-relevant cycles:
- **Nitrogen**: Nitrification, denitrification, nitrogen fixation
- **Carbon**: Methanogenesis, carbon fixation, fermentation
- **Sulfur**: Sulfate reduction, sulfur oxidation
- **Phosphorus**: Polyphosphate metabolism

### 3. Antibiotic Resistance

Detect and quantify AMR genes:
- Resistance mechanisms (efflux pumps, target modification)
- Drug classes affected
- Temporal changes in resistance profiles

### 4. Temporal Comparison

Compare 2022 vs 2023:
- Which pathways increased/decreased?
- Functional diversity changes
- Emergence of new capabilities

### 5. Integration with 16S

**Key Questions**:
- Do dominant taxa (from 16S) correlate with abundant pathways (from MGS)?
- Is there functional redundancy despite taxonomic differences?
- Can we predict function from taxonomy?

## Expected Runtime (Ubuntu, 16 cores, 32GB RAM)

- **QC**: 2-4 hours (20 samples)
- **Functional profiling**: 20-40 hours (1-2 hours per sample)
  - Can run samples in parallel if you have resources
- **AMR detection**: 4-8 hours (includes assembly)
- **Analysis scripts**: 10-30 minutes

**Total**: ~1-2 days for complete functional analysis

## Comparison: 16S vs Shotgun MGS

### What to Keep from 16S:
- ✅ Taxonomic composition (who's there)
- ✅ Alpha/beta diversity
- ✅ Community structure

### What MGS Adds:
- ✅ **Metabolic potential** (what they can do)
- ✅ **Actual genes present** (not predictions)
- ✅ **AMR genes**
- ✅ **Functional genes** from all domains (not just bacteria)
- ✅ **Strain-level resolution**

### Integration Strategy:
1. **Compare taxonomy**: Validate 16S findings with MGS taxonomy
2. **Link function to taxonomy**: Which taxa contribute which functions?
3. **Functional redundancy**: Same function, different taxa?
4. **Unique insights**: Functions that couldn't be predicted from 16S

## Troubleshooting

### HUMAnN3 runs slowly
- Use UniRef50 instead of UniRef90 (faster, less sensitive)
- Reduce `--threads` if running out of memory
- Process samples one at a time

### Out of memory
- HUMAnN3 can use 10-20GB RAM per sample
- Add `--memory-use minimum` flag
- Run samples sequentially

### Low pathway coverage
- Normal for environmental samples
- Many genes won't map to known pathways
- Focus on well-covered pathways (>50% coverage)

### Database download fails
- Use wget directly (links in DATABASE_SETUP.md)
- Check disk space (need 50-100GB free)
- Some downloads are slow (overnight recommended)

## Publication-Ready Outputs

### Key Figures:
1. **Pathway heatmap**: Shows functional composition
2. **Functional categories**: Broad metabolic capabilities
3. **Volcano plot**: Temporal changes in pathways
4. **Integration figure**: Link 16S taxonomy with MGS function

### Key Tables:
1. Top pathways overall
2. Differentially abundant pathways (2022 vs 2023)
3. Site-specific functional signatures
4. AMR gene inventory

## Citations

If using this pipeline, please cite:

**HUMAnN3**:
- Beghini et al. (2021) "Integrating taxonomic, functional, and strain-level profiling of diverse microbial communities with bioBakery 3" eLife

**MetaCyc**:
- Caspi et al. (2020) "The MetaCyc database of metabolic pathways and enzymes" Nucleic Acids Research

**AMRFinderPlus**:
- Feldgarden et al. (2021) "AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence" Scientific Reports

**CARD**:
- Alcock et al. (2020) "CARD 2020: antibiotic resistome surveillance with the comprehensive antibiotic resistance database" Nucleic Acids Research

## Support

**Questions about functional analysis?**
- Check HUMAnN3 docs: https://huttenhower.sph.harvard.edu/humann/
- MetaCyc pathways: https://metacyc.org/
- KEGG database: https://www.genome.jp/kegg/

**Issues with the pipeline?**
- Check logs in `results/functional/humann3/[sample]/[sample]_log.txt`
- Review QC first: ensure good quality data
- Verify database paths are correct

## Next Steps After Analysis

1. **Review functional composition**: What metabolic capabilities are present?
2. **Identify temporal changes**: How did functions change 2022→2023?
3. **Examine biogeochemical cycles**: Focus on N, C, S, P metabolism
4. **Check AMR genes**: Any resistance concerns?
5. **Integrate with 16S**: Link taxonomy to function
6. **Biological interpretation**: What do the changes mean ecologically?
7. **Generate figures**: Publication-ready visualizations
8. **Statistical validation**: Ensure changes are robust

Good luck with your functional analysis! 🧬🔬
