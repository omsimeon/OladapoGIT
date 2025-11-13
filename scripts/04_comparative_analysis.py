#!/usr/bin/env python3

"""
Comparative Analysis Script for Metagenomic Data
This script performs:
1. Temporal comparison (2022 vs 2023)
2. Site-specific patterns
3. Core microbiome identification
4. Differential abundance analysis
5. Visualization of compositional differences
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

# Set plotting style
sns.set_style("whitegrid")
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300

print("=" * 60)
print("Starting Comparative Analysis")
print("=" * 60)
print()

# Setup directories
output_dir = Path("results/diversity")
figure_dir = Path("results/figures")
output_dir.mkdir(parents=True, exist_ok=True)
figure_dir.mkdir(parents=True, exist_ok=True)

# ============================================================================
# 1. Load Data
# ============================================================================

print("Loading data...")

# Load abundance tables at different taxonomic levels
abundance_species = pd.read_csv("results/taxonomy/abundance_tables/relative_abundance_species.csv", index_col=0)
abundance_genus = pd.read_csv("results/taxonomy/abundance_tables/relative_abundance_genus.csv", index_col=0)
abundance_phylum = pd.read_csv("results/taxonomy/abundance_tables/relative_abundance_phylum.csv", index_col=0)

# Load metadata
metadata = pd.read_csv("sample_manifest.csv", index_col=0)

print(f"  Loaded species-level data: {abundance_species.shape[0]} taxa × {abundance_species.shape[1]} samples")
print(f"  Loaded genus-level data: {abundance_genus.shape[0]} taxa × {abundance_genus.shape[1]} samples")
print(f"  Loaded phylum-level data: {abundance_phylum.shape[0]} taxa × {abundance_phylum.shape[1]} samples")
print(f"  Loaded metadata for {len(metadata)} samples")
print()

# ============================================================================
# 2. Taxonomic Composition Visualization
# ============================================================================

print("=" * 60)
print("Generating Taxonomic Composition Plots")
print("=" * 60)
print()

def plot_stacked_barplot(abundance_df, metadata, level, top_n=20, group_by='sample_id'):
    """Create stacked barplot of taxonomic composition"""

    # Get top N taxa by mean abundance
    mean_abundance = abundance_df.mean(axis=1)
    top_taxa = mean_abundance.nlargest(top_n).index.tolist()

    # Create "Other" category for remaining taxa
    plot_df = abundance_df.loc[top_taxa].T
    plot_df['Other'] = 100 - plot_df.sum(axis=1)

    # Add metadata
    plot_df = plot_df.merge(metadata[['year', 'site']], left_index=True, right_index=True, how='left')

    # Sort by year and site
    plot_df = plot_df.sort_values(['year', 'site'])

    # Prepare data for plotting
    taxa_cols = [col for col in plot_df.columns if col not in ['year', 'site']]
    plot_data = plot_df[taxa_cols]

    # Create figure
    fig, ax = plt.subplots(figsize=(14, 8))

    # Generate color palette
    colors = sns.color_palette("tab20", n_colors=len(taxa_cols)-1) + [(0.8, 0.8, 0.8)]

    # Create stacked barplot
    plot_data.plot(kind='bar', stacked=True, ax=ax, color=colors, width=0.8)

    ax.set_xlabel("Sample", fontsize=12, fontweight='bold')
    ax.set_ylabel("Relative Abundance (%)", fontsize=12, fontweight='bold')
    ax.set_title(f"Taxonomic Composition - {level.capitalize()} Level (Top {top_n})",
                 fontsize=14, fontweight='bold')
    ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=8, ncol=1)
    ax.set_xticklabels(plot_df.index, rotation=90, ha='right', fontsize=8)

    plt.tight_layout()

    return fig

# Plot phylum-level composition
print("  Generating phylum-level composition plot...")
fig1 = plot_stacked_barplot(abundance_phylum, metadata, 'phylum', top_n=10)
fig1.savefig(figure_dir / "composition_phylum.pdf", bbox_inches='tight')
fig1.savefig(figure_dir / "composition_phylum.png", bbox_inches='tight')
plt.close(fig1)
print(f"    Saved: {figure_dir}/composition_phylum.pdf")

# Plot genus-level composition
print("  Generating genus-level composition plot...")
fig2 = plot_stacked_barplot(abundance_genus, metadata, 'genus', top_n=20)
fig2.savefig(figure_dir / "composition_genus.pdf", bbox_inches='tight')
fig2.savefig(figure_dir / "composition_genus.png", bbox_inches='tight')
plt.close(fig2)
print(f"    Saved: {figure_dir}/composition_genus.pdf")

print()

# ============================================================================
# 3. Temporal Comparison (2022 vs 2023)
# ============================================================================

print("=" * 60)
print("Temporal Comparison Analysis")
print("=" * 60)
print()

def compare_years(abundance_df, metadata, level):
    """Compare taxonomic composition between years"""

    # Merge with metadata
    data_with_meta = abundance_df.T.merge(metadata[['year', 'site']],
                                          left_index=True, right_index=True)

    # Group by year
    year_2022 = data_with_meta[data_with_meta['year'] == 2022].drop(['year', 'site'], axis=1)
    year_2023 = data_with_meta[data_with_meta['year'] == 2023].drop(['year', 'site'], axis=1)

    # Calculate mean abundance per year
    mean_2022 = year_2022.mean()
    mean_2023 = year_2023.mean()

    # Statistical testing (Mann-Whitney U test for each taxon)
    p_values = []
    fold_changes = []

    for taxon in abundance_df.index:
        vals_2022 = year_2022[taxon].values
        vals_2023 = year_2023[taxon].values

        if len(vals_2022) > 1 and len(vals_2023) > 1:
            _, p_val = stats.mannwhitneyu(vals_2022, vals_2023, alternative='two-sided')
            p_values.append(p_val)
        else:
            p_values.append(1.0)

        # Calculate fold change (log2)
        mean_val_2022 = mean_2022[taxon] + 0.001  # Pseudocount
        mean_val_2023 = mean_2023[taxon] + 0.001
        fc = np.log2(mean_val_2023 / mean_val_2022)
        fold_changes.append(fc)

    # Create results dataframe
    results_df = pd.DataFrame({
        'Taxon': abundance_df.index,
        'Mean_2022': mean_2022.values,
        'Mean_2023': mean_2023.values,
        'Log2FC': fold_changes,
        'P_value': p_values
    })

    # Apply multiple testing correction (Benjamini-Hochberg)
    from scipy.stats import false_discovery_control
    results_df['P_adjusted'] = false_discovery_control(results_df['P_value'])

    # Sort by absolute fold change
    results_df = results_df.sort_values('Log2FC', key=abs, ascending=False)

    return results_df

print("  Analyzing temporal differences at species level...")
temporal_species = compare_years(abundance_species, metadata, 'species')
temporal_species.to_csv(output_dir / "temporal_comparison_species.csv", index=False)

print("  Analyzing temporal differences at genus level...")
temporal_genus = compare_years(abundance_genus, metadata, 'genus')
temporal_genus.to_csv(output_dir / "temporal_comparison_genus.csv", index=False)

# Print significant differences
sig_threshold = 0.05
significant_taxa = temporal_genus[temporal_genus['P_adjusted'] < sig_threshold]

print(f"\n  Significantly different genera (FDR < {sig_threshold}):")
if len(significant_taxa) > 0:
    print(f"  Found {len(significant_taxa)} significant differences")
    print("\n  Top 10 most differentially abundant genera:")
    print(significant_taxa.head(10)[['Taxon', 'Mean_2022', 'Mean_2023', 'Log2FC', 'P_adjusted']].to_string(index=False))
else:
    print("  No significant differences found at this threshold")

print()

# ============================================================================
# 4. Core Microbiome Analysis
# ============================================================================

print("=" * 60)
print("Core Microbiome Analysis")
print("=" * 60)
print()

def identify_core_microbiome(abundance_df, prevalence_threshold=0.5, abundance_threshold=0.1):
    """Identify core microbiome members"""

    # Calculate prevalence (proportion of samples where taxon is present)
    presence_matrix = (abundance_df > abundance_threshold).astype(int)
    prevalence = presence_matrix.sum(axis=1) / abundance_df.shape[1]

    # Calculate mean abundance
    mean_abundance = abundance_df.mean(axis=1)

    # Identify core taxa
    core_taxa = prevalence[prevalence >= prevalence_threshold].index.tolist()

    core_df = pd.DataFrame({
        'Taxon': abundance_df.index,
        'Prevalence': prevalence.values,
        'Mean_Abundance': mean_abundance.values,
        'Is_Core': abundance_df.index.isin(core_taxa)
    })

    core_df = core_df.sort_values('Prevalence', ascending=False)

    return core_df

print(f"  Identifying core microbiome (prevalence >= 50%, abundance >= 0.1%)...")
core_genus = identify_core_microbiome(abundance_genus, prevalence_threshold=0.5, abundance_threshold=0.1)
core_genus.to_csv(output_dir / "core_microbiome_genus.csv", index=False)

core_taxa_list = core_genus[core_genus['Is_Core']]['Taxon'].tolist()
print(f"  Found {len(core_taxa_list)} core genera")

if len(core_taxa_list) > 0:
    print(f"\n  Top 10 core genera:")
    print(core_genus[core_genus['Is_Core']].head(10)[['Taxon', 'Prevalence', 'Mean_Abundance']].to_string(index=False))

print()

# ============================================================================
# 5. Site-Specific Patterns
# ============================================================================

print("=" * 60)
print("Site-Specific Pattern Analysis")
print("=" * 60)
print()

# Calculate mean abundance per site
site_composition = abundance_genus.T.merge(metadata[['site', 'year']],
                                           left_index=True, right_index=True)

site_means = site_composition.groupby('site').mean()
site_means = site_means.drop('year', axis=1, errors='ignore')

# Get top genera
top_genera = abundance_genus.mean(axis=1).nlargest(20).index

# Create heatmap
fig, ax = plt.subplots(figsize=(12, 10))
sns.heatmap(site_means[top_genera].T, cmap="YlOrRd", annot=False,
            cbar_kws={'label': 'Mean Relative Abundance (%)'},
            linewidths=0.5, linecolor='gray')
ax.set_xlabel("Site", fontsize=12, fontweight='bold')
ax.set_ylabel("Genus", fontsize=12, fontweight='bold')
ax.set_title("Site-Specific Taxonomic Patterns (Top 20 Genera)", fontsize=14, fontweight='bold')
plt.tight_layout()
fig.savefig(figure_dir / "site_specific_heatmap.pdf", bbox_inches='tight')
fig.savefig(figure_dir / "site_specific_heatmap.png", bbox_inches='tight')
plt.close(fig)

print(f"  Saved: {figure_dir}/site_specific_heatmap.pdf")
print()

# ============================================================================
# 6. Volcano Plot for Temporal Comparison
# ============================================================================

print("=" * 60)
print("Generating Volcano Plot")
print("=" * 60)
print()

fig, ax = plt.subplots(figsize=(10, 8))

# Prepare data for volcano plot
volcano_data = temporal_genus.copy()
volcano_data['-log10(P_adj)'] = -np.log10(volcano_data['P_adjusted'])

# Color by significance and fold change
colors = []
for idx, row in volcano_data.iterrows():
    if row['P_adjusted'] < 0.05 and abs(row['Log2FC']) > 1:
        colors.append('red' if row['Log2FC'] > 0 else 'blue')
    else:
        colors.append('gray')

volcano_data['color'] = colors

# Plot
ax.scatter(volcano_data['Log2FC'], volcano_data['-log10(P_adj)'],
           c=volcano_data['color'], alpha=0.6, s=50)

# Add threshold lines
ax.axhline(y=-np.log10(0.05), color='black', linestyle='--', linewidth=1, alpha=0.5)
ax.axvline(x=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
ax.axvline(x=-1, color='black', linestyle='--', linewidth=1, alpha=0.5)

# Label top taxa
sig_taxa = volcano_data[volcano_data['P_adjusted'] < 0.05].nlargest(10, '-log10(P_adj)')
for idx, row in sig_taxa.iterrows():
    ax.annotate(row['Taxon'], (row['Log2FC'], row['-log10(P_adj)']),
                fontsize=8, alpha=0.7)

ax.set_xlabel("Log2 Fold Change (2023 vs 2022)", fontsize=12, fontweight='bold')
ax.set_ylabel("-log10(Adjusted P-value)", fontsize=12, fontweight='bold')
ax.set_title("Differential Abundance: 2023 vs 2022 (Genus Level)", fontsize=14, fontweight='bold')

# Add legend
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor='red', markersize=8, label='Enriched in 2023'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor='blue', markersize=8, label='Enriched in 2022'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor='gray', markersize=8, label='Not significant')
]
ax.legend(handles=legend_elements, loc='upper right')

plt.tight_layout()
fig.savefig(figure_dir / "volcano_plot_temporal.pdf", bbox_inches='tight')
fig.savefig(figure_dir / "volcano_plot_temporal.png", bbox_inches='tight')
plt.close(fig)

print(f"  Saved: {figure_dir}/volcano_plot_temporal.pdf")
print()

# ============================================================================
# Summary
# ============================================================================

print("=" * 60)
print("Comparative Analysis Complete!")
print("=" * 60)
print(f"Results saved in: {output_dir}")
print(f"Figures saved in: {figure_dir}")
print("\nKey findings:")
print(f"  - Core microbiome: {len(core_taxa_list)} genera")
print(f"  - Significantly different genera (2023 vs 2022): {len(significant_taxa)}")
print(f"  - Total sites analyzed: {len(metadata['site'].unique())}")
print("\nNext step: Explore interactive visualizations in notebooks/")
