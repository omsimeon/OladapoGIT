#!/usr/bin/env python3

"""
Pathway and Functional Analysis Script
This script performs:
1. Pathway abundance comparison between years/sites
2. Differential pathway analysis
3. Functional enrichment analysis
4. Metabolic pathway visualization
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from scipy import stats
from scipy.stats import false_discovery_control
import warnings
warnings.filterwarnings('ignore')

# Set plotting style
sns.set_style("whitegrid")
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300

print("=" * 80)
print("Pathway and Functional Analysis")
print("=" * 80)
print()

# Setup directories
input_dir = Path("results/functional/merged_tables")
output_dir = Path("results/functional/analysis")
figure_dir = Path("results/figures/functional")
output_dir.mkdir(parents=True, exist_ok=True)
figure_dir.mkdir(parents=True, exist_ok=True)

# ============================================================================
# 1. Load Data
# ============================================================================

print("Loading functional data...")

# Load pathway abundances (relative abundance, named)
pathways_file = input_dir / "pathabundance_relab_names.tsv"
if not pathways_file.exists():
    print(f"ERROR: {pathways_file} not found!")
    print("Please run scripts/05_functional_profiling_humann3.sh first.")
    exit(1)

pathways = pd.read_csv(pathways_file, sep="\t", index_col=0)

# Remove UNMAPPED/UNINTEGRATED
pathways = pathways[~pathways.index.str.contains("UNMAPPED|UNINTEGRATED")]

# Remove stratified pathways (keep only total abundances)
pathways = pathways[~pathways.index.str.contains(r'\|')]

print(f"  Loaded {len(pathways)} pathways across {len(pathways.columns)} samples")

# Load KEGG orthologs
ko_file = input_dir / "genefamilies_ko_names.tsv"
if ko_file.exists():
    ko_data = pd.read_csv(ko_file, sep="\t", index_col=0)
    ko_data = ko_data[~ko_data.index.str.contains("UNMAPPED|UNGROUPED")]
    ko_data = ko_data[~ko_data.index.str.contains(r'\|')]
    print(f"  Loaded {len(ko_data)} KEGG orthologs")
else:
    print("  WARNING: KEGG ortholog data not found")
    ko_data = None

# Load metadata
metadata = pd.read_csv("sample_manifest.csv", index_col=0)
print(f"  Loaded metadata for {len(metadata)} samples")
print()

# ============================================================================
# 2. Overall Pathway Composition
# ============================================================================

print("=" * 80)
print("Overall Pathway Composition")
print("=" * 80)
print()

# Top pathways
top_n = 30
top_pathways = pathways.mean(axis=1).nlargest(top_n)

print(f"Top {top_n} most abundant pathways:")
print("-" * 80)
for i, (pathway, abundance) in enumerate(top_pathways.items(), 1):
    print(f"{i:2d}. {pathway[:65]:65s}: {abundance:>8.4f}%")

# Save top pathways
top_pathways.to_csv(output_dir / "top_pathways_overall.csv")
print(f"\nSaved to: {output_dir}/top_pathways_overall.csv")
print()

# ============================================================================
# 3. Pathway Diversity
# ============================================================================

print("=" * 80)
print("Pathway Diversity Analysis")
print("=" * 80)
print()

# Calculate pathway richness and diversity
pathway_richness = (pathways > 0).sum(axis=0)
pathway_shannon = -(pathways / 100 * np.log(pathways / 100 + 1e-10)).sum(axis=0)

diversity_df = pd.DataFrame({
    'Sample': pathways.columns,
    'Pathway_Richness': pathway_richness.values,
    'Pathway_Shannon': pathway_shannon.values
})

# Add metadata
diversity_df = diversity_df.merge(metadata[['year', 'site']],
                                  left_on='Sample', right_index=True)

print("Pathway diversity summary:")
print(diversity_df.groupby('year')[['Pathway_Richness', 'Pathway_Shannon']].describe())

# Save diversity metrics
diversity_df.to_csv(output_dir / "pathway_diversity.csv", index=False)
print(f"\nSaved to: {output_dir}/pathway_diversity.csv")
print()

# ============================================================================
# 4. Temporal Comparison (2022 vs 2023)
# ============================================================================

print("=" * 80)
print("Temporal Comparison (2022 vs 2023)")
print("=" * 80)
print()

def compare_groups(data_df, metadata_df, group_col, group1, group2):
    """Compare pathway abundance between two groups"""

    # Get samples for each group
    samples_g1 = metadata_df[metadata_df[group_col] == group1].index
    samples_g2 = metadata_df[metadata_df[group_col] == group2].index

    # Get data for each group
    data_g1 = data_df[samples_g1]
    data_g2 = data_df[samples_g2]

    # Calculate statistics
    results = []
    for pathway in data_df.index:
        vals_g1 = data_g1.loc[pathway].values
        vals_g2 = data_g2.loc[pathway].values

        # Mann-Whitney U test
        if len(vals_g1) > 1 and len(vals_g2) > 1:
            stat, p_val = stats.mannwhitneyu(vals_g1, vals_g2, alternative='two-sided')
        else:
            p_val = 1.0

        # Effect size (log2 fold change)
        mean_g1 = vals_g1.mean() + 0.001
        mean_g2 = vals_g2.mean() + 0.001
        log2fc = np.log2(mean_g2 / mean_g1)

        results.append({
            'Pathway': pathway,
            f'Mean_{group1}': vals_g1.mean(),
            f'Mean_{group2}': vals_g2.mean(),
            'Log2FC': log2fc,
            'P_value': p_val
        })

    results_df = pd.DataFrame(results)

    # FDR correction
    results_df['P_adjusted'] = false_discovery_control(results_df['P_value'].values)

    # Sort by absolute fold change
    results_df = results_df.sort_values('Log2FC', key=abs, ascending=False)

    return results_df

# Compare years
print("Comparing pathways between 2022 and 2023...")
temporal_comparison = compare_groups(pathways, metadata, 'year', 2022, 2023)
temporal_comparison.to_csv(output_dir / "temporal_pathway_comparison.csv", index=False)

# Show significant pathways
sig_pathways = temporal_comparison[temporal_comparison['P_adjusted'] < 0.05]
print(f"\nSignificantly different pathways (FDR < 0.05): {len(sig_pathways)}")

if len(sig_pathways) > 0:
    print("\nTop 15 most differentially abundant pathways:")
    print("-" * 80)
    display_cols = ['Pathway', 'Mean_2022', 'Mean_2023', 'Log2FC', 'P_adjusted']
    for _, row in sig_pathways.head(15).iterrows():
        pathway = row['Pathway'][:60]
        print(f"{pathway:60s} | FC: {row['Log2FC']:>6.2f} | p: {row['P_adjusted']:.2e}")
else:
    print("No significant differences found")

print(f"\nSaved to: {output_dir}/temporal_pathway_comparison.csv")
print()

# ============================================================================
# 5. Functional Category Analysis
# ============================================================================

print("=" * 80)
print("Functional Category Analysis")
print("=" * 80)
print()

# Define major functional categories (MetaCyc superpathways)
functional_categories = {
    'Energy Metabolism': ['respiration', 'fermentation', 'TCA', 'glycolysis', 'photosynthesis'],
    'Nitrogen Metabolism': ['nitrogen', 'nitrate', 'nitrite', 'ammonia', 'urea', 'denitrification'],
    'Carbon Metabolism': ['carbon', 'methane', 'acetate', 'propanoate', 'butyrate'],
    'Phosphorus Metabolism': ['phosphate', 'phosphorus', 'polyphosphate'],
    'Sulfur Metabolism': ['sulfate', 'sulfur', 'sulfite', 'thiosulfate'],
    'Biosynthesis': ['biosynthesis', 'synthesis of'],
    'Degradation': ['degradation', 'utilization'],
    'Stress Response': ['stress', 'detoxification', 'resistance'],
}

# Categorize pathways
def categorize_pathway(pathway_name):
    """Assign pathway to functional category"""
    pathway_lower = pathway_name.lower()
    for category, keywords in functional_categories.items():
        if any(kw in pathway_lower for kw in keywords):
            return category
    return 'Other'

pathways_categorized = pathways.copy()
pathways_categorized['Category'] = pathways_categorized.index.map(categorize_pathway)

# Sum abundances by category
category_abundance = pathways_categorized.groupby('Category').sum().T

# Add metadata
category_abundance = category_abundance.merge(metadata[['year', 'site']],
                                               left_index=True, right_index=True)

# Compare categories between years
print("Functional category abundances by year:")
category_by_year = category_abundance.groupby('year').mean()
category_by_year = category_by_year.drop(['year', 'site'], axis=1, errors='ignore')
print(category_by_year.T.round(2))

category_by_year.T.to_csv(output_dir / "functional_categories_by_year.csv")
print(f"\nSaved to: {output_dir}/functional_categories_by_year.csv")
print()

# ============================================================================
# 6. Visualization
# ============================================================================

print("=" * 80)
print("Generating Visualizations")
print("=" * 80)
print()

# Plot 1: Top pathways heatmap
print("  Creating pathway heatmap...")
top_pathways_data = pathways.loc[top_pathways.index]

# Sort samples by year and site
sample_order = metadata.sort_values(['year', 'site']).index
top_pathways_data = top_pathways_data[sample_order]

fig, ax = plt.subplots(figsize=(14, 12))
sns.heatmap(top_pathways_data, cmap="YlOrRd",
            cbar_kws={'label': 'Relative Abundance (%)'},
            linewidths=0.5, linecolor='gray', ax=ax)
ax.set_xlabel("Sample", fontsize=14, fontweight='bold')
ax.set_ylabel("Pathway", fontsize=14, fontweight='bold')
ax.set_title(f"Top {top_n} MetaCyc Pathways", fontsize=16, fontweight='bold')
plt.xticks(rotation=90, fontsize=8)
plt.yticks(fontsize=8)
plt.tight_layout()
fig.savefig(figure_dir / "pathway_heatmap_top30.pdf", bbox_inches='tight')
fig.savefig(figure_dir / "pathway_heatmap_top30.png", bbox_inches='tight', dpi=300)
plt.close(fig)
print(f"    Saved: {figure_dir}/pathway_heatmap_top30.pdf")

# Plot 2: Functional categories by year
print("  Creating functional category barplot...")
fig, ax = plt.subplots(figsize=(12, 6))
category_by_year.T.plot(kind='bar', ax=ax, color=['steelblue', 'coral'])
ax.set_xlabel("Functional Category", fontsize=14, fontweight='bold')
ax.set_ylabel("Mean Relative Abundance (%)", fontsize=14, fontweight='bold')
ax.set_title("Functional Categories: 2022 vs 2023", fontsize=16, fontweight='bold')
ax.legend(['2022', '2023'], fontsize=12)
plt.xticks(rotation=45, ha='right')
plt.tight_layout()
fig.savefig(figure_dir / "functional_categories_comparison.pdf", bbox_inches='tight')
fig.savefig(figure_dir / "functional_categories_comparison.png", bbox_inches='tight', dpi=300)
plt.close(fig)
print(f"    Saved: {figure_dir}/functional_categories_comparison.pdf")

# Plot 3: Pathway diversity
print("  Creating pathway diversity plots...")
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

sns.boxplot(data=diversity_df, x='year', y='Pathway_Richness', ax=axes[0], palette='Set2')
sns.swarmplot(data=diversity_df, x='year', y='Pathway_Richness', ax=axes[0],
              color='black', alpha=0.5, size=6)
axes[0].set_xlabel("Year", fontsize=14, fontweight='bold')
axes[0].set_ylabel("Pathway Richness", fontsize=14, fontweight='bold')
axes[0].set_title("Pathway Richness by Year", fontsize=14, fontweight='bold')

sns.boxplot(data=diversity_df, x='year', y='Pathway_Shannon', ax=axes[1], palette='Set2')
sns.swarmplot(data=diversity_df, x='year', y='Pathway_Shannon', ax=axes[1],
              color='black', alpha=0.5, size=6)
axes[1].set_xlabel("Year", fontsize=14, fontweight='bold')
axes[1].set_ylabel("Pathway Shannon Diversity", fontsize=14, fontweight='bold')
axes[1].set_title("Pathway Diversity by Year", fontsize=14, fontweight='bold')

plt.tight_layout()
fig.savefig(figure_dir / "pathway_diversity.pdf", bbox_inches='tight')
fig.savefig(figure_dir / "pathway_diversity.png", bbox_inches='tight', dpi=300)
plt.close(fig)
print(f"    Saved: {figure_dir}/pathway_diversity.pdf")

# Plot 4: Volcano plot
print("  Creating volcano plot...")
if len(temporal_comparison) > 0:
    fig, ax = plt.subplots(figsize=(10, 8))

    volcano_data = temporal_comparison.copy()
    volcano_data['-log10(P_adj)'] = -np.log10(volcano_data['P_adjusted'] + 1e-300)

    # Color by significance
    colors = ['red' if (p < 0.05 and abs(fc) > 1) else 'gray'
              for p, fc in zip(volcano_data['P_adjusted'], volcano_data['Log2FC'])]

    ax.scatter(volcano_data['Log2FC'], volcano_data['-log10(P_adj)'],
               c=colors, alpha=0.6, s=30)

    # Threshold lines
    ax.axhline(y=-np.log10(0.05), color='black', linestyle='--', linewidth=1, alpha=0.5)
    ax.axvline(x=1, color='black', linestyle='--', linewidth=1, alpha=0.5)
    ax.axvline(x=-1, color='black', linestyle='--', linewidth=1, alpha=0.5)

    # Label top pathways
    sig_data = volcano_data[volcano_data['P_adjusted'] < 0.05].nlargest(10, '-log10(P_adj)')
    for _, row in sig_data.iterrows():
        pathway_label = row['Pathway'][:40]
        ax.annotate(pathway_label, (row['Log2FC'], row['-log10(P_adj)']),
                    fontsize=7, alpha=0.7)

    ax.set_xlabel("Log2 Fold Change (2023 vs 2022)", fontsize=12, fontweight='bold')
    ax.set_ylabel("-log10(Adjusted P-value)", fontsize=12, fontweight='bold')
    ax.set_title("Differential Pathway Abundance", fontsize=14, fontweight='bold')

    plt.tight_layout()
    fig.savefig(figure_dir / "pathway_volcano_plot.pdf", bbox_inches='tight')
    fig.savefig(figure_dir / "pathway_volcano_plot.png", bbox_inches='tight', dpi=300)
    plt.close(fig)
    print(f"    Saved: {figure_dir}/pathway_volcano_plot.pdf")

print()

# ============================================================================
# Summary
# ============================================================================

print("=" * 80)
print("Pathway Analysis Complete!")
print("=" * 80)
print(f"Results saved in: {output_dir}")
print(f"Figures saved in: {figure_dir}")
print("\nKey findings:")
print(f"  - Total pathways detected: {len(pathways)}")
print(f"  - Mean pathway richness: {diversity_df['Pathway_Richness'].mean():.0f}")
print(f"  - Significantly different pathways (2023 vs 2022): {len(sig_pathways)}")
print("\nNext step: Explore results in notebooks/04_functional_analysis.ipynb")
