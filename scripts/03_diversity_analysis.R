#!/usr/bin/env Rscript

################################################################################
# Diversity Analysis Script for Metagenomic Data
# This script performs:
# 1. Alpha diversity analysis (Shannon, Simpson, Chao1, Observed)
# 2. Beta diversity analysis (Bray-Curtis, Jaccard)
# 3. Ordination (PCoA, NMDS)
# 4. Statistical testing (PERMANOVA, pairwise comparisons)
################################################################################

# Load required libraries
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
})

cat("========================================\n")
cat("Starting Diversity Analysis\n")
cat("========================================\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

# Set up directories
output_dir <- "results/diversity"
figure_dir <- "results/figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# 1. Load and prepare data
# ============================================================================

cat("Loading data...\n")

# Load abundance table (species level)
abundance_file <- "results/taxonomy/abundance_tables/abundance_species.csv"
if (!file.exists(abundance_file)) {
  stop("Error: Abundance table not found. Please run taxonomic classification first.")
}

otu_table_data <- read.csv(abundance_file, row.names = 1, check.names = FALSE)
cat(sprintf("  Loaded %d taxa across %d samples\n", nrow(otu_table_data), ncol(otu_table_data)))

# Load sample metadata
metadata <- read.csv("sample_manifest.csv", row.names = 1)
cat(sprintf("  Loaded metadata for %d samples\n", nrow(metadata)))

# Create phyloseq object
OTU <- otu_table(as.matrix(otu_table_data), taxa_are_rows = TRUE)
META <- sample_data(metadata)
physeq <- phyloseq(OTU, META)

cat("\nPhyloseq object summary:\n")
print(physeq)

# ============================================================================
# 2. Alpha Diversity Analysis
# ============================================================================

cat("\n========================================\n")
cat("Computing Alpha Diversity\n")
cat("========================================\n")

# Calculate alpha diversity metrics
alpha_div <- estimate_richness(physeq, measures = c("Observed", "Chao1", "Shannon", "Simpson"))

# Add metadata
alpha_div$Sample <- rownames(alpha_div)
alpha_div <- merge(alpha_div, metadata, by.x = "Sample", by.y = "row.names")

# Save alpha diversity results
write.csv(alpha_div, file.path(output_dir, "alpha_diversity.csv"), row.names = FALSE)
cat("  Saved alpha diversity metrics to:", file.path(output_dir, "alpha_diversity.csv"), "\n")

# Print summary statistics
cat("\nAlpha diversity summary by year:\n")
print(alpha_div %>%
  group_by(year) %>%
  summarise(
    Mean_Shannon = mean(Shannon),
    SD_Shannon = sd(Shannon),
    Mean_Observed = mean(Observed),
    SD_Observed = sd(Observed)
  ))

cat("\nAlpha diversity summary by site:\n")
print(alpha_div %>%
  group_by(site) %>%
  summarise(
    Mean_Shannon = mean(Shannon),
    SD_Shannon = sd(Shannon),
    Mean_Observed = mean(Observed),
    SD_Observed = sd(Observed)
  ))

# Statistical tests for alpha diversity
cat("\n--- Statistical Tests for Alpha Diversity ---\n")

# Test differences by year
cat("\nTesting Shannon diversity by year (t-test):\n")
shannon_year_test <- t.test(Shannon ~ year, data = alpha_div)
print(shannon_year_test)

cat("\nTesting Observed richness by year (t-test):\n")
obs_year_test <- t.test(Observed ~ year, data = alpha_div)
print(obs_year_test)

# Test differences by site (ANOVA)
if (length(unique(alpha_div$site)) > 2) {
  cat("\nTesting Shannon diversity by site (ANOVA):\n")
  shannon_site_anova <- aov(Shannon ~ site, data = alpha_div)
  print(summary(shannon_site_anova))

  # Post-hoc test if significant
  if (summary(shannon_site_anova)[[1]][["Pr(>F)"]][1] < 0.05) {
    cat("\nPost-hoc Tukey HSD test:\n")
    print(TukeyHSD(shannon_site_anova))
  }
}

# ============================================================================
# 3. Visualize Alpha Diversity
# ============================================================================

cat("\n========================================\n")
cat("Generating Alpha Diversity Plots\n")
cat("========================================\n")

# Reshape data for plotting
alpha_long <- alpha_div %>%
  select(Sample, year, site, Observed, Chao1, Shannon, Simpson) %>%
  pivot_longer(cols = c(Observed, Chao1, Shannon, Simpson),
               names_to = "Metric", values_to = "Value")

# Plot by year
p1 <- ggplot(alpha_long, aes(x = factor(year), y = Value, fill = factor(year))) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  facet_wrap(~Metric, scales = "free_y", ncol = 2) +
  labs(x = "Year", y = "Value", fill = "Year",
       title = "Alpha Diversity by Year") +
  theme_bw() +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(figure_dir, "alpha_diversity_by_year.pdf"), p1, width = 10, height = 8)
ggsave(file.path(figure_dir, "alpha_diversity_by_year.png"), p1, width = 10, height = 8, dpi = 300)
cat("  Saved:", file.path(figure_dir, "alpha_diversity_by_year.pdf"), "\n")

# Plot by site
p2 <- ggplot(alpha_long, aes(x = site, y = Value, fill = site)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
  facet_wrap(~Metric, scales = "free_y", ncol = 2) +
  labs(x = "Site", y = "Value", fill = "Site",
       title = "Alpha Diversity by Site") +
  theme_bw() +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(figure_dir, "alpha_diversity_by_site.pdf"), p2, width = 10, height = 8)
ggsave(file.path(figure_dir, "alpha_diversity_by_site.png"), p2, width = 10, height = 8, dpi = 300)
cat("  Saved:", file.path(figure_dir, "alpha_diversity_by_site.pdf"), "\n")

# ============================================================================
# 4. Beta Diversity Analysis
# ============================================================================

cat("\n========================================\n")
cat("Computing Beta Diversity\n")
cat("========================================\n")

# Calculate distance matrices
dist_bray <- phyloseq::distance(physeq, method = "bray")
dist_jaccard <- phyloseq::distance(physeq, method = "jaccard")

cat("  Computed Bray-Curtis dissimilarity\n")
cat("  Computed Jaccard distance\n")

# ============================================================================
# 5. Ordination Analysis
# ============================================================================

cat("\n========================================\n")
cat("Performing Ordination Analysis\n")
cat("========================================\n")

# PCoA with Bray-Curtis
cat("  Computing PCoA (Bray-Curtis)...\n")
pcoa_bray <- ordinate(physeq, method = "PCoA", distance = dist_bray)

# NMDS with Bray-Curtis
cat("  Computing NMDS (Bray-Curtis)...\n")
set.seed(123)
nmds_bray <- ordinate(physeq, method = "NMDS", distance = dist_bray)
cat(sprintf("  NMDS stress: %.4f\n", nmds_bray$stress))

# ============================================================================
# 6. Statistical Testing (PERMANOVA)
# ============================================================================

cat("\n========================================\n")
cat("PERMANOVA Tests\n")
cat("========================================\n")

# Convert to data frame for vegan
sample_df <- data.frame(sample_data(physeq))

# PERMANOVA by year
cat("\nTesting by Year:\n")
permanova_year <- adonis2(dist_bray ~ year, data = sample_df, permutations = 999)
print(permanova_year)

# PERMANOVA by site
cat("\nTesting by Site:\n")
permanova_site <- adonis2(dist_bray ~ site, data = sample_df, permutations = 999)
print(permanova_site)

# PERMANOVA by year and site
cat("\nTesting by Year and Site:\n")
permanova_both <- adonis2(dist_bray ~ year * site, data = sample_df, permutations = 999)
print(permanova_both)

# Save PERMANOVA results
permanova_results <- list(
  by_year = permanova_year,
  by_site = permanova_site,
  by_year_and_site = permanova_both
)
saveRDS(permanova_results, file.path(output_dir, "permanova_results.rds"))

# ============================================================================
# 7. Visualize Beta Diversity
# ============================================================================

cat("\n========================================\n")
cat("Generating Beta Diversity Plots\n")
cat("========================================\n")

# PCoA plot by year
p3 <- plot_ordination(physeq, pcoa_bray, color = "year", shape = "year") +
  geom_point(size = 4) +
  stat_ellipse(aes(group = year), linetype = 2) +
  labs(title = "PCoA (Bray-Curtis) - By Year",
       color = "Year", shape = "Year") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(figure_dir, "pcoa_bray_by_year.pdf"), p3, width = 8, height = 6)
ggsave(file.path(figure_dir, "pcoa_bray_by_year.png"), p3, width = 8, height = 6, dpi = 300)
cat("  Saved:", file.path(figure_dir, "pcoa_bray_by_year.pdf"), "\n")

# PCoA plot by site
p4 <- plot_ordination(physeq, pcoa_bray, color = "site", shape = "site") +
  geom_point(size = 4) +
  stat_ellipse(aes(group = site), linetype = 2) +
  labs(title = "PCoA (Bray-Curtis) - By Site",
       color = "Site", shape = "Site") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(figure_dir, "pcoa_bray_by_site.pdf"), p4, width = 10, height = 6)
ggsave(file.path(figure_dir, "pcoa_bray_by_site.png"), p4, width = 10, height = 6, dpi = 300)
cat("  Saved:", file.path(figure_dir, "pcoa_bray_by_site.pdf"), "\n")

# NMDS plot by year
p5 <- plot_ordination(physeq, nmds_bray, color = "year", shape = "year") +
  geom_point(size = 4) +
  stat_ellipse(aes(group = year), linetype = 2) +
  labs(title = sprintf("NMDS (Bray-Curtis) - By Year (Stress: %.3f)", nmds_bray$stress),
       color = "Year", shape = "Year") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(figure_dir, "nmds_bray_by_year.pdf"), p5, width = 8, height = 6)
ggsave(file.path(figure_dir, "nmds_bray_by_year.png"), p5, width = 8, height = 6, dpi = 300)
cat("  Saved:", file.path(figure_dir, "nmds_bray_by_year.pdf"), "\n")

# NMDS plot by site
p6 <- plot_ordination(physeq, nmds_bray, color = "site", shape = "site") +
  geom_point(size = 4) +
  stat_ellipse(aes(group = site), linetype = 2) +
  labs(title = sprintf("NMDS (Bray-Curtis) - By Site (Stress: %.3f)", nmds_bray$stress),
       color = "Site", shape = "Site") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave(file.path(figure_dir, "nmds_bray_by_site.pdf"), p6, width = 10, height = 6)
ggsave(file.path(figure_dir, "nmds_bray_by_site.png"), p6, width = 10, height = 6, dpi = 300)
cat("  Saved:", file.path(figure_dir, "nmds_bray_by_site.pdf"), "\n")

# ============================================================================
# 8. Save R objects for further analysis
# ============================================================================

cat("\n========================================\n")
cat("Saving R Objects\n")
cat("========================================\n")

saveRDS(physeq, file.path(output_dir, "phyloseq_object.rds"))
cat("  Saved phyloseq object\n")

saveRDS(list(bray = dist_bray, jaccard = dist_jaccard),
        file.path(output_dir, "distance_matrices.rds"))
cat("  Saved distance matrices\n")

saveRDS(list(pcoa_bray = pcoa_bray, nmds_bray = nmds_bray),
        file.path(output_dir, "ordination_results.rds"))
cat("  Saved ordination results\n")

# ============================================================================
# Summary
# ============================================================================

cat("\n========================================\n")
cat("Diversity Analysis Complete!\n")
cat("========================================\n")
cat("Results saved in:", output_dir, "\n")
cat("Figures saved in:", figure_dir, "\n")
cat("\nKey findings:\n")
cat(sprintf("  - Total samples analyzed: %d\n", nsamples(physeq)))
cat(sprintf("  - Total taxa detected: %d\n", ntaxa(physeq)))
cat(sprintf("  - Mean Shannon diversity: %.2f\n", mean(alpha_div$Shannon)))
cat(sprintf("  - NMDS stress: %.3f\n", nmds_bray$stress))
cat("\nNext step: Explore results in notebooks/03_diversity_visualization.ipynb\n")
