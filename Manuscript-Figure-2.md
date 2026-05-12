Below are key code snippets used in generating the figures presented in our manuscript. Some code is required to be written by the reader to manage the data wrangling, depending on the format of their own dataset.

# Figure 2

## Figure 2a: Genomic Compartment Localization (Proportional Distribution)

To establish the primary genomic distribution of Methylation Mesas (MM), we quantified their absolute localization across canonical genomic compartments. To accurately compare this across diverse disease models and treatments, the data was visualized as a 100% stacked proportional bar graph.

### 1. Annotation Resolution
Mesa coordinates were cross-referenced against standard genomic features, resolving complex hierarchical overlaps into distinct functional "Groups" or destinations.

```R
# [Data Wrangling Abstracted]
# Because a single Mesa can span multiple genomic features, our proprietary module 
# resolves overlapping annotations using a strict biological hierarchy.
# The output maps each Mesa to a specific functional destination (e.g., Group 1, Group 2).
# The matrix is subsequently transformed into a 'long' format (via tidyverse::gather) 
# to calculate relative percentages per experimental sample.

global_groups_percents_mutated <- calculate_proportional_destinations(mesa_coordinates, genomic_annotations)
```

### 2. Plotting (ggplot2)

The resulting distribution was visualized using a position = "fill" bar graph to immediately highlight the relative compartment enrichment across all 24 evaluated models, regardless of the absolute number of Mesas identified in each sample.

```R
library(ggplot2)
library(scales)

# Generate Publication Proportional Bar Graph
ggplot(global_groups_percents_mutated, aes(x = sample, y = percentage, fill = destination)) + 
  
  # Utilize position="fill" to create a 100% stacked bar chart
  geom_bar(position = "fill", stat = "identity") +
  
  # Format Y-axis directly as percentages
  scale_y_continuous(labels = scales::percent_format()) +
  
  # Custom transparent color mapping for designated genomic compartments
  scale_fill_manual(name = "Genomic Compartment", 
                    labels = c("Group 1", "Group 2", "Group 3"), 
                    values = c("#fb8072", "#b3de69", "#8dd3c7")) +
  
  theme_classic() + 
  labs(title = "Proportional Mesa Localization by Genomic Compartment") +
  
  theme(
    axis.text.x = element_text(angle = 35, face = "bold", size = 10, hjust = 1),
    axis.title.x = element_blank(), 
    axis.title.y = element_blank(),
    legend.position = "bottom"
  )
```

## Figure 2b: Genomic Compartment Enrichment

The normalized percentage of Mesa per compartment were plotted using Graphpad Prism.

## Figure 2c: Spatial Topological Profiling and TSS-Core Depletion

To visualize the continuous spatial distribution of Methylation Mesas (MM) across functional gene bodies and contrast them with canonical CpG Islands (CGIs), we mapped element frequencies across generalized gene models. This analysis visually and statistically confirms that Mesas are topologically depleted at the exact Transcription Start Site (TSS), distinguishing them from traditional promoter elements.

### 1. Topological Matrix Generation
Validated Mesa coordinates and reference CGIs were mapped across scaled genomic regions (upstream, gene body, downstream) utilizing 50 bp overlapping bins.

```R
# [Data Wrangling Abstracted]
# The proprietary spatial mapping module standardizes all gene bodies to a uniform 
# length (e.g., 150 bins) and maps flanking regions (-5kb to +5kb) relative to the TSS/TTS.
# The output is a high-resolution frequency matrix (Rows = Genes, Columns = Spatial Bins)
# representing the localization probability of Mesas vs. CGIs.

spatial_frequency_matrices <- generate_scaled_gene_profiles(mesa_coordinates, cgi_reference)
```

### 2. Continuous Profile Plotting (ggplot2 & Loess Smoothing)

We utilized ggplot2 to generate the continuous spatial distribution curves. To account for local coordinate noise and highlight the overarching topological trends, we applied local polynomial regression fitting (loess).

```R
library(ggplot2)
library(reshape)

# [Data Reshaping Abstracted - Matrix to Long Format]

# Generate Publication Spatial Profile Plot
ggplot(data = combined_averages_long, aes(x = Position, y = log2(MSS_Value * 100), group = Sample)) +
  
  # Apply Loess smoothing to reveal overarching topological distribution
  geom_line(stat = "smooth", method = "loess", span = 0.1, aes(color = Sample), size = 1.2, alpha = 0.9) +
  
  # Custom high-contrast palette distinguishing CGIs (Red) from Mesa models (Blues/Greays)
  scale_color_manual(values = c("CGI" = "#bc4749", "Mesa_Leukemia" = "#0466c8", "Mesa_Solid" = "#5c677d")) +
  
  # Annotate the TSS and TTS (Transcription Termination Site)
  geom_vline(xintercept = c(100, 250), linetype = "dashed", color = "black", size = 0.8) +
  
  theme_classic() +
  labs(title = "Spatial Topological Profiling: Mesas vs CGIs",
       x = "Scaled Genomic Position (-5kb -> TSS -> Gene Body -> TTS -> +5kb)",
       y = "Log2 (Relative Frequency %)") +
  
  theme(
    axis.text.x = element_blank(), # Handled by custom axis labels in post-processing
    axis.ticks.x = element_blank(),
    legend.position = "right",
    legend.title = element_blank()
  )
```

### 3. Statistical Validation of TSS Depletion (Chi-Square)

To mathematically prove the visual observation that Mesas are actively depleted at the exact TSS relative to CGIs, we partitioned the data into a "TSS Core Zone" (-1kb to +1kb) and a "Proximal Gene Body Zone" (+1kb to +2.5kb) and calculated the comparative topological burden.

```R
# [Regional Burden Extraction Abstracted]
# The signal percentages across the targeted bins are aggregated to calculate 
# the relative topological burden within the zoomed 2.5kb window.

# Statistical Validation: Chi-Square Goodness-of-Fit
# Compares the observed Mesa topological distribution against the expected CGI baseline
chisq_result <- chisq.test(
  x = c(observed_mesa_tss_core_counts, observed_mesa_distal_counts), 
  p = c(expected_cgi_tss_core_prob, expected_cgi_distal_prob)
)

# Plotting the Regional Burden
ggplot(df_zoomed_long, aes(x = Sample, y = Percentage, fill = Zone)) +
  geom_bar(stat = "identity", width = 0.75, color = "black", alpha = 0.9) +
  
  # Annotate exact burdens for visual clarity
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), 
            position = position_stack(vjust = 0.5), 
            size = 4, fontface = "bold", color = "white") +
  
  scale_fill_manual(values = c("Distal_Percent" = "#3b4194", "TSS_Core_Percent" = "#bd2031"),
                    labels = c("Proximal Gene Body (+1 to +2.5kb)", "TSS Core (-1 to +1kb)")) +
  
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
  theme_classic() +
  labs(title = "Topological Burden: TSS Core vs Proximal Gene Body",
       subtitle = paste("Chi-Square p-value =", signif(chisq_result$p.value, 3)),
       y = "Signal Distribution (%)", 
       x = "Experimental Model")
```

## Figure 2d-f: DNA Methylation and Gene Expression Correlation

To evaluate the functional consequence of Mesa demethylation, we integrated our WGBS data with matched RNA-Seq expression profiles. This analysis mathematically correlates targeted $\Delta$-Methylation at specific genomic features (Mesas vs. Canonical Promoters) with corresponding transcriptional upregulation (Log2 Fold-Change).

### 1. Multi-Omic Data Integration & Statistical Testing
Base-resolution methylation variance was mapped directly to the corresponding gene expression matrices. 

```R
# [Data Wrangling & Statistical Parsing Abstracted]
# This module parses normalized RNA-Seq counts (TMM/FPKM strings) and 
# dynamically merges them with the targeted DMR bedgraphs.
# Non-parametric Wilcoxon rank-sum tests and Spearman correlation coefficients 
# (with Fisher's Z transformation) are calculated internally to identify statistically 
# significant functional uncoupling. 

# The output is a highly filtered dataframe containing locus-specific methylation 
# variance (delta_methylation) and linked expression changes (log2fc) for the 
# identified Mesa compartments (e.g., Upstream/5'UTR sets).
integrated_expression_df <- correlate_meth_expression(mesa_coordinates, rna_seq_matrices)
```

### 2. Plotting (Custom Pirate Plots & ggpubr)

To visualize the density, median variance, and raw data spread simultaneously, we designed custom "pirate plots" combining violins, narrow boxplots, and alpha-blended jitter points. The individual feature plots were then compiled into a publication-ready multi-panel grid using ggpubr.

```R
library(tidyverse)
library(ggpubr)
library(ggsignif)

# Helper function to generate custom Pirate Plots for visualization
create_custom_pirate_plot <- function(data, y_variable, y_label, title) {
  ggplot(data, aes(x = genomic_feature, y = .data[[y_variable]], fill = genomic_feature)) +
    
    # 1. Base Density (Violin)
    geom_violin(alpha = 0.4, color = NA, trim = FALSE) +
    
    # 2. Raw Data Spread (Jitter)
    geom_jitter(width = 0.15, alpha = 0.3, size = 1, color = "#2c3e50") +
    
    # 3. Summary Statistics (Narrow Boxplot)
    geom_boxplot(width = 0.2, color = "black", alpha = 0.7, outlier.shape = NA) +
    
    # Calculate and display non-parametric significance (Wilcoxon)
    geom_signif(comparisons = list(c("Mesa", "Canonical_Promoter")), 
                test = "wilcox.test", map_signif_level = TRUE, textsize = 5) +
    
    scale_fill_manual(values = c("Mesa" = "#bd2031", "Canonical_Promoter" = "#3b4194")) +
    theme_classic() +
    labs(title = title, x = NULL, y = y_label) +
    theme(legend.position = "none", axis.text.x = element_text(size = 12, face = "bold"))
}

# Generate individual components for the Upstream/5'UTR set
plot_meth_variance <- create_custom_pirate_plot(
  integrated_expression_df, 
  y_variable = "delta_methylation", 
  y_label = "Δ-Methylation (%)", 
  title = "Methylation Variance (Upstream Set)"
)

plot_expr_change <- create_custom_pirate_plot(
  integrated_expression_df, 
  y_variable = "log2fc", 
  y_label = "Expression Change (Log2FC)", 
  title = "Transcriptional Activation (Upstream Set)"
)

# Arrange plots into a multi-panel publication grid
combined_meth_expr_grid <- ggarrange(
  plot_expr_change, plot_meth_variance,
  ncol = 2, nrow = 1,
  labels = c("D", "E"),
  widths = c(1, 1),
  align = "h"
)

# Save high-resolution output
ggsave("Figure2_Meth_Expr_Correlation.pdf", combined_meth_expr_grid, width = 12, height = 6, dpi = 300)
```

## Supplemental Figure 2b-c: Global Topological Heatmap and Comprehensive Burden Analysis

To establish that the spatial topology of Methylation Mesas (specifically their depletion at the Transcription Start Site) is a highly conserved, genome-wide architectural rule, we extended the spatial frequency analysis across all evaluated biological models. 

### 1. Global Spatial Profile Heatmap (Supp Fig 2b)
The continuous spatial distributions (-5kb to +5kb relative to the TSS) for all 24 models and the canonical CpG Island (CGI) baseline were concatenated into a master frequency matrix. 

```R
# [Data Wrangling Abstracted]
# The function below parses the individual spatial frequency arrays for all samples, 
# normalizes the signal intensities, and formats them into a comprehensive numeric 
# matrix (Rows = Sample Models, Columns = Genomic Position Bins).

global_spatial_matrix <- compile_global_spatial_profiles(spatial_frequency_files)
```

To visualize the universal shift in localization, we utilized pheatmap. Crucially, the columns representing genomic position were strictly anchored to prevent clustering, preserving the physical upstream-to-downstream genomic architecture.

```R
library(pheatmap)
library(viridis)

# Generate Publication Spatial Heatmap
pheatmap(
  mat = global_spatial_matrix,
  color = viridis(100, option = "magma"), # High contrast for topological signal density
  
  # Lock column order to preserve -5kb to +5kb physical orientation
  cluster_cols = FALSE, 
  
  # Allow row clustering to group models by their topological similarity
  cluster_rows = TRUE, 
  
  border_color = NA,
  show_colnames = FALSE, # X-axis conceptually represents -5kb -> TSS -> +5kb
  main = "Universal Spatial Topology: Mesa vs CGI",
  
  filename = "SuppFig2b_Profile_Heatmap.pdf",
  width = 8,
  height = 6
)
```

### 2. Regional Burden (Supp Fig 2c)

To statistically validate the visual shifts seen in the heatmap, we calculated the comparative topological burden (TSS Core vs. Proximal Gene Body) for every model in the study.

```R
# [Regional Burden Extraction & Statistical Testing Abstracted]
# The signal percentages across the specific TSS Core (-1kb to +1kb) and 
# Distal/Proximal Gene Body (+1kb to +2.5kb) bins are aggregated. 
# Chi-Square tests are iteratively executed for each model against the CGI baseline.

comprehensive_burden_df <- calculate_all_regional_burdens(global_spatial_matrix)
```

The resulting regional burdens were visualized using a structured stacked bar chart, allowing for immediate visual contrast between the canonical promoter elements (CGIs) and the Mesa models.

```R
library(ggplot2)

# Generate Publication Stacked Bar Graph for Regional Burden
ggplot(comprehensive_burden_df, aes(x = Sample, y = Percentage, fill = Zone)) +
  geom_bar(stat = "identity", width = 0.75, color = "black", alpha = 0.9) +
  
  # Annotate exact percentages directly on the bars for clarity
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), 
            position = position_stack(vjust = 0.5), 
            size = 3.5, fontface = "bold", color = "black") +
  
  # Contrast Proximal Body (Gray) against TSS Core (Red)
  scale_fill_manual(values = c("Distal_Percent" = "#DCDCDC", "TSS_Core_Percent" = "#D32F2F"),
                    labels = c("Proximal Gene Body (+1 to +2.5kb)", "TSS Core (-1 to +1kb)")) +
  
  # Ensure the Y-axis has sufficient headroom for labels
  scale_y_continuous(limits = c(0, 120), breaks = seq(0, 100, 25)) +
  
  theme_classic() +
  labs(title = "Comprehensive Regional Burden Analysis",
       y = "Signal Distribution in Window (%)", 
       x = "Experimental Model") +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.title = element_text(size = 13, face = "bold"),
    legend.position = "top",
    legend.title = element_blank()
  )
```
