Below are key code snippets used in generating the figures presented in our manuscript. Some code is required to be written by the reader to manage the data wrangling, depending on the format of their own dataset.

# Figure 4&5

## Targeted Locus Methylation & Functional Validation
**(Applies to Figures 4d, 4e, 4i, 5a & Supplemental Figures 4h, 4i)**

In the final phase of the study, we validated the functional capability of CRISPR-DiR to induce targeted demethylation at specific Mesa boundaries (e.g., the *p16* locus). To visualize the locus-specific demethylation kinetics, we generated targeted amplicon/sequencing heatmaps. 

### 1. Targeted Methylation Heatmaps (R & pheatmap)
The localized methylation frequencies for the targeted CpGs were compiled into numeric matrices. We utilized `pheatmap` to generate the raw spatial gradients. 

Crucially, these plots were generated without clustering (`cluster_rows = FALSE`, `cluster_cols = FALSE`) to preserve the exact physical sequence of the CpGs and the temporal/spatial order of the experimental conditions.

```R
library(tidyverse)
library(pheatmap)
library(RColorBrewer)

# [Data Loading Abstracted]
# The discrete methylation percentages for the targeted amplicons (e.g., p16 locus) 
# are loaded as a numeric matrix. Rows represent experimental conditions/timepoints, 
# and columns represent individual CpG positions.
heatmap_data <- load_targeted_methylation_matrix("dir_tet_methylation_target.txt")

# Define the conserved high-contrast palette used throughout the manuscript
# Deep Blue (Hypomethylated) -> Yellow/Orange -> Dark Red (Hypermethylated)
methylation_colors <- colorRampPalette(c("#173F5F", "#ffcc80", "#b83a25"))

# Output directly as a Scalable Vector Graphic (SVG) for downstream layout assembly
svg(filename = "Targeted_Methylation_Kinetics.svg", width = 13, height = 4)

pheatmap(
  mat = heatmap_data, 
  color = methylation_colors(100), 
  
  # Lock rows and columns to preserve physical and temporal orientation
  cluster_rows = FALSE, 
  cluster_cols = FALSE, 
  
  # Aesthetic formatting
  angle_col = 0, 
  border_color = "gray30"
)

dev.off()
```

## 2. Functional Assays & Plotting (GraphPad Prism)

For downstream functional validations associated with these targeted demethylation events—including qRT-PCR relative expression, in vivo tumor volume growth curves, and cellular proliferation assays—statistical analyses and primary visualizations were performed utilizing GraphPad Prism.

## 3. Final Manuscript Assembly (Adobe Illustrator & InDesign)

Reproducibility Note regarding Figure Aesthetics: To achieve the final, publication-quality layouts presented in the manuscript, the raw .svg files generated from R (ggplot2, pheatmap, ComplexHeatmap, UpSetR, circlize) and the vector graphics exported from GraphPad Prism were imported into Adobe Illustrator and Adobe InDesign.

Illustrator was strictly used for:
- Alignment of multi-panel grids.
- Standardization of font faces (e.g., Arial/Helvetica) and text sizing.
- Overlaying architectural schematics (e.g., the guide-RNA positioning tracks, CRISPR-dCas9 illustrations, and gene models).

The finalized, multi-panel composite figures were subsequently compiled and formatted for publisher submission utilizing Adobe InDesign.