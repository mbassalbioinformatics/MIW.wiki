Below are key code snippets used in generating the figures presented in our manuscript. Some code is required to be written by the reader to manage the data wrangling, depending on the format of their own dataset.

# Figure 3

## Figure 3a-d: Chromatin State and Histone Enrichment Heatmaps

To determine the underlying epigenetic landscape of Methylation Mesas (MM), we evaluated their intersection with canonical activating and repressing histone modifications (e.g., H3K27ac, H3K4me3, H3K27me3), as well as the structural insulator protein CTCF. This analysis establishes the functional chromatin environment that facilitates sequence-independent gene activation.

### 1. Matrix Generation (ChIP-Seq Intersection)
The spatial boundaries of the validated Mesas were cross-referenced against standardized ChIP-Seq peak datasets across the corresponding cellular models.

```R
# [Data Wrangling & Intersection Abstracted]
# The mapping module evaluates the validated Mesa coordinates
# against localized ChIP-Seq tracks. The intersection frequencies are calculated, 
# normalized, and formatted into a comprehensive numeric matrix 
# (Rows = Histone Marks / CTCF, Columns = Experimental Models).

chromatin_overlap_matrix <- calculate_chromatin_enrichment(mesa_coordinates, chip_seq_tracks)
```

### 2. Plotting (ComplexHeatmap)

We utilized the ComplexHeatmap package to visualize the chromatin enrichment profiles. To maximize readability and transparency, we applied an adaptive text-overlay function (cell_fun) that dynamically prints the exact overlap percentage onto each cell, adjusting the text color (black vs. white) based on the underlying inferno gradient density.

```R
library(ComplexHeatmap)
library(viridis)
library(circlize)

# Define high-contrast adaptive color mapping utilizing the 'inferno' palette
heatmap_palette <- colorRamp2(
  breaks = seq(0, max(chromatin_overlap_matrix, na.rm = TRUE), length.out = 100),
  colors = inferno(100)
)

# Generate Publication Heatmap
Heatmap(
  matrix = chromatin_overlap_matrix,
  name = "Overlap (%)",
  col = heatmap_palette,
  
  # Allow hierarchical clustering of the chromatin marks to group co-occurring modifications
  cluster_rows = TRUE,
  
  # Lock column order to preserve experimental grouping/comparisons
  cluster_columns = FALSE, 
  
  # Aesthetic formatting for publication readability
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 10, fontface = "bold"),
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 10),
  
  # Dynamically overlay the exact numerical overlap percentages onto the heatmap cells
  cell_fun = function(j, i, x, y, width, height, fill) {
    cell_value <- chromatin_overlap_matrix[i, j]
    if (!is.na(cell_value)) {
      # Adapt text color for readability against the dark/light inferno background
      text_color <- ifelse(cell_value > (max(chromatin_overlap_matrix)/2), "black", "white")
      grid.text(sprintf("%.1f", cell_value), x, y, gp = gpar(fontsize = 8, col = text_color))
    }
  },
  
  row_title = "Chromatin Feature (ChIP-Seq)",
  column_title = "Overlap of Methylation Mesas with Histone Marks and CTCF",
  column_title_gp = gpar(fontsize = 12, fontface = "bold")
)
```

## Figure 3e-g: Mesa Conservation and Permutation Analysis

To determine if Methylation Mesas are conserved across different patients, disease models, and treatment dosages, we performed a comprehensive genomic intersection analysis. To ensure that observed overlaps were not simply artifacts of random genomic distribution, we utilized Monte Carlo permutation testing to calculate empirical p-values and Z-scores.

### 1. Genomic Intersection and Permutation Testing
Mesa coordinates were filtered for robust demethylation ($\Delta$-Methylation $\le -10\%$) and converted into `GenomicRanges` objects. We utilized the `regioneR` package to perform rigorous statistical evaluation of the overlaps against a randomized human genome background (hg38).

```R
library(regioneR)
library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg38)

# [Data Loading Abstracted]
# Individual patient Mesa profiles are loaded and filtered 
# (e.g., adl2_mesas, adl3_mesas)

# Evaluate the statistical significance of the overlap using permutation testing
# ntimes = 100 iterations of random genomic shuffling
perm_test_results <- overlapPermTest(
  A = adl2_mesas, 
  B = adl3_mesas, 
  ntimes = 100, 
  genome = "hg38", 
  count.once = TRUE
)

# Extract significance metrics
observed_overlap <- perm_test_results$observed
z_score <- perm_test_results$zscore
p_value <- perm_test_results$pval
```

### 2. Jaccard Index Calculation

To standardize the overlap metric across samples with highly variable absolute Mesa counts, we calculated the Jaccard Index for every pairwise combination.

```R
# Helper function to compute Jaccard Index from parsed combination counts
# Jaccard = Intersection / (Subset A + Subset B - Intersection)

df$Jaccard <- df$Observed_Overlap / (df$Count1 + df$Count2 - df$Observed_Overlap)

# Combine the Jaccard Index and the Z-scores into symmetric matrices 
# for heatmap visualization.
```

### 3. Plotting (pheatmap)

We utilized pheatmap to visualize the conserved Mesa networks. The heatmaps utilize the Jaccard Index to drive the underlying YlOrRd color gradient, while dynamically overlaying the permutation Z-scores as text within the cells to immediately convey statistical confidence.

```R
library(pheatmap)
library(RColorBrewer)

# Define high-contrast sequential palette (Yellow -> Orange -> Red)
heatmap_colors <- colorRampPalette(brewer.pal(n = 9, name = "YlOrRd"))(100)

# Generate Publication Overlap Heatmap
pheatmap(
  mat = pt_data$Jaccard,          # Color mapped to Jaccard similarity
  display_numbers = pt_data$Zscore, # Text overlay displays permutation Z-score
  
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = heatmap_colors,
  
  # Aesthetic formatting
  fontsize_number = 10,
  number_color = "black",
  na_col = "grey90",
  angle_col = 45,
  
  main = "Patient Samples: Mesa Conservation (Jaccard Index & Z-Score)",
  
  filename = "Figure_3_Patient_Samples_Conservation_Heatmap.pdf",
  width = 6, 
  height = 5
)
```

## Supplemental Figure 3a: Multi-Dimensional Intersection Profiling (UpSet Plots)

To visualize complex, multi-set intersections—such as identifying the core subset of Methylation Mesas (MM) conserved across multiple patient samples, cell lines, or distinct experimental dosages—we generated a series of UpSet plots. This approach overcomes the visual limitations of traditional Venn diagrams when comparing more than three datasets, providing a clear, quantitative view of both unique and shared Mesa populations.

### 1. Data Structuring and List Generation
The unique identifiers (e.g., validated genomic coordinates or annotated nearest-genes) for the Mesas identified in each experimental condition were compiled into a named R list. 

```R
# Standardize and compile the validated targets for each dataset
# Example: Comparing Mesa conservation across different dosages or patient cohorts
conserved_mesa_lists <- list(
  "Model_Cohort_A" = cohort_A_mesa_IDs,
  "Model_Cohort_B" = cohort_B_mesa_IDs,
  "Model_Cohort_C" = cohort_C_mesa_IDs,
  "Model_Cohort_D" = cohort_D_mesa_IDs
)
```

### \21. Plotting (UpSetR)

We utilized the UpSetR package to compute the Boolean intersection matrix and generate the visualizations. The fromList function inherently calculates all possible unique and shared intersections without requiring proprietary overlap mapping, ensuring complete academic reproducibility of the plotted frequencies.

```R
library(UpSetR)

# Convert the named list of targets into a binary intersection matrix suitable for UpSetR
upset_matrix <- fromList(conserved_mesa_lists)

# Generate Publication UpSet Plot
upset(
  data = upset_matrix,
  
  # Define the specific sets to include and force their display order
  sets = c("Model_Cohort_A", "Model_Cohort_B", "Model_Cohort_C", "Model_Cohort_D"),
  keep.order = TRUE,
  
  # Sort the vertical intersection bars by absolute frequency (largest overlaps first)
  order.by = "freq",
  decreasing = TRUE,
  
  # Aesthetic and publication formatting
  mainbar.y.label = "Conserved Mesas (Intersection Size)",
  sets.x.label = "Total Mesas per Cohort",
  
  # Point and line aesthetics for the intersection matrix grid
  point.size = 3.5,
  line.size = 1.2,
  matrix.color = "#3b4194", # Match the manuscript's primary dark blue
  main.bar.color = "black",
  
  # Scale text sizes universally for high-resolution vector export
  # Format: c(intersection size title, intersection size tick labels, 
  #           set size title, set size tick labels, set names, numbers above bars)
  text.scale = c(1.5, 1.25, 1.25, 1.25, 1.5, 1.3),
  
  # Enable shading for alternating rows to guide the eye across complex matrices
  shade.color = "#f0f0f0",
  shade.alpha = 0.8
)
```

## Supplemental Figure 3b: Genome-Wide Density Profiling (Circos Plot)

To visualize the macro-scale distribution of Methylation Mesas (MM) across the entire human genome, we utilized circular genomic plotting. This allows for the simultaneous comparison of Mesa density across multiple independent biological models (solid tumors, leukemias) mapped directly against chromosomal ideograms.

### 1. Genomic Ranges Formatting & Density Calculation
Validated Mesa coordinates for representative models were imported and converted into standardized `GenomicRanges` objects. We utilized the native `genomicDensity` function from the `circlize` package to compute the absolute abundance of Mesas across standardized overlapping megabase (Mb) genomic windows.

```R
library(tidyverse)
library(circlize)
library(GenomicRanges)

# Example: Load validated Mesa coordinates for representative models
# Solid Tumor (HCT116), AML (MOLM14), and CML (K562/KG1a)
hct116_data <- readRDS("hct116_mesas_validated.rds")
molm_data <- readRDS("molm14_mesas_validated.rds")
k562_data <- readRDS("k562_kg1a_mesas_validated.rds")

# Function to safely convert coordinate dataframes to GRanges objects
create_mesa_granges <- function(df) {
  GRanges(
    seqnames = Rle(df$chr),
    ranges = IRanges(start = df$start, end = df$end),
    strand = Rle(rep("*", nrow(df)))
  )
}

hct116_gr <- create_mesa_granges(hct116_data)
molm_gr <- create_mesa_granges(molm_data)
k562kg1a_gr <- create_mesa_granges(k562_data)
```

### 2. Plotting the Circular Ideogram

We initialized the human hg38 ideogram and sequentially layered the density tracks. Background grid lines were dynamically calculated based on the maximum density (ymax) of each specific track to ensure quantitative readability.

```R
# Initialize the circular layout with the standard human ideogram (hg38)
circos.clear()
circos.initializeWithIdeogram(plotType = NULL)
circos.genomicIdeogram()

# Add outer genomic axis track
circos.track(track.index = get.current.track.index(), panel.fun = function(x, y) {
  circos.genomicAxis(h = "top") 
})

# Helper function to generate and plot standard density tracks
add_mesa_density_track <- function(mesa_granges, track_color) {
  
  # Calculate density distribution across genomic windows
  gr_density = genomicDensity(mesa_granges)
  ymax = max(gr_density[, 4])
  
  circos.genomicTrackPlotRegion(
    gr_density, 
    ylim = c(0, ymax), 
    track.height = 0.15,
    panel.fun = function(region, value, ...) {
      
      # Add subtle background grid lines (quartiles)
      for(i in 1:3) {
        circos.lines(CELL_META$cell.xlim, rep(ymax/4*i, 2), lty = 2, col = "#AAAAAA")
      }
      
      # Plot the continuous density curve with area shading
      circos.genomicLines(region, value, col = track_color, border = NA, area = TRUE, baseline = 0)
    }
  )
}

# Sequentially build the inner density tracks
# Track 1: Solid Tumor Model (Blue)
add_mesa_density_track(hct116_gr, track_color = "#3288BD")

# Track 2: AML Model (Green)
add_mesa_density_track(molm_gr, track_color = "#89D0A5")

# Track 3: CML/AML Model (Orange)
add_mesa_density_track(k562kg1a_gr, track_color = "#FA9857")

# Reset plotting parameters
circos.clear()
```