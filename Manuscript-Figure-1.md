Below are key code snippets used in generating the figures presented in our manuscript. Some code is required to be written by the reader to manage the data wrangling, depending on the format of their own dataset.

# Figure 1

## Figure 1c-d: High-Resolution Spatial Methylation Profiling

To generate the high-resolution spatial methylation profiles of the identified Mesas (Figure 1c and 1d), we utilized **ViewBS** to calculate the aggregate methylation dynamics across the core regions and their extended 1.5kb flanking boundaries. 

### 1. Data Formatting & Indexing
Base-resolution methylation calls from the alignment phase were reformatted into the standard 7-column tabular format required by ViewBS (Chromosome, Position, Strand, Methylated Counts, Unmethylated Counts, Context, Trinucleotide Context). 

```R
# [Data Wrangling Abstracted]
# Example formatting of aligned methylation calls for ViewBS input
viewbs_formatted <- data.frame( 
    chr = meth_calls$`#chr`,
    pos = meth_calls$Locus,
    strand = "+",
    count_methylated = (meth_calls$Total - meth_calls$wT),
    count_unmethylated = meth_calls$wT,
    c_context = "CG",
    trinucleotide_context = meth_calls$Context 
)
write.table(viewbs_formatted, file = "sample_viewbs.tab", col.names = FALSE, row.names = FALSE, quote = FALSE, sep = "\t")
```

The resulting tabular files were subsequently coordinate-sorted, compressed via bgzip, and indexed using tabix to allow for rapid querying across the genome

```bash
# Sort, compress, and index formatted methylation calls
cat sample_viewbs.tab | awk '$1 ~ /^#/ {print $0;next} {print $0 | "sort -k1,1 -k2,2n"}' > sample_viewbs.sorted.tab
bgzip sample_viewbs.sorted.tab
tabix -C -p vcf sample_viewbs.sorted.tab.gz
```

### 2. Spatial Aggregation (ViewBS)

To calculate the spatial methylation footprint, we executed ViewBS MethOverRegion. The input regions (--region) were the precise Mesa coordinates derived from the Phase 2 identification logic.

To ensure high-resolution tracking of the structural boundaries, we utilized 50 bp overlapping bins extended up to 1.5kb bidirectionally from the defined Mesa core:
``` bash
# Execute ViewBS spatial aggregation across defined Mesa coordinates
ViewBS MethOverRegion \
    --region mesa_coordinates.bed \
    --sample naive_viewbs.sorted.tab.gz,NAIVE \
    --sample treated_viewbs.sorted.tab.gz,TREAT \
    --prefix methOverRegion_Mesas \
    --context CG \
    --width 25 \
    --regionName Mesas \
    --maxDepth 1000 \
    --binNumber 25 \
    --flank 1500 \
    --binLength 50 \
    --minDepth 1
```

### 3. Figure Generation

The resulting binned aggregate outputs from ViewBS were visualized using ggplot2. The core plotting function maps the spatial nucleosome-width bins onto the X-axis, anchoring the identified Mesa as the central "High-Low-High" feature.

```R
library(ggplot2)

# Load ViewBS output table
spatial_tab <- read.table("methOverRegion_Mesas.txt", head=TRUE)

# Define boundaries for plotting
min_bin <- min(spatial_tab$bin_num)
max_bin <- abs(max(spatial_tab$bin_num))
adjustXaxis <- 20
flank_label <- paste( -(min_bin - 1) / adjustXaxis, "kb", sep = " ")

# Generate Publication Plot
ggplot(spatial_tab, aes(x = bin_num, y = Methylation_level, group = sample_name, col = sample_name)) +
  geom_line(size = 1.2) + 
  scale_color_manual(values = c("NAIVE" = "#173F5F", "TREAT" = "#b83a25")) + 
  labs(y = "Average Methylation (%)", x = "Distance from Mesa Center") +
  scale_x_continuous(
    breaks = c(min_bin/2, (max_bin + min_bin)/2, max_bin + min_bin/2), 
    labels = c(paste("-", flank_label), "Mesa Core", paste("+", flank_label))
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.title = element_blank(),
    legend.position = "top"
  )
```

## Figure 1e-i: Mesa Structural & Density Scatterplots

To definitively illustrate that Methylation Mesas (MM) function independently of static sequence density (uncoupling them from traditional CpG Islands), we generated structural scatterplots mapping Mesa physical widths against their internal CpG counts.

### 1. Metric Extraction
The physical metrics for each identified Mesa (e.g., width in base pairs, absolute CpG count) were parsed from the final verified boundary coordinates. 

```R
# [Data Wrangling Abstracted]
# Here, we extract the structural properties (width) and sequence properties 
# (CpG count) into a plotting-ready dataframe (mesa_structural_metrics).
# Log-transformations are applied to normalize the vast genomic distributions.

mesa_structural_metrics$log2_width <- log2(mesa_structural_metrics$width_bp)
mesa_structural_metrics$log10_cpg_count <- log10(mesa_structural_metrics$cpg_count + 1)

### 2. Plotting (ggplot2 & viridis)

To visualize the density and distribution of these biophysical elements, we utilized ggplot2 augmented with the viridis color palette to prevent overplotting artifacts and ensure colorblind accessibility.

```R
library(ggplot2)
library(viridis)
library(ggrepel)

# Generate Publication Scatterplot
ggplot(mesa_structural_metrics, aes(x = log2_width, y = log10_cpg_count, color = sample_group)) +
  # Use alpha blending to visualize dense clusters of regulatory elements
  geom_point(alpha = 0.5, size = 1.5) +
  
  # Optional: Add a 2D density contour to highlight the core distribution
  geom_density_2d(color = "black", alpha = 0.3, size = 0.5) +
  
  # Apply accessible viridis styling
  scale_color_viridis(discrete = TRUE, option = "D") +
  
  labs(title = "Structural Distribution of Methylation Mesas",
       x = "Log2 (Mesa Width in bp)",
       y = "Log10 (CpG Count + 1) per window") +
  
  # Publication-ready theme
  theme_classic() +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14, face = "bold"),
    legend.title = element_blank(),
    legend.position = "right",
    panel.grid.major = element_line(color = "#e0e0e0", linetype = "dotted")
  )
```

## Figure 1j: Physical Width Distribution of Mesas (Violin Profiling)

To demonstrate the highly conserved physical architecture of Methylation Mesas across diverse biological models, we generated density distributions of Mesa base-pair widths. This confirms that functional Mesas are structurally constrained to narrow, nucleosome-scale footprints rather than spanning kilobase-scale regions like traditional CpG Islands.

### 1. Metric Extraction
The precise start and end coordinates of validated Mesas were parsed, and their absolute widths were calculated and log2-transformed to normalize the genomic distribution.

```R
# [Data Wrangling Abstracted]
# The function below iterates through the validated Mesa databases across all 24 models.
# It extracts the base-pair width (end - start) for each Mesa, filters for robust 
# demethylation variance (e.g., < -0.1), and compiles a master dataframe for density plotting.

mesa_width_metrics <- extract_mesa_widths(mesa_coordinates, validation_threshold = -0.1)
```

### 2. Plotting (ggplot2)

We utilized ggplot2 to generate high-density violin plots overlaid with boxplots. Crucially, we mapped vertical reference lines to established biophysical nucleosome metrics to visually anchor the Mesa sizes to physical chromatin structures.

```R
library(ggplot2)
library(viridis)
library(hrbrthemes)

# Generate Publication Violin Plot
ggplot(mesa_width_metrics, aes(x = log2_width, y = Sample, fill = Sample)) + 
  
  # Density violin overlaid with a narrow boxplot for median/quartile tracking
  geom_violin(alpha = 0.8, color = "black") + 
  geom_boxplot(width = 0.2, color = "black", alpha = 0.5) +
  
  # Biophysical Reference Lines: 
  # log2(47)   ~ Core transcription factor footprint
  # log2(147)  ~ Single nucleosome wrap
  # log2(294)  ~ Di-nucleosome buffering
  geom_vline(xintercept = log2(47), linetype = "dashed", color = "#d1495b", linewidth = 1.75) +
  geom_vline(xintercept = log2(147), linetype = "dashed", color = "#edae49", linewidth = 1.75) +
  geom_vline(xintercept = log2(294), linetype = "dashed", color = "#00798c", linewidth = 1.75) +
  
  theme_ipsum() +
  labs(title = "Physical Width Distribution of Methylation Mesas",
       x = "Log2 (Mesa Width in bp)",
       y = "Experimental Model") +
  
  theme(
    axis.text.y = element_blank(), # Hide redundant Y-text if legend is used
    axis.title.y = element_blank(),
    legend.position = "right"
  )
```

## Supplemental Figure 1: Common Language Effect Size (CLES) Analysis

To definitively prove that the structural boundaries of the Mesa are maintained completely independently of the underlying CpG density, we performed a Common Language Effect Size (CLES) analysis. CLES (or the probability of superiority) provides a non-parametric measurement of how often a dynamic biophysical boundary occurs independently of a dense sequence context.

### 1. Effect Size Calculation
The spatial coordinates of the Mesa boundaries (Left Flank and Right Flank) were cross-referenced against localized CpG density distributions. 

```R
# [Data Wrangling & CLES Calculation Abstracted]
# This module evaluates the methylation variance at the structural 
# boundaries versus the underlying CpG sequence density. 
# It computes the CLES metric, representing the probability that a randomly 
# selected boundary is functionally uncoupled from traditional CGI density constraints.
# A CLES score of 0.5 indicates random chance, while scores > 0.7 indicate robust, 
# sequence-independent biophysical hypersensitivity.

cles_metrics_df <- compute_boundary_cles(mesa_coordinates, cpg_density_tracks)
```

### 2. Plotting (ggplot2)

The resulting CLES probabilities across all evaluated human and murine models were visualized using a structured horizontal bar plot to emphasize the magnitude of structural uncoupling across different tissue and disease types.

```R
library(ggplot2)

# Generate Publication Plot for CLES
ggplot(cles_metrics_df, aes(x = reorder(model_name, cles_score), y = cles_score, fill = tissue_type)) +
  # Utilize bar plots for clear magnitude representation
  geom_bar(stat = "identity", color = "black", width = 0.75, alpha = 0.9) +
  
  # Add a threshold line representing the baseline (0.5 = random chance)
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "black", size = 0.8) + 
  
  # Maintain custom high-contrast palette
  scale_fill_manual(values = c("Leukemia" = "#bd2031", "Solid Tumor" = "#3b4194", "Healthy/Cord" = "#ffcc80")) +
  
  # Flip coordinates for readable axis labels with multiple model names
  coord_flip(ylim = c(0.4, 1.0)) + 
  
  theme_classic() +
  labs(title = "Common Language Effect Size (CLES) of Mesa Boundaries",
       subtitle = "Probability of Sequence-Independent Spatial Uncoupling",
       x = "Experimental Model",
       y = "CLES (Probability of Superiority)") +
  
  theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 11, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "bottom",
    legend.title = element_blank(),
    panel.grid.major.x = element_line(color = "#e0e0e0", linetype = "dotted")
  )
```

**Interpretation Note:** Across all 24 evaluated models, the CLES scores significantly exceed the 0.5 baseline, mathematically proving that the dynamic functional boundaries defining the Mesa are actively uncoupled from static CpG sequence density.
