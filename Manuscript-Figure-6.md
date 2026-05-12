## Figure 6: High-Resolution Chromatin Conformation Topology (4C-Seq)

To evaluate whether focal demethylation at Mesa boundaries alters the 3D chromatin architecture and establishes long-range regulatory loops, we performed Circular Chromosome Conformation Capture (4C-Seq). This analysis visualizes the dynamic physical interactions between the Mesa viewpoint (e.g., the *p16/CDKN2A* locus) and distal regulatory elements across the targeted domain.

### 1. Data Structuring and Interaction Filtering
Raw 4C-Seq libraries (utilizing primary and secondary restriction enzymes such as DpnII and Csp6I) were aligned and processed to identify valid viewpoint-interaction fragments. The resulting interaction frequencies and statistical scores (e.g., Fold-Change over background) were structured into standard BEDPE (Browser Extensible Data Paired-End) format.

To ensure visual clarity and statistical rigor, interactions were filtered to retain only high-confidence structural loops prior to plotting.

```R
library(tidyverse)
library(Sushi)
library(RColorBrewer)

# Load the BEDPE formatted 4C-Seq interactions
# The 'score' column represents the statistical confidence/Fold-Change of the loop
loaded_bedpe <- read_delim("08_bedpe_dpnii_d1d3_frag_homerFC.bed", 
                           "\\t", escape_double = FALSE, trim_ws = TRUE)

# Filter for high-confidence structural interactions (Score/FC > 2)
loaded_bedpe <- loaded_bedpe[loaded_bedpe$score > 2, ]

# Define the precise locus coordinates for the Mesa viewpoint
chrom <- "chr9"
chrom_start <- 21673164
chrom_end <- 22275163
```

### 2. Topological Looping Visualization (Sushi)

We utilized the Sushi package to generate publication-quality vector visualizations of the chromatin loops. To intuitively convey interaction strength, the physical height, line width (lwdby), and color gradient (colorby) of the interaction arcs are all dynamically scaled to the underlying statistical score.

```R
# Define a custom high-contrast looping palette (Deep Cyan to Ruby Red)
loop_palette <- colorRampPalette(c("#0091ad", "#2e6f95", "#5c4d7d", "#892b64", "#b7094c"))

# Generate Publication Vector Graphic
svg(filename="Figure6_chr9_viewpoint_bedpe_dpnii_topology.svg", width = 11, height = 3, pointsize = 12)

# Plot the 3D interaction arcs
plotBedpe(
  bedpedata = loaded_bedpe, 
  chrom = chrom,
  chromstart = chrom_start,
  chromend = chrom_end,
  plottype = "loops",
  
  # Log-scale heights to prevent massive loop artifacts from dominating the view
  heights = log(loaded_bedpe$score + 1), 
  
  # Scale line width and color intensity by interaction score
  lwdby = loaded_bedpe$score,
  colorby = loaded_bedpe$score,
  colorbycol = loop_palette,
  
  # Orient arcs downward to sit cleanly beneath complementary genomic/epigenetic tracks
  flip = TRUE 
)

# Add polished genomic axis
labelgenome(
  chrom = chrom, 
  chromstart = chrom_start,
  chromend = chrom_end,
  n = 4,
  scale = "Kb"
)

# Add quantitative interaction axis
axis(side = "left", las = 2, tcl = 0.2)
mtext("Log(Interaction Score)", side = "left", line = 1.75, cex = 0.75, font = 2)

# Add legend for interaction scores
addlegend(
  legend = c("Low", "", "", "", "High Interaction"),
  palette = loop_palette,
  title = "HOMER Fold-Change",
  side = "left", 
  bottominset = 0.4, topinset = 0, xoffset = -0.05, 
  labelside = "left", width = 0.025, title.offset = 0.045
)

dev.off()
```
