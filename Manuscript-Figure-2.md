Below are key code snippets used in generating the figures presented in our manuscript. Some code is required to be written by the reader to manage the data wrangling, depending on the format of their own dataset.

# Figure 2

## Figure 2a: Genomic Compartment Localization 

To establish the primary genomic distribution of Methylation Mesas (MM), we quantified their absolute localization across canonical genomic compartments (e.g., Promoters, 5'UTRs, Exons, Introns, and Intergenic regions). 

### 1. Annotation Resolution
Mesa coordinates were cross-referenced against the `annotatr` and HOMER genomic features assigned during Phase 2. 

```R
# [Data Wrangling Abstracted]
# Because a single Mesa can span multiple distinct genomic features (e.g., crossing a 
# 5'UTR into an Exon), we resolved these overlaps using a strict 
# biological hierarchy to assign a singular primary compartment to each Mesa.
# The output is a frequency table mapping compartments to their absolute and relative counts.

compartment_frequencies <- calculate_compartment_distribution(mesa_coordinates, genomic_annotations)
```

### 2. Plotting (ggplot2)

The resulting distribution was visualized using a sorted bar graph to immediately highlight the compartments most heavily enriched for Mesa formation.

```R
library(ggplot2)
library(scales)

# Generate Publication Bar Graph
ggplot(compartment_frequencies, aes(x = reorder(Compartment, -Percentage), y = Percentage, fill = Compartment)) +
  
  # Map bar height to absolute percentage, adding a clean border
  geom_bar(stat = "identity", color = "black", width = 0.7, alpha = 0.9) +
  
  # Apply the custom high-contrast palette used across the manuscript
  scale_fill_manual(values = c(
    "5'UTR" = "#bd2031", 
    "Promoter-TSS" = "#3b4194", 
    "Exon" = "#ffcc80", 
    "Intron" = "#7f8c8d", 
    "Intergenic" = "#bdc3c7"
  )) +
  
  # Add exact percentage text labels slightly above each bar for precision
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), vjust = -0.5, size = 4.5, fontface = "bold") +
  
  # Expand Y-axis slightly to ensure top labels are not clipped
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  
  theme_classic() +
  labs(title = "Mesa Localization Across Genomic Compartments",
       x = "Genomic Compartment",
       y = "Percentage of Total Mesas (%)") +
  
  theme(
    # Angle x-axis labels for readability if compartment names are long
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold", color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = "none", # Legend is redundant since x-axis labels the compartments
    panel.grid.major.y = element_line(color = "#e0e0e0", linetype = "dashed")
  )
```

