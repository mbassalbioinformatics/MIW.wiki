# Phase 2: Mesa Identification Logic

The core of the MIW pipeline is the identification of the structurally distinct "high-low-high" demethylation signature. To support academic reproducibility while maintaining the proprietary algorithms developed for our platform, the foundational data structures, multi-omic annotations, and spatial parameters required to identify a Methylation Mesa (MM) are provided below.

## Pipeline Initialization & Annotation Setup

```R
library( tidyverse )
library( biomaRt )
library( annotatr )
library( GenomicRanges )
library( data.table )
setDTthreads( threads = 0 )
options(scipen = 99999)

# Define the file paths required
defiant_dmr_input <- "<path_to_defiant_output>"
metilene_dmr_input <- "<path_to_metilene_output>"

# Load NAIVE and TREAT bedgraphs
treated_meth_calls <- read_delim( "<path_to_treated>_CpG.meth.DefiantFormat3.sorted.bedgraph", "\t", 
                                  escape_double = FALSE, 
                                  col_names = c("chr", "start", "end", "methylation_percent"), 
                                  trim_ws = TRUE )
naive_meth_calls <- read_delim( "<path_to_naive>_CpG.meth.DefiantFormat3.sorted.bedgraph", "\t", 
                                  escape_double = FALSE, 
                                  col_names = c("chr", "start", "end", "methylation_percent"), 
                                  trim_ws = TRUE )

# Load Metilene DMR data and adjust columns names
metilene_original_output <- read_delim( metilene_dmr_input, 
                                       "\t", escape_double = FALSE, trim_ws = TRUE) %>%
                                as.data.frame()
colnames(metilene_original_output) <- c("chr", "start", "end", "q_value", "mean_diff_TREAT-NAIVE_Met",
                                         "numCpGs", "pMWU", "p2D-KS", "mean_TREAT_Met", "mean_NAIVE_Met")

# Make unique ID column for this dataset as its the reference
metilene_original_output$uniqueID <- paste0( metilene_original_output$chr, ":", metilene_original_output$start, "-", metilene_original_output$end )
metilene_original_output <- metilene_original_output %>% dplyr::select( uniqueID, everything())

# Load Defiant output and rename columns
defiant_original_output <- read.delim( defiant_dmr_input, 
                                      row.names=NULL, quote="") %>%
                            as.data.frame()
colnames(defiant_original_output) <- c("chr", "start", "end", "numCpGs", "nimDiffMethCpGs", 
                                       "mean_diff_TREAT-NAIVE_Def", "mean_NAIVE_Def", "mean_TREAT_Def")

# Standardize differential methylation formats
defiant_original_output$`mean_diff_TREAT-NAIVE_Def` <- defiant_original_output$`mean_diff_TREAT-NAIVE_Def` / 100
defiant_original_output$mean_NAIVE_Def <- str_replace( defiant_original_output$mean_NAIVE_Def, "\\[", "") %>%
                                        str_replace( ., "\\]", "") %>%
                                        as.double()
defiant_original_output$mean_NAIVE_Def <- defiant_original_output$mean_NAIVE_Def / 100
## [Identical standardizations applied for TREAT columns]

# Construct GenomicRanges for overlap mapping
metilene_granges <- GRanges( seqnames = metilene_original_output$chr,
                             ranges = paste0( metilene_original_output$start, "-", metilene_original_output$end),
                             score = metilene_original_output$`mean_diff_TREAT-NAIVE_Met`,
                             uniqueID = metilene_original_output$uniqueID)

defiant_granges <- GRanges( seqnames = defiant_original_output$chr,
                            ranges = paste0( defiant_original_output$start, "-", defiant_original_output$end),
                            score = defiant_original_output$`mean_diff_TREAT-NAIVE_Def`,
                            mean_NAIVE = defiant_original_output$mean_NAIVE_Def,
                            mean_TREAT = defiant_original_output$mean_TREAT_Def)

# Isolate dual-caller consensus regions
overlapping_ranges <- findOverlapPairs( metilene_granges, defiant_granges, type = "any")
overlapping_ranges_subset <- data.frame( uniqueID = overlapping_ranges@first$uniqueID, 
                                         'mean_diff_TREAT-NAIVE_Def' = as.double( overlapping_ranges@second$score ), 
                                         mean_TREAT_Def = as.double( overlapping_ranges@second$mean_TREAT ), 
                                         mean_NAIVE_Def = as.double( overlapping_ranges@second$mean_NAIVE) )

dmr_merged_data <- metilene_original_output

# Execute multi-threaded spatial merging
system.time( dmr_defiant_merge <- mclapply( dmr_merged_data$uniqueID, merge_dmr_ranges, 
                                               overlapping_ranges = overlapping_ranges_subset,
                                               mc.cores = 31) %>% unlist() )

dmr_merged_data$mean_diff_TREAT.NAIVE_Def <- sapply( str_split( dmr_defiant_merge, ";"), "[[", 1)
dmr_merged_data$mean_TREAT_Def <- sapply( str_split( dmr_defiant_merge, ";"), "[[", 2)
dmr_merged_data$mean_NAIVE_Def <- sapply( str_split( dmr_defiant_merge, ";"), "[[", 3)
dmr_merged_data[ dmr_merged_data == "NA" ] <- NA

##################################################################
# HOMER Annotation Pipeline
##################################################################

dmr_merged_data_HOMER <- data.frame( uniqueID = dmr_merged_data$uniqueID,
                                     chr = dmr_merged_data$chr,
                                     start = dmr_merged_data$start,
                                     end = dmr_merged_data$end,
                                     strand = "+")

write.table( dmr_merged_data_HOMER, dmr_regions_toAnnotate_filename, col.names = FALSE, row.names = FALSE, sep = "\t", quote = FALSE)

# Run HOMER genomic annotation
homer_annotate_command <- paste0( "<path_to_homer>/annotatePeaks.pl ", dmr_regions_toAnnotate_filename, 
                                  " hg38 -annStats ", dmr_regions_annotated_stats_filename, 
                                  " > ", dmr_regions_annotated_filename )
system( homer_annotate_command )

dmr_regions_annotated <- read_delim( dmr_regions_annotated_filename, 
                                     "\t", escape_double = FALSE, col_types = cols(Strand = col_skip(), Chr = col_skip(), 
                                                                                   Start = col_skip(), End = col_skip(),
                                                                                   `Peak Score` = col_skip(), `Focus Ratio/Region Size` = col_skip(), 
                                                                                   `Entrez ID` = col_skip(), `Nearest Unigene` = col_skip()), 
                                    trim_ws = TRUE)

colnames( dmr_regions_annotated ) <- c("PeakID", "Annotation", "Detailed_Annotation", "Distance_to_TSS",
                                       "Nearest_Promoter_ID", "Nearest_Refseq", "Nearest_Ensembl", "Gene_name",
                                       "Gene_alias", "Description", "Gene_Type")

# Map HOMER annotations back to coordinate IDs
system.time( dmr_annot_merge <- mclapply( dmr_merged_data$uniqueID, merge_dmr_to_annots, 
                                            annotated_dmrs = dmr_regions_annotated,
                                            mc.cores = 31) %>% unlist() )

# [Output parsing omitted for brevity]

##################################################################
# Epigenomic & Functional Annotations (annotatr & FANTOM5)
##################################################################

dmr_granges <- GRanges( seqnames = dmr_merged_data$chr,
                        ranges = paste0( dmr_merged_data$start, "-", dmr_merged_data$end),
                        uniqueID = dmr_merged_data$uniqueID)

annotations_to_use <- c('hg38_cpgs', 'hg38_cpg_islands', 'hg38_cpg_shores', 'hg38_cpg_shelves', 
                         'hg38_cpg_inter', 'hg38_enhancers_fantom')

annotation_cpgs <- build_annotations(genome = 'hg38', annotations = "hg38_cpgs")
annotation_fantom <- build_annotations(genome = 'hg38', annotations = "hg38_enhancers_fantom")
annotation_basicgene <- build_annotations(genome = 'hg38', annotations = "hg38_basicgenes")

# Intersect defined regions with built annotations
cpg_annotated_dmrs = annotate_regions( regions = dmr_granges, annotations = annotation_cpgs, ignore.strand = TRUE, quiet = FALSE) %>% as.data.frame()
fantom_annotated_dmrs = annotate_regions( regions = dmr_granges, annotations = annotation_fantom, ignore.strand = TRUE, quiet = FALSE) %>% as.data.frame()
basicgene_annotated_dmrs = annotate_regions( regions = dmr_granges, annotations = annotation_basicgene, ignore.strand = TRUE, quiet = FALSE) %>% as.data.frame()

##################################################################
# MESA STRUCTURAL IDENTIFICATION ALGORITHM
##################################################################
# NOTE: The functional mapping modules below (e.g., smile_boundries_avg_meth_numCpGs_customLimit_env) 
# represent the proprietary hypersensitivity calculation algorithms. 
# They evaluate nucleosome-width sliding windows (147bp bins) strictly identifying the spatial 
# "high-low-high" demethylation signature demarcating the Mesa structural boundaries.

options( datatable.optimize = 1L )
options( datatable.auto.index = TRUE )

setDT( treated_meth_calls )
setDT( naive_meth_calls )

split_env <- new.env()
split_env$meth_data <- split( naive_meth_calls, naive_meth_calls$chr )

# Execute highly-parallelized boundary calculations (~7-12hrs computational runtime)
system.time( dmr_merged_data$result <- mclapply( paste0( dmr_merged_data$uniqueID, ":", dmr_merged_data$mean_NAIVE_Met), 
                                                  smile_boundries_avg_meth_numCpGs_customLimit_env, 
                                                  meth_data_to_split_env = split_env, 
                                                  boundry_limit = 147,
                                                  colnames_DT = colnames(naive_meth_calls),
                                                  mc.cores = 31 ) %>%
                                            unlist() )

# Parse optimal structural boundaries and internal CpG densities
dmr_merged_data$naive_147bp_boundries_numCpGs <- sapply( str_split( dmr_merged_data$result, "~"), "[[", 2)
dmr_merged_data$naive_147bp_boundries_meth <- sapply( str_split( dmr_merged_data$result, "~"), "[[", 1)
dmr_merged_data <- dmr_merged_data[ , !colnames(dmr_merged_data) == "result" ]

### REPEAT KINETIC EVALUATION FOR TREAT STATE