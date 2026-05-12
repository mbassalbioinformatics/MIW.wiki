# Phase 1: WGBS Pre-Processing & Preliminary DMR Calling

This section outlines the initial processing of raw Whole Genome Bisulfite Sequencing (WGBS) data. The goal of this phase is to move from raw paired-end `.fastq` files to high-quality alignments, and ultimately to quantified methylation bedgraphs and preliminary baseline Differentially Methylated Regions (DMRs) which serve as the search space for Mesa identification.

## 1. Quality Control & Alignment
Raw WGBS paired-end reads are processed, trimmed, and aligned to the respective reference genome (e.g., hg38 for human, mm9 for murine) utilizing **MSuite (v2)**. 

To ensure high-fidelity methylation calls, reads are heavily filtered for quality and size. The standard execution command used in this study is as follows:

```bash
# Example MSuite alignment for hg38
MSuite -x hg38 \
       --reads_1 sample_R1.fastq.gz \
       --reads_2 sample_R2.fastq.gz \
       --minsize 15 \
       --maxins 1500 \
       --cut-r1-head 8 \
       --cut-r2-head 8 \
       --output_dir /path/to/output
```

Once complete, there will be a *.meth.call file saved. This needs to be converted before it can be used downstream differential methylation calling more easily. To do this, the following code was used.

```R
# load tidyverse
library(tidyverse)

# disable scientific notation
options(scipen=999)

# read in sample in full methylation call format
sample <- read_delim(<path>SAMPLE.CpG.meth.call, 
                    "\t", escape_double = FALSE, trim_ws = TRUE)

# Make an adjusted df wherein only the data required is pulled out and presented
sample_corrected <- data.frame( chr = sample$`#chr`,
                                start = sample$Locus,
                                end = sample$Locus+1,
                                methylated_bases = sample$wC + sample$cC,
                                unmethylated_bases = sample$wT + sample$cT)

# calculate methylation percentage
sample_corrected$methylation_percentage <- round(( sample_corrected$methylated_bases / (sample_corrected$methylated_bases + sample_corrected$unmethylated_bases) * 100), digits = 2)

# create output comparable to MethylDacal
sample_corrected_adjusted <- cbind( sample_corrected$chr, sample_corrected$start, sample_corrected$end,
                                    sample_corrected$methylation_percentage, sample_corrected$methylated_bases, sample_corrected$unmethylated_bases )
colnames(sample_corrected_adjusted) <- c("#chr", "start", "end", "methylation_percentage", "methylated_bases", "unmethylated_bases")

# save output
write.table( sample_corrected_adjusted, <path>SAMPLE.CpG.meth.MDFormat.bedgraph , 
             sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# create the required output for downstream
sample_corrected_adjusted <- cbind( sample_corrected$chr, sample_corrected$start, sample_corrected$end,
                                    (sample_corrected$methylation_percentage/100) )
colnames(sample_corrected_adjusted) <- c("#chr", "start", "end", "methylation_percentage")

# save output
write.table( sample_corrected_adjusted, <path>SAMPLE.CpG.meth.DefiantFormat3.bedgraph , 
             sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
```

**NOTE:** Since the methylation output files are quite large, I opted to xz compress all files as working to save storage space 
```bash
xz -vfT0 *.meth.call
```
 

## 2. Global DMR Calling using Defiant

Once alignment and base-resolution methylation calling are complete, we define the broad regions of epigenetic variance (DMRs) between the naïve/baseline state and the demethylated state (e.g., post-HMA treatment or DNMT1-knockout). These broad DMRs act as the localized search space for the high-resolution Mesa boundaries.

We utilize a dual-caller approach to ensure robust region identification, combining Defiant and Metilene. Having said that, Defiant was always second to Metilene's calling.

```bash
# Example Defiant methylation calling
defiant -c 0,2,1 -d 1,3,1 -G 147 -CpN 5 -p 0.05 \
        -i /path/to/treatment.bed /path/to/control.bed \
        -o defiant_output.tsv
```

## 3.  Global DMR Calling using Metilene

Metilene is more sensitive to the layout of the input files than Defiant. As such required a little more pre-processing as follows...

```bash
# sort both naive and treated sample inputs
sortBed - <path>input.CpG.meth.DefiantFormat3.bedgraph > <path>output.CpG.meth.DefiantFormat.sorted.bedgraph

# Next, combine
bedtools unionbedg - filler NA -header -i TREATED.sorted.bedgraph NAIVE.sorted.bedgraph > <path>SAMPLE_merge_metileneInput.bg

# Next, example Defiant methylation calling
metilene -m 3 -d 0.1 -M 147 -f 1 <path>SAMPLE_merge_metileneInput.bg > <path>SAMPLE_metilene_DMRs.tsv 2> <path>SAMPLE_metilene_DMRs.err
```

