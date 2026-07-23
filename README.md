# Differential Expression Modeling : RNA-Seq Analysis Pipeline Documentation

## 1. Introduction

This document outlines a fully integrated, end-to-end bulk RNA-sequencing (RNA-seq) analysis pipeline executed entirely within the R/Bioconductor ecosystem.

Traditional RNA-seq workflows often rely on disjointed bash scripts and command-line tools (e.g., STAR, FastQC), requiring intermediate files to be written to disk at each step. This pipeline utilizes `Rsubread` and `DESeq2` to map reads, quantify features, and calculate differential expression within a single unified memory space. This approach eliminates command-line overhead, ensures strict alignment between count matrices and sample metadata, and accelerates the transition from raw `FASTQ` files to statistical insights.

## 2. Methodology

The pipeline processes raw sequencing data through two primary analytical phases: Genomic Alignment/Quantification and Differential Expression Modeling.

### Phase 1: Alignment and Quantification (`Rsubread`)

* **Index Generation:** A hash-table index is built from the reference genome (`FASTA`). This allows the aligner to quickly look up potential mapping locations for short sequencing reads.
* **Seed-and-Vote Alignment:** Reads are mapped to the reference genome. The algorithm extracts sub-reads (seeds) from each read and maps them independently. The target genomic location that receives the most "votes" from its seeds is selected as the final mapping location. This efficiently handles insertion/deletion errors and exon-spanning reads.
* **Feature Counting:** Mapped reads (`BAM` format) are summarized at the gene level using a reference annotation (`GTF`). The algorithm tallies the number of reads unambiguously overlapping the exons of each gene, producing a raw count matrix.

### Phase 2: Differential Expression Modeling (`DESeq2`)

* **Normalization (Median of Ratios):** Raw counts cannot be compared directly due to varying sequencing depths. The pipeline creates a pseudo-reference sample, calculates sample-to-reference ratios, and uses the median of these ratios to establish a robust size factor for each sample.
* **Statistical Modeling:** RNA-seq counts are inherently overdispersed. The pipeline models the data using a Negative Binomial generalized linear model (GLM).
* **Empirical Bayes Shrinkage:** To account for high variance in small sample sizes, gene-specific dispersion estimates and $\log_2$ fold changes are "shrunk" toward a global distribution trend. This stabilizes estimates for low-count genes and reduces false positives.
* **Hypothesis Testing:** A Wald test is applied to the shrunken estimates to determine if the fold change between experimental conditions is significantly different from zero. Results are adjusted for multiple testing using the Benjamini-Hochberg (FDR) method.

---

## 3. Step-by-Step Implementation

This section details the practical execution of the pipeline using standard Bioconductor test datasets.

### Step 1: Environment and Data Setup

Load the required packages and establish the sample metadata. In this implementation, we utilize `Rsubread`'s internal toy data for alignment and the `airway` dataset for differential expression.

```r
library(Rsubread)
library(DESeq2)
library(airway)

# Locate the built-in FASTA and compressed FASTQ files
ref_fasta <- system.file("extdata", "reference.fa", package="Rsubread")
reads_fastq <- system.file("extdata", "reads.txt.gz", package="Rsubread")

```

### Step 2: Build the Reference Index

Before alignment, the reference genome must be indexed. This step is only performed once per reference genome.

```r
# Generates index files prefixed with 'toy_index' in the working directory
buildindex(basename = "toy_index", reference = ref_fasta)

```

### Step 3: Align Reads to the Genome

Execute the alignment algorithm. The output is a coordinate-sorted `BAM` file containing the mapped reads.

```r
align(index = "toy_index", 
      readfile1 = reads_fastq, 
      output_file = "toy_aligned.bam",
      nthreads = 4)

```

### Step 4: Extract Metadata and Count Matrix

*Note: In a standard workflow, you would use `featureCounts()` here to generate the matrix from your newly created BAM files. For this example, we load a pre-quantified matrix from the `airway` package to simulate the handoff to DESeq2.*

```r
# Load the airway RangedSummarizedExperiment object
data("airway")

# Extract the count matrix and sample metadata
count_matrix <- assay(airway)
sample_metadata <- as.data.frame(colData(airway))

# Define the baseline reference level for the experimental condition
sample_metadata$dex <- factor(sample_metadata$dex)
sample_metadata$dex <- relevel(sample_metadata$dex, ref = "untrt")

```

### Step 5: Execute Differential Expression

Construct the `DESeqDataSet` object by combining the counts, metadata, and the experimental design formula. The `DESeq()` function orchestrates the normalization, dispersion estimation, and GLM fitting.

```r
# Construct the core dataset
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = sample_metadata,
                              design = ~ dex)

# Run the modeling pipeline
dds <- DESeq(dds)

```

### Step 6: Extract and Export Results

Extract the specific statistical contrast of interest, sort the output by significance (adjusted p-value), and export the final table for downstream biological interpretation.

```r
# Extract contrast: Treated vs Untreated
res <- results(dds, contrast = c("dex", "trt", "untrt"))

# Order by False Discovery Rate (FDR / padj)
res_ordered <- res[order(res$padj), ]

# Export to disk
write.csv(as.data.frame(res_ordered), file="deseq2_results.csv")

```
