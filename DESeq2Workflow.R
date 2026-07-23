# Install required Bioconductor packages if missing
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("Rsubread", "DESeq2"))

library(Rsubread)
library(DESeq2)

# --- 1. Experimental Design Setup ---
# Load sample metadata. 
# Assume columns: 'sample_id', 'fastq_1', 'fastq_2', 'condition'
sample_info <- read.csv("metadata/sample_design.csv", stringsAsFactors = FALSE)
rownames(sample_info) <- sample_info$sample_id

# Ensure your condition of interest is a factor so DESeq2 models it correctly
sample_info$condition <- factor(sample_info$condition)

# --- 2. Build Genome Index ---
# This step creates the reference index for alignment. You only need to run this once.
# buildindex(basename="ref_index", reference="path/to/genome.fasta")

# --- 3. Alignment (Mapping reads to genome) ---
dir.create("results/bams", recursive = TRUE, showWarnings = FALSE)
bam_files <- paste0("results/bams/", sample_info$sample_id, ".bam")

# Rsubread::align handles both SE and PE data natively.
align(index = "ref_index",
      readfile1 = sample_info$fastq_1,
      readfile2 = sample_info$fastq_2, # Omit if single-end
      output_file = bam_files,
      nthreads = 8)

# --- 4. Quantification (Counting features) ---
# Count how many reads overlap known genes based on your GTF annotation
fc_results <- featureCounts(files = bam_files,
                            annot.ext = "path/to/annotation.gtf",
                            isGTFAnnotationFile = TRUE,
                            isPairedEnd = TRUE, # Set to FALSE if single-end
                            nthreads = 8)

# Extract the raw count matrix directly into memory
count_matrix <- fc_results$counts

# Ensure the column names of the count matrix match the rows of the sample info
colnames(count_matrix) <- sample_info$sample_id
stopifnot(all(colnames(count_matrix) == rownames(sample_info)))

# --- 5. Differential Expression Modeling (DESeq2) ---
# Construct the DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = sample_info,
                              design = ~ condition)

# Run the standard DESeq2 pipeline:
# 1. Size factor estimation (normalization)
# 2. Dispersion estimation
# 3. Wald test
dds <- DESeq(dds)

# --- 6. Extracting and Saving Results ---
# Extract results for a specific contrast (e.g., treatment vs control)
res <- results(dds, contrast=c("condition", "treatment", "control"))

# Order by adjusted p-value to float the most significant genes to the top
res_ordered <- res[order(res$padj), ]

# Preview top hits
print(head(res_ordered))

# Save the final results table to disk
write.csv(as.data.frame(res_ordered), file="results/deseq2_results.csv")

## Implementation Example 
# Install required Bioconductor packages if missing
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("Rsubread", "DESeq2", "airway"))

library(Rsubread)
library(DESeq2)
library(airway)

# =====================================================================
# PHASE 1: ALIGNMENT (Using Rsubread's internal toy data)
# =====================================================================

# Locate the built-in FASTA and FASTQ files inside the package installation
ref_fasta <- system.file("extdata", "reference.fa", package="Rsubread")

# 1. Update the filename to include the .gz extension
reads_fastq <- system.file("extdata", "reads.txt.gz", package="Rsubread")

# (Optional) Verify the file was actually found - this should print a real path, not ""
print(reads_fastq)

# 2. Re-run the alignment
align(index = "toy_index", 
      readfile1 = reads_fastq, 
      output_file = "toy_aligned.bam",
      nthreads = 4)


# =====================================================================
# PHASE 2: DIFFERENTIAL EXPRESSION (Using the 'airway' dataset)
# =====================================================================

# Load the airway RangedSummarizedExperiment object
data("airway")

# 3. Extract the raw count matrix and sample metadata 
# This simulates the data structure featureCounts() would return
count_matrix <- assay(airway)
sample_metadata <- as.data.frame(colData(airway))

# 4. Define the baseline reference level for the condition factor
# If you skip this, DESeq2 calculates fold changes alphabetically (which might be backwards)
sample_metadata$dex <- factor(sample_metadata$dex)
sample_metadata$dex <- relevel(sample_metadata$dex, ref = "untrt")

# 5. Construct the DESeq2 dataset and bind the experimental design
dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = sample_metadata,
                              design = ~ dex)

# 6. Execute the core modeling pipeline:
# - Size factor estimation (normalization)
# - Dispersion estimation and shrinkage
# - Negative Binomial GLM fitting and Wald statistics
dds <- DESeq(dds)

# 7. Extract the contrast of interest
res <- results(dds, contrast = c("dex", "trt", "untrt"))

# 8. Order by False Discovery Rate (FDR / padj)
res_ordered <- res[order(res$padj), ]

# Display the top 5 most significantly differentially expressed genes
head(res_ordered, 5)