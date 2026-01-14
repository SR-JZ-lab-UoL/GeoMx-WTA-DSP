# Install needed packages if not already installed
packages <- c("standR", "tidyverse", "edgeR", "limma", "readxl", "data.table", "ggpubr", "pheatmap", "RColorBrewer")
install.packages(setdiff(packages, installed.packages()[,"Package"]))

# Load libraries
library(standR)
library(tidyverse)
library(edgeR)
library(limma)
library(readxl)
library(data.table)
library(ggpubr)
library(pheatmap)
library(RColorBrewer)
# Set your DCC directory path
dcc_dir <- "DCC-20250407"  # Update to your path

# Read .dcc files
dcc_files <- list.files(dcc_dir, pattern = "\\.dcc$", full.names = TRUE)
raw_data <- readNanoStringGeoMxSet(dccFiles = dcc_files, pkcFile = "Hs_R_NGS_WTA_v1.0.pkc")

# Load metadata
meta <- read_excel("path/to/your_metadata_file.xlsx")

# View metadata structure
str(meta)
# Install missing packages if needed
packages <- c("standR", "data.table", "readxl", "tidyverse", "edgeR", "limma")
install.packages(setdiff(packages, rownames(installed.packages())))

# Load libraries
library(standR)
library(data.table)
library(readxl)
library(tidyverse)
library(edgeR)
library(limma)
# Set the path to your DCCC folder
dcc_dir <- "DCC-20250407"  # Replace with your actual path

# List all .dcc files in the folder
dcc_files <- list.files(dcc_dir, pattern = "\\.dcc$", full.names = TRUE)

# Read DCC files into NanoStringGeoMxSet
library(standR)
raw_data <- readNanoStringDcc(dcc_files)

# Check how many samples were loaded
cat("Number of ROIs loaded:", ncol(raw_data), "\n")
# Path to your folder with DCC files
dcc_folder <- "DCC-20250407"  # Replace with your actual path
dcc_files <- list.files(dcc_folder, pattern = "\\.dcc$", full.names = TRUE)
library(data.table)
library(dplyr)
library(tidyr)
library(readxl)
# Function to read counts from a single .dcc file
read_dcc_counts <- function(file_path) {
  lines <- readLines(file_path)
  
  # Skip to line where probe counts start (usually lines starting with 'RTS')
  data_start <- which(grepl("^RTS", lines))[1]
  data_lines <- lines[data_start:length(lines)]
  
  # Split by comma
  data_split <- strsplit(data_lines, ",")
  
  # Extract probe names and counts
  data <- data.frame(
    Probe_ID = sapply(data_split, function(x) x[1]),
    Count = as.numeric(sapply(data_split, function(x) x[2])),
    stringsAsFactors = FALSE
  )
  
  # Add sample ID (strip file extension)
  sample_id <- tools::file_path_sans_ext(basename(file_path))
  data$Sample_ID <- sample_id
  
  return(data)
}

# Read all DCCs
dcc_data_list <- lapply(dcc_files, read_dcc_counts)

# Combine into one data.frame
dcc_data <- bind_rows(dcc_data_list)
# Pivot data to wide format: rows = genes/probes, columns = samples
expr_matrix <- dcc_data %>%
  pivot_wider(names_from = Sample_ID, values_from = Count)

# Make rownames = Probe IDs
expr_matrix <- as.data.frame(expr_matrix)
rownames(expr_matrix) <- expr_matrix$Probe_ID
expr_matrix <- expr_matrix[ , -1]  # drop Probe_ID column
# Load your metadata
meta <- read_excel("metadata0.xlsx")
meta$Sample_ID <- gsub(".dcc", "", meta$Sample_ID)

# Subset metadata to match columns in expression matrix
meta <- meta %>% filter(Sample_ID %in% colnames(expr_matrix))

# Ensure column order in expression matrix matches metadata
expr_matrix <- expr_matrix[ , meta$Sample_ID]
library(standR)

# Create a standR-compatible object
geo_data <- createStandRObject(count_matrix = expr_matrix, metadata = meta)

# Inspect the object
geo_data
# Load the required Bioconductor class
library(SummarizedExperiment)

# Your expression matrix: genes as rows, samples as columns
# Your metadata: each row is one sample

# Ensure metadata rownames match expression matrix column names
meta_df <- as.data.frame(meta)
rownames(meta_df) <- meta_df$Sample_ID

# Create SummarizedExperiment
geo_data <- SummarizedExperiment(
  assays = list(counts = as.matrix(expr_matrix)),
  colData = meta_df
)

# Inspect the object
geo_data
meta_df <- as.data.frame(colData(geo_data))

# Create a Combined_ID column
meta_df$Combined_ID <- ifelse(
  is.na(meta_df$Combine),
  meta_df$Sample_ID,
  meta_df$Combine
)

# Assign it back
colData(geo_data)$Combined_ID <- meta_df$Combined_ID
# Extract count matrix
counts <- assays(geo_data)$counts

# Combine counts by summing across samples with the same Combined_ID
combined_counts <- t(
  rowsum(t(counts), group = colData(geo_data)$Combined_ID)
)
# For metadata, group by Combined_ID and keep the first non-NA entry for each column
combined_meta <- meta_df %>%
  group_by(Combined_ID) %>%
  summarise(across(everything(), ~ first(na.omit(.))), .groups = "drop")

# Update identifiers
combined_meta$Sample_ID <- combined_meta$Combined_ID
rownames(combined_meta) <- combined_meta$Sample_ID
library(SummarizedExperiment)
library(dplyr)

# 1. Extract metadata from geo_data
meta_df <- as.data.frame(colData(geo_data))

# 2. Create Combined_ID column: if Combine is NA, use own Sample_ID
meta_df$Combined_ID <- ifelse(
  is.na(meta_df$Combine) | meta_df$Combine == "",
  meta_df$Sample_ID,
  meta_df$Combine
)

# 3. Assign Combined_ID back to geo_data
colData(geo_data)$Combined_ID <- meta_df$Combined_ID

# 4. Extract count matrix
counts <- assays(geo_data)$counts

# 5. Combine counts by summing across samples with the same Combined_ID
combined_counts <- t(
  rowsum(t(counts), group = colData(geo_data)$Combined_ID)
)
combined_meta <- meta_df %>%
  group_by(Combined_ID) %>%
  slice(1) %>%
  ungroup()
# Convert colData to a clean data.frame with standard column types
meta_df <- as.data.frame(colData(geo_data))
meta_df <- meta_df %>% mutate(across(everything(), as.character))  # Convert all to character (safe)

# Define Combined_ID (if not already done)
meta_df$Combined_ID <- ifelse(
  is.na(meta_df$Combine) | meta_df$Combine == "",
  meta_df$Sample_ID,
  meta_df$Combine
)

# Group by Combined_ID and take first row per group
combined_meta <- meta_df %>%
  group_by(Combined_ID) %>%
  slice(1) %>%
  ungroup()

# Set Sample_ID and rownames
combined_meta$Sample_ID <- combined_meta$Combined_ID
rownames(combined_meta) <- combined_meta$Sample_ID
# Force conversion of colData to plain data.frame with atomic columns
meta_df <- as.data.frame(colData(geo_data))
meta_df[] <- lapply(meta_df, function(x) {
  if (inherits(x, "Rle")) as.vector(x) else x
})
# Define Combined_ID using logic you've already specified
meta_df$Combined_ID <- ifelse(
  is.na(meta_df$Combine) | meta_df$Combine == "",
  meta_df$Sample_ID,
  meta_df$Combine
)

# Now group by Combined_ID and select first row per group
library(dplyr)

combined_meta <- meta_df %>%
  group_by(Combined_ID) %>%
  slice(1) %>%
  ungroup()

# Set Sample_ID and rownames
combined_meta$Sample_ID <- combined_meta$Combined_ID
rownames(combined_meta) <- combined_meta$Sample_ID
# Strip Rle and list columns, and convert to plain data.frame
meta_df <- as.data.frame(colData(geo_data))
meta_df[] <- lapply(meta_df, function(x) {
  if (is(x, "Rle") || is.list(x)) as.character(unlist(x)) else x
})
meta_df$Combined_ID <- ifelse(
  is.na(meta_df$Combine) | meta_df$Combine == "",
  meta_df$Sample_ID,
  meta_df$Combine
)
# Get unique Combined_IDs
unique_combined_ids <- unique(meta_df$Combined_ID)

# For each group, keep the first sample
combined_meta <- do.call(rbind, lapply(unique_combined_ids, function(id) {
  group_rows <- meta_df[meta_df$Combined_ID == id, , drop = FALSE]
  group_rows[1, , drop = FALSE]
}))

# Set rownames to Combined_ID
combined_meta$Sample_ID <- combined_meta$Combined_ID
rownames(combined_meta) <- combined_meta$Combined_ID
print(combined_meta)
nrow(combined_meta)  # Should be 6 if you've correctly combined all ROIs
unique(meta_df$Combine)
table(meta_df$Combine, useNA = "always")
meta_df$Combined_ID <- ifelse(
  is.na(meta_df$Combine) | meta_df$Combine == "",
  meta_df$Sample_ID,
  meta_df$Combine
)

length(unique(meta_df$Combined_ID))  # Should be 6
library(dplyr)
library(SummarizedExperiment)

# Coerce colData to proper data frame
meta_df <- as.data.frame(colData(geo_data))
meta_df[] <- lapply(meta_df, function(x) {
  if (is(x, "Rle") || is.list(x)) as.character(unlist(x)) else x
})

# Clean up any extra spaces
meta_df$Combine <- trimws(meta_df$Combine)
# Make a table mapping Sample_ID -> Combine (only non-NA ones)
combine_map <- meta_df %>%
  filter(!is.na(Combine) & Combine != "") %>%
  select(Sample_ID, Combine)

combine_map
# Extract counts
counts <- assays(geo_data)$counts

# For each donor, add their counts to the target sample
for (i in 1:nrow(combine_map)) {
  donor <- combine_map$Sample_ID[i]
  target <- combine_map$Combine[i]
  
  # Add counts of donor to target
  counts[, target] <- counts[, target] + counts[, donor]
}
# Remove the donor samples from counts matrix
counts <- counts[, !colnames(counts) %in% combine_map$Sample_ID]

# Also update metadata
meta_df <- meta_df %>%
  filter(!Sample_ID %in% combine_map$Sample_ID)

# Reorder metadata to match counts
meta_df <- meta_df[match(colnames(counts), meta_df$Sample_ID), ]
geo_data_combined <- SummarizedExperiment(
  assays = list(counts = as.matrix(counts)),
  colData = meta_df
)

# Sanity check
cat("Final number of samples:", ncol(geo_data_combined), "\n")
library(ggplot2)
library(dplyr)
# Calculate library size
lib_size <- colSums(assay(geo_data_combined))

# Extract nuclei counts (make sure correct column from metadata)
nuclei_count <- as.numeric(geo_data_combined$Nuclei._count)  # fix column name if needed

# Add these back into metadata
colData(geo_data_combined)$LibrarySize <- lib_size
colData(geo_data_combined)$NucleiCount <- nuclei_count
# Library Size Distribution
ggplot(as.data.frame(colData(geo_data_combined)), aes(x = LibrarySize)) +
  geom_histogram(binwidth = 1000, fill = "grey", color = "black") +
  geom_vline(xintercept = 10000, color = "red", linetype = "dashed") +
  labs(title = "Library Size Distribution", x = "Library Size", y = "Count of ROIs")

# Nuclei Count Distribution
ggplot(as.data.frame(colData(geo_data_combined)), aes(x = NucleiCount)) +
  geom_histogram(binwidth = 5, fill = "grey", color = "black") +
  geom_vline(xintercept = 40, color = "red", linetype = "dashed") +
  labs(title = "Nuclei Count Distribution", x = "Nuclei Count", y = "Count of ROIs")
# Calculate again
library_size <- colSums(assay(geo_data_combined))

# Attach to metadata
colData(geo_data_combined)$LibrarySize <- library_size
colnames(colData(geo_data_combined))
nuclei_count <- as.numeric(geo_data_combined$`Nuclei._count`)
colData(geo_data_combined)$NucleiCount <- nuclei_count
# Library Size
ggplot(as.data.frame(colData(geo_data_combined)), aes(x = LibrarySize)) +
  geom_histogram(binwidth = 1000, fill = "grey", color = "black") +
  geom_vline(xintercept = 10000, color = "red", linetype = "dashed") +
  labs(title = "Library Size Distribution", x = "Library Size", y = "Count of ROIs")

# Nuclei Count
ggplot(as.data.frame(colData(geo_data_combined)), aes(x = NucleiCount)) +
  geom_histogram(binwidth = 5, fill = "grey", color = "black") +
  geom_vline(xintercept = 40, color = "red", linetype = "dashed") +
  labs(title = "Nuclei Count Distribution", x = "Nuclei Count", y = "Count of ROIs")
# Calculate total counts for each sample (column sums)
library_size <- colSums(assay(geo_data_combined))

# Now assign it back correctly
colData(geo_data_combined)$LibrarySize <- library_size
head(colData(geo_data_combined)$LibrarySize)
summary(colData(geo_data_combined)$LibrarySize)
assay(geo_data_combined)
# Correct way to calculate library size ignoring NAs
library_size <- colSums(assay(geo_data_combined), na.rm = TRUE)

# Attach to metadata
colData(geo_data_combined)$LibrarySize <- library_size
summary(colData(geo_data_combined)$LibrarySize)
ggplot(as.data.frame(colData(geo_data_combined)), aes(x = LibrarySize)) +
  geom_histogram(binwidth = 10000, fill = "grey", color = "black") +
  geom_vline(xintercept = 10000, color = "red", linetype = "dashed") +
  labs(title = "Library Size Distribution", x = "Library Size", y = "Count of ROIs")
# Check correct column name first
colnames(colData(geo_data_combined))  # Look for nuclei count column name

# Then extract safely (adjust name if needed)
colData(geo_data_combined)$NucleiCount <- as.numeric(geo_data_combined$`Nuclei._count`)
# Set your custom QC filtering criteria
qc_filter <- (colData(geo_data_combined)$LibrarySize > 8000) &
  (colData(geo_data_combined)$NucleiCount > 15)
# Subset data
geo_data_qc <- geo_data_combined[, qc_filter]

# Check how many samples survived
cat("Samples after QC filtering:", ncol(geo_data_qc), "\n")
library(ggplot2)

# Library Size After Filtering
ggplot(as.data.frame(colData(geo_data_qc)), aes(x = LibrarySize)) +
  geom_histogram(binwidth = 10000, fill = "grey", color = "black") +
  geom_vline(xintercept = 8000, color = "red", linetype = "dashed") +
  labs(title = "Library Size Distribution (Post-QC)", x = "Library Size", y = "Count of ROIs")

# Nuclei Count After Filtering
ggplot(as.data.frame(colData(geo_data_qc)), aes(x = NucleiCount)) +
  geom_histogram(binwidth = 5, fill = "grey", color = "black") +
  geom_vline(xintercept = 15, color = "red", linetype = "dashed") +
  labs(title = "Nuclei Count Distribution (Post-QC)", x = "Nuclei Count", y = "Count of ROIs")
library(edgeR)

# Extract counts matrix
counts <- assay(geo_data_qc)

# Create DGEList
dge <- DGEList(counts = counts)

# Normalize for library size
dge <- calcNormFactors(dge)

# Calculate logCPM
logCPM <- cpm(dge, log = TRUE, prior.count = 1)
# Replace NA with 0 in counts matrix
counts[is.na(counts)] <- 0

# Now create DGEList
dge <- DGEList(counts = counts)

# Continue with normalization
dge <- calcNormFactors(dge)
# Calculate logCPM values
logCPM <- cpm(dge, log = TRUE, prior.count = 1)
# Perform PCA (transpose: samples as rows)
pca <- prcomp(t(logCPM), scale. = TRUE)

# Variance explained
pca_var_explained <- (pca$sdev)^2 / sum((pca$sdev)^2)
library(dplyr)

# PCA scores
pca_df <- as.data.frame(pca$x)
pca_df$Sample_ID <- rownames(pca_df)

# Metadata
meta_pca <- as.data.frame(colData(geo_data_qc))
meta_pca$Sample_ID <- rownames(meta_pca)

# Merge
pca_merged <- left_join(pca_df, meta_pca, by = "Sample_ID")
library(ggplot2)

ggplot(pca_merged, aes(x = PC1, y = PC2, color = Group, shape = Tissue)) +
  geom_point(size = 3) +
  labs(
    title = "PCA Plot: Colored by Group, Shaped by Tissue",
    x = paste0("PC1 (", round(pca_var_explained[1]*100, 1), "%)"),
    y = paste0("PC2 (", round(pca_var_explained[2]*100, 1), "%)")
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
# PC1 by Group
ggplot(pca_merged, aes(x = Group, y = PC1, fill = Group)) +
  geom_violin(trim = FALSE) +
  geom_boxplot(width = 0.2) +
  theme_minimal() +
  labs(title = "PC1 by Group")

# PC2 by Group
ggplot(pca_merged, aes(x = Group, y = PC2, fill = Group)) +
  geom_violin(trim = FALSE) +
  geom_boxplot(width = 0.2) +
  theme_minimal() +
  labs(title = "PC2 by Group")
library(pheatmap)

# Select metadata variables
meta_vars <- pca_merged %>%
  select(Group, Tissue, Segment, Age, Sex)  # Modify based on your columns

# Convert factors to dummy numeric variables
meta_numeric <- model.matrix(~ . -1, data = meta_vars)

# Correlate each covariate with PC1, PC2
cor_results <- apply(meta_numeric, 2, function(x) {
  cor_test_PC1 <- cor.test(pca_merged$PC1, x)
  cor_test_PC2 <- cor.test(pca_merged$PC2, x)
  c(PC1_p = cor_test_PC1$p.value, PC2_p = cor_test_PC2$p.value)
})

# Transpose to make rows = PCs, columns = covariates
cor_results <- t(cor_results)

# Heatmap
pheatmap(cor_results,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "P-value Heatmap: PC1/PC2 vs Metadata",
         display_numbers = TRUE)
# Scree plot to see how many PCs matter
library(ggplot2)

pca_var_explained <- (pca$sdev)^2 / sum((pca$sdev)^2)

qplot(x = 1:length(pca_var_explained), y = pca_var_explained) +
  geom_line() +
  geom_point() +
  labs(title = "Scree Plot", x = "Principal Component", y = "Variance Explained") +
  theme_minimal()
# Scree plot to see how many PCs matter
library(ggplot2)

pca_var_explained <- (pca$sdev)^2 / sum((pca$sdev)^2)

qplot(x = 1:length(pca_var_explained), y = pca_var_explained) +
  geom_line() +
  geom_point() +
  labs(title = "Scree Plot", x = "Principal Component", y = "Variance Explained") +
  theme_minimal()
library(dplyr)

# PCA scores
pca_df <- as.data.frame(pca$x)
pca_df$Sample_ID <- rownames(pca_df)

# Metadata
meta_pca <- as.data.frame(colData(geo_data_qc))
meta_pca$Sample_ID <- rownames(meta_pca)

# Merge
pca_merged <- left_join(pca_df, meta_pca, by = "Sample_ID")
ggplot(pca_merged, aes(x = PC1, y = PC2, color = Segment)) +
  geom_point(size = 3) +
  labs(title = "PCA: Colored by Segment") +
  theme_minimal()
ggplot(pca_merged, aes(x = PC1, y = PC2, color = Age)) +
  geom_point(size = 3) +
  scale_color_gradient(low = "blue", high = "red") +
  labs(title = "PCA: Colored by Age") +
  theme_minimal()
ggplot(pca_merged, aes(x = PC1, y = PC2, color = Sex)) +
  geom_point(size = 3) +
  labs(title = "PCA: Colored by Sex") +
  theme_minimal()
ggplot(pca_merged, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "PCA: Colored by Group") +
  theme_minimal()
ggplot(pca_merged, aes(x = PC1, y = PC2, color = Group, label = Patient_ID)) +
  geom_point(size = 2) +
  geom_text(vjust = -1, size = 2.5) +
  labs(title = "PCA: Patient_ID Labeled") +
  theme_minimal()
ggplot(pca_merged, aes(x = PC2, y = PC3, color = Group)) +
  geom_point(size = 3) +
  labs(title = "PCA Plot: PC2 vs PC3", x = "PC2", y = "PC3") +
  theme_minimal()
# Subset metadata
cortex_immune_samples <- pca_merged %>%
  filter(Segment == "Immune", Tissue == "Cortex") %>%
  pull(Sample_ID)

# Subset logCPM to these samples
logCPM_cortex_immune <- logCPM[, cortex_immune_samples]
# PCA
pca_cortex_immune <- prcomp(t(logCPM_cortex_immune), scale. = TRUE)

# Merge PCA results with metadata
pca_df_cortex_immune <- as.data.frame(pca_cortex_immune$x)
pca_df_cortex_immune$Sample_ID <- rownames(pca_df_cortex_immune)

meta_cortex_immune <- pca_merged %>%
  filter(Sample_ID %in% cortex_immune_samples)

pca_cortex_immune_merged <- left_join(pca_df_cortex_immune, meta_cortex_immune, by = "Sample_ID")
ggplot(pca_cortex_immune_merged, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "Cortex Immune PCA: Seizure vs Control", x = "PC1", y = "PC2") +
  theme_minimal()
ggplot(pca_cortex_immune_merged, aes(x = PC1.x, y = PC2.x, color = Group)) +
  geom_point(size = 3) +
  labs(title = "Cortex Immune PCA: Seizure vs Control", x = "PC1", y = "PC2") +
  theme_minimal()
library(ggplot2)
library(dplyr)

# Define the function
plot_segment_pca <- function(segment_name, tissue_name, logCPM, meta_data) {
  
  # Subset samples
  subset_samples <- meta_data %>%
    filter(Segment == segment_name, Tissue == tissue_name) %>%
    pull(Sample_ID)
  
  # If no samples, skip
  if(length(subset_samples) < 3){
    message(paste("Skipping", segment_name, "-", tissue_name, "not enough samples"))
    return(NULL)
  }
  
  # Subset logCPM
  subset_logCPM <- logCPM[, subset_samples, drop = FALSE]
  
  # Run PCA
  pca_subset <- prcomp(t(subset_logCPM), scale. = TRUE)
  
  # Prepare PCA data
  pca_df <- as.data.frame(pca_subset$x)
  pca_df$Sample_ID <- rownames(pca_df)
  
  # Merge with metadata
  subset_meta <- meta_data %>%
    filter(Sample_ID %in% subset_samples)
  
  pca_merged <- left_join(pca_df, subset_meta, by = "Sample_ID")
  
  # Plot PCA (PC1.x and PC2.x)
  plot <- ggplot(pca_merged, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 3) +
    labs(
      title = paste("PCA:", tissue_name, segment_name),
      x = "PC1",
      y = "PC2"
    ) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  return(plot)
}
# Cortex Immune
plot_segment_pca("Immune", "Cortex", logCPM, pca_merged)

# Cortex GFAP
plot_segment_pca("GFAP", "Cortex", logCPM, pca_merged)

# Cortex DNA
plot_segment_pca("DNA", "Cortex", logCPM, pca_merged)

# Tumour Immune
plot_segment_pca("Immune", "Tumour", logCPM, pca_merged)

# Tumour Meningioma
plot_segment_pca("Meningioma", "Tumour", logCPM, pca_merged)
library(ggplot2)
library(dplyr)

# Define the function correctly
plot_segment_pca <- function(segment_name, tissue_name, logCPM, meta_data) {
  
  # Subset samples
  subset_samples <- meta_data %>%
    filter(Segment == segment_name, Tissue == tissue_name) %>%
    pull(Sample_ID)
  
  # If no samples, skip
  if(length(subset_samples) < 3){
    message(paste("Skipping", segment_name, "-", tissue_name, "not enough samples"))
    return(NULL)
  }
  
  # Subset logCPM
  subset_logCPM <- logCPM[, subset_samples, drop = FALSE]
  
  # Run PCA
  pca_subset <- prcomp(t(subset_logCPM), scale. = TRUE)
  
  # Prepare PCA data
  pca_df <- as.data.frame(pca_subset$x)
  pca_df$Sample_ID <- rownames(pca_df)
  
  # Merge metadata
  subset_meta <- meta_data %>%
    filter(Sample_ID %in% subset_samples)
  
  # Plot PCA using PCA scores only
  plot <- ggplot(pca_df %>% left_join(subset_meta, by = "Sample_ID"), 
                 aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 3) +
    labs(
      title = paste("PCA:", tissue_name, segment_name),
      x = "PC1",
      y = "PC2"
    ) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
  
  return(plot)
}
plot_segment_pca("Immune", "Cortex", logCPM, pca_merged)
plot_segment_pca <- function(segment_name, tissue_name, logCPM, meta_data) {
  
  # 1. Subset metadata
  subset_meta <- meta_data %>%
    filter(Segment == segment_name, Tissue == tissue_name)
  
  subset_samples <- subset_meta$Sample_ID
  
  # 2. Check sample number
  if(length(subset_samples) < 3){
    message(paste("Skipping", segment_name, "-", tissue_name, ": Not enough samples"))
    return(NULL)
  }
  
  # 3. Subset expression matrix
  subset_logCPM <- logCPM[, subset_samples, drop = FALSE]
  
  # 4. PCA
  pca_result <- prcomp(t(subset_logCPM), scale. = TRUE)
  pca_scores <- as.data.frame(pca_result$x)
  pca_scores$Sample_ID <- rownames(pca_scores)
  
  # 5. Merge Group info ONLY
  pca_scores <- left_join(pca_scores, subset_meta[, c("Sample_ID", "Group")], by = "Sample_ID")
  
  # 6. Plot using PC1 and PC2
  ggplot(pca_scores, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 3) +
    labs(title = paste("PCA -", tissue_name, segment_name),
         x = "PC1", y = "PC2") +
    theme_minimal()
}
plot_segment_pca("Immune", "Cortex", logCPM, pca_merged)
segments_list <- list(
  list(segment = "Immune", tissue = "Cortex"),
  list(segment = "GFAP", tissue = "Cortex"),
  list(segment = "DNA", tissue = "Cortex"),
  list(segment = "Immune", tissue = "Tumour"),
  list(segment = "Meningioma", tissue = "Tumour")
)

for (seg in segments_list) {
  print(plot_segment_pca(seg$segment, seg$tissue, logCPM, pca_merged))
}
library(ggplot2)
library(dplyr)

plot_segment_pca <- function(segment_name, tissue_name, logCPM, meta_data) {
  
  # 1. Subset metadata
  subset_meta <- meta_data %>%
    filter(Segment == segment_name, Tissue == tissue_name)
  
  subset_samples <- subset_meta$Sample_ID
  
  # 2. Check sample number
  if(length(subset_samples) < 3){
    message(paste("Skipping", segment_name, "-", tissue_name, ": Not enough samples"))
    return(NULL)
  }
  
  # 3. Subset expression matrix
  subset_logCPM <- logCPM[, subset_samples, drop = FALSE]
  
  # 4. PCA
  pca_result <- prcomp(t(subset_logCPM), scale. = TRUE)
  pca_scores <- as.data.frame(pca_result$x)
  pca_scores$Sample_ID <- rownames(pca_scores)
  
  # 5. Merge Group info
  pca_scores <- left_join(pca_scores, subset_meta[, c("Sample_ID", "Group")], by = "Sample_ID")
  
  # 6. Plot with labels
  ggplot(pca_scores, aes(x = PC1, y = PC2, color = Group, label = Sample_ID)) +
    geom_point(size = 3) +
    geom_text(vjust = -1, size = 2.5) +  # This adds text labels above each point
    labs(title = paste("PCA -", tissue_name, segment_name),
         x = "PC1", y = "PC2") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5))
}
plot_segment_pca("Immune", "Cortex", logCPM, pca_merged)
library(tidyr)
library(ggplot2)

# Pick variables you want to map
variables_to_plot <- c("Group", "Tissue", "Segment", "Sex", "Age", "WHO_Grade")  # can add Age, WHO_Grade etc.

# For each variable, create a violin plot of PC1
violin_plots_PC1 <- lapply(variables_to_plot, function(var) {
  ggplot(pca_merged, aes_string(x = var, y = "PC1", fill = var)) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.2, outlier.shape = NA) +
    theme_minimal() +
    labs(title = paste("PC1 by", var), y = "PC1", x = var) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
})

# For PC2
violin_plots_PC2 <- lapply(variables_to_plot, function(var) {
  ggplot(pca_merged, aes_string(x = var, y = "PC2", fill = var)) +
    geom_violin(trim = FALSE) +
    geom_boxplot(width = 0.2, outlier.shape = NA) +
    theme_minimal() +
    labs(title = paste("PC2 by", var), y = "PC2", x = var) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
})
# View all PC1 violin plots
for (p in violin_plots_PC1) {
  print(p)
}

# View all PC2 violin plots
for (p in violin_plots_PC2) {
  print(p)
}
long_violin_data <- pca_merged %>%
  pivot_longer(
    cols = all_of(variables_to_plot),
    names_to = "Variable",
    values_to = "Value"
  )
# Variables (only categorical)
variables_to_plot <- c("Group", "Tissue", "Sex", "WHO_Grade")

# Pivot longer
long_violin_data <- pca_merged %>%
  pivot_longer(
    cols = all_of(variables_to_plot),
    names_to = "Variable",
    values_to = "Value"
  )
ggplot(long_violin_data, aes(x = Variable, y = PC1, fill = Value)) +
  geom_violin(scale = "width", trim = FALSE) +
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  theme_minimal() +
  labs(
    title = "PC1 Distribution across Variables",
    x = "Variables",
    y = "PC1 Value"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
library(limma)
library(edgeR)

# Make sure we are using QCed data
counts <- assay(geo_data_qc)

# Replace NA with 0 if any remain
counts[is.na(counts)] <- 0

# Make DGEList
dge <- DGEList(counts = counts)

# Normalize
dge <- calcNormFactors(dge)

# Design matrix: model Group and adjust for Patient_ID
meta <- as.data.frame(colData(geo_data_qc))

# Create design matrix
design <- model.matrix(~ 0 + Group + Patient_ID, data = meta)
# 0 + Group = no intercept (compare groups directly)

# Now voom
v <- voom(dge, design, plot = TRUE)
colnames(design)
# voom-normalized expression
logCPM_voom <- v$E

# Run PCA
pca_voom <- prcomp(t(logCPM_voom), scale. = TRUE)

# Get metadata ready
pca_voom_df <- as.data.frame(pca_voom$x)
pca_voom_df$Sample_ID <- rownames(pca_voom_df)

meta_pca <- as.data.frame(colData(geo_data_qc))
meta_pca$Sample_ID <- rownames(meta_pca)

# Merge
pca_voom_merged <- left_join(pca_voom_df, meta_pca, by = "Sample_ID")
library(ggplot2)

ggplot(pca_voom_merged, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "PCA after voom normalization", x = "PC1", y = "PC2") +
  theme_minimal()
library(limma)

# Fit linear model
fit <- lmFit(v, design)

# Make contrast: Seizure vs Control
# (Assuming GroupSeizure and GroupControl are the names from design)
contrast_matrix <- makeContrasts(
  Seizure_vs_Control = GroupSeizure - GroupControl,
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# View summary
summary(decideTests(fit2))
# Correct design (Group only)
design <- model.matrix(~ 0 + Group, data = meta)

# Fit linear model
fit <- lmFit(v, design)

# Make contrast
contrast_matrix <- makeContrasts(
  Seizure_vs_Control = GroupSeizure - GroupControl,
  levels = design
)

# Apply contrast and eBayes
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# View summary
summary(decideTests(fit2))
# 1. Redefine correct design matrix
design <- model.matrix(~ 0 + Group, data = meta)

# 2. Redo voom
v <- voom(dge, design, plot = TRUE)

# 3. Refit model
fit <- lmFit(v, design)

# 4. Set contrast
contrast_matrix <- makeContrasts(
  Seizure_vs_Control = GroupSeizure - GroupControl,
  levels = design
)

# 5. Apply contrast and eBayes
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# 6. Now safe to extract DE genes, plot volcano, etc.
# Use updated voom-normalized logCPM
logCPM_voom <- v$E

# Perform PCA
pca_voom <- prcomp(t(logCPM_voom), scale. = TRUE)
# Create PCA dataframe
pca_voom_df <- as.data.frame(pca_voom$x)
pca_voom_df$Sample_ID <- rownames(pca_voom_df)

# Get metadata
meta_pca <- as.data.frame(colData(geo_data_qc))
meta_pca$Sample_ID <- rownames(meta_pca)

# Merge PCA scores with metadata
pca_voom_merged <- left_join(pca_voom_df, meta_pca, by = "Sample_ID")
library(ggplot2)

ggplot(pca_voom_merged, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3) +
  labs(
    title = "PCA after Corrected voom Normalization",
    x = "PC1",
    y = "PC2"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
library(ggrepel)

ggplot(pca_voom_merged, aes(x = PC1, y = PC2, color = Group, label = Sample_ID)) +
  geom_point(size = 3) +
  labs(
    title = "PCA with Sample IDs (Post-voom)",
    x = "PC1",
    y = "PC2"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
library(edgeR)
library(limma)
library(ggplot2)
library(ggrepel)

run_dge_and_volcano <- function(segment = NULL, tissue = NULL, combined = FALSE, save_dir = "DE_Results") {
  
  # Create output directory if doesn't exist
  if (!dir.exists(save_dir)) dir.create(save_dir)
  
  # Subset samples
  if (combined) {
    if (tissue == "Cortex") {
      selected_samples <- pca_merged %>% filter(Tissue == "Cortex") %>% pull(Sample_ID)
    } else if (tissue == "Tumour") {
      selected_samples <- pca_merged %>% filter(Tissue == "Tumour") %>% pull(Sample_ID)
    }
  } else {
    selected_samples <- pca_merged %>%
      filter(Segment == segment, Tissue == tissue) %>%
      pull(Sample_ID)
  }
  
  if (length(selected_samples) < 3) {
    message(paste("Skipping:", segment, tissue, "- not enough samples"))
    return(NULL)
  }
  
  # Subset counts
  subset_counts <- assay(geo_data_qc)[, selected_samples, drop = FALSE]
  subset_counts[is.na(subset_counts)] <- 0
  
  # Subset metadata
  subset_meta <- meta[match(selected_samples, meta$Sample_ID), ]
  
  # Build DGEList
  dge <- DGEList(counts = subset_counts)
  dge <- calcNormFactors(dge)
  
  # Design matrix (Group only)
  design <- model.matrix(~ 0 + Group, data = subset_meta)
  
  # Voom
  v <- voom(dge, design, plot = FALSE)
  
  # Fit model
  fit <- lmFit(v, design)
  
  # Contrast
  contrast_matrix <- makeContrasts(
    Seizure_vs_Control = GroupSeizure - GroupControl,
    levels = design
  )
  
  fit2 <- contrasts.fit(fit, contrast_matrix)
  fit2 <- eBayes(fit2)
  
  # DE results
  de_results <- topTable(fit2, coef = "Seizure_vs_Control", number = Inf, adjust.method = "BH")
  de_results$Gene <- rownames(de_results)
  
  # Volcano Plot Setup
  de_results$Significance <- ifelse(de_results$adj.P.Val < 0.05 & abs(de_results$logFC) > 1, "Significant", "Not Significant")
  
  # Label top 10 significant genes by adjusted p-value
  top10_genes <- de_results %>% arrange(adj.P.Val) %>% head(10)
  
  # Volcano Plot
  volcano <- ggplot(de_results, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(color = Significance, size = -log10(adj.P.Val)), alpha = 0.7) +
    scale_color_manual(values = c("Significant" = "red", "Not Significant" = "grey")) +
    geom_text_repel(data = top10_genes, aes(label = Gene), size = 3, max.overlaps = 50) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
    theme_minimal() +
    labs(
      title = ifelse(combined, paste("Volcano Plot:", tissue), paste("Volcano Plot:", tissue, segment)),
      x = "log2 Fold Change (Seizure vs Control)",
      y = "-log10 Adjusted P-Value"
    ) +
    theme(plot.title = element_text(hjust = 0.5))
  
  # Save Volcano Plot
  plot_name <- ifelse(combined, paste0(save_dir, "/", tissue, "_All_Volcano.pdf"),
                      paste0(save_dir, "/", tissue, "_", segment, "_Volcano.pdf"))
  ggsave(plot_name, plot = volcano, width = 8, height = 6)
  
  # Save DE results
  csv_name <- ifelse(combined, paste0(save_dir, "/", tissue, "_All_DEG.csv"),
                     paste0(save_dir, "/", tissue, "_", segment, "_DEG.csv"))
  write.csv(de_results, file = csv_name, row.names = FALSE)
  
  return(de_results)
}
# List of segments
segments_list <- list(
  list(segment = "Immune", tissue = "Cortex"),
  list(segment = "GFAP", tissue = "Cortex"),
  list(segment = "DNA", tissue = "Cortex"),
  list(segment = "Immune", tissue = "Tumour"),
  list(segment = "Meningioma", tissue = "Tumour")
)

# Store results
dge_results_list <- list()

# Loop over each segment
for (seg in segments_list) {
  result <- run_dge_and_volcano(segment = seg$segment, tissue = seg$tissue, combined = FALSE)
  dge_results_list[[paste(seg$tissue, seg$segment, sep = "_")]] <- result
}

# Now for combined Cortex
dge_results_list[["Cortex_All"]] <- run_dge_and_volcano(tissue = "Cortex", combined = TRUE)

# Now for combined Tumour
dge_results_list[["Tumour_All"]] <- run_dge_and_volcano(tissue = "Tumour", combined = TRUE)
result <- run_dge_and_volcano(tissue = "Cortex", combined = TRUE)
head(result)
list.files("DE_Results", pattern = "Cortex_All_Volcano.pdf", full.names = TRUE)
dge_results_list[["Tumour_All"]] <- run_dge_and_volcano(tissue = "Tumour", combined = TRUE)
result <- run_dge_and_volcano(tissue = "Tumour", combined = TRUE)
head(result)
list.files("DE_Results", pattern = "Tumour_All_Volcano.pdf", full.names = TRUE)






library(openxlsx)
library(clusterProfiler) # gene-set enrichment
library(org.Hs.eg.db)    # human annotation
meta <- read.xlsx("metadata0.xlsx") 
str(meta)
pkc_file  <- "Hs_R_NGS_WTA_v1.0.pkc"
dcc_files <- list.files("path/to/dcc_folder", pattern="\\.dcc$", full.names=TRUE)
pkc <- read_delim(pkc_file, delim="\t", comment="#")
names(pkc)
# 2a) Peek at the first few lines to see the delimiter/format
lines <- readLines(pkc_file, n = 10)
cat(lines, sep = "\n")
# 2b) Try with the guessed delimiter (here commas):
library(readr)
pkc <- read_delim(pkc_file,
                  delim = ",",       # change to "\t" or "|" if needed
                  comment = "#",
                  show_col_types = FALSE)
str(pkc)               # confirm you now have columns like RTS_ID, TargetName, Module, Negative
# install.packages("jsonlite")  # if you don’t already have it
library(jsonlite)

# 1) Peek at the first few lines to confirm it’s JSON
raw_lines <- readLines(pkc_file, n = 20)
cat(raw_lines, sep = "\n")
# 2) Read the entire file in and parse it
#    (for large JSON, stream_in can be faster; see below)
json_txt <- paste(raw_lines, collapse = "\n")
# but if the file is huge, better to stream:
# pkc_json <- stream_in(file(pkc_file))
pkc_json <- fromJSON(txt = paste(readLines(pkc_file), collapse = "\n"))

# 3) Inspect its structure
str(pkc_json)
# Look for something like $ProbeSet, $ProbeList, or $Probes
# 4) Extract the ProbeSet data frame
pkc_df <- pkc_json$ProbeSet
head(pkc_df)
# 1) Read all lines, find where the JSON object begins
all_lines <- readLines(pkc_file)
json_start <- which(grepl("^\\s*\\{", all_lines))[1]
json_start
# should print the line number where the first “{” appears
# A) Collapse all lines into one JSON string (the missing newline is harmless)
json_txt <- paste(all_lines, collapse = "\n")

# B) Parse the JSON
library(jsonlite)
pkc_json <- fromJSON(json_txt)

# C) List its names and a shallow structure
names(pkc_json)
str(pkc_json, max.level = 2)
# 1) Inspect how CodeClass labels negatives
tc <- pkc_json$Targets
table(tc$CodeClass)
# → Look for the label used for negatives (e.g. "Negative", "NegativeControl", etc.)

# 2) Subset to only negative‐control rows
neg_rows <- tc$CodeClass == "Negative"    # adjust if your table shows a different label
neg_targets <- tc[neg_rows, ]

# 3) Flatten their RTS IDs into one vector
neg_probes <- unlist(neg_targets$Probes)
length(neg_probes)  # how many negative probes
head(neg_probes)

# 4) Remove those rows from your counts matrix
#    (assuming rownames(counts_mat) are RTS IDs)
counts_mat_filtered <- counts_mat[!rownames(counts_mat) %in% neg_probes, ]
dim(counts_mat)           # before
dim(counts_mat_filtered)  # after
# 1) Find the row with Negative01
neg_rows <- tc$CodeClass == "Negative01"
table(neg_rows)
# should show 1 TRUE

# 2) Extract that one row
neg_targets <- tc[neg_rows, ]
str(neg_targets)
# Inspect its Probes list-column:
length(neg_targets$Probes)       # should be 1
length(neg_targets$Probes[[1]])  # number of negative probes
head(neg_targets$Probes[[1]])

# 3) Flatten into a character vector
neg_probes <- neg_targets$Probes[[1]]
length(neg_probes)  # e.g. ~200

# 4) Remove from your counts matrix
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[!rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)

# 5) Quick sanity check
dim_before; dim_after
# dim_after[1] should ≃ dim_before[1] - length(neg_probes)
# function to read one DCC into a named vector
read_dcc <- function(f){
  hdr   <- readLines(f, n = grep("^ProbeName", readLines(f)) - 1)
  df    <- read.csv(f, skip = length(hdr), header = TRUE, stringsAsFactors = FALSE)
  setNames(df$Count, df$ProbeName)
}

# read them all and column-bind
counts_list  <- lapply(dcc_files, read_dcc)
counts_mat    <- do.call(cbind, counts_list)
colnames(counts_mat) <- gsub("\\.dcc$", "", basename(dcc_files))

dim(counts_mat)  # genes × ROIs
library(tools)  # for file_path_sans_ext()

# 1) Read each .dcc into a named vector
counts_list <- lapply(dcc_files, function(f){
  lines <- readLines(f)
  hln   <- grep("^ProbeName", lines)[1]
  df    <- read.csv(f, skip = hln - 1, header = TRUE, stringsAsFactors = FALSE)
  # make sure the columns are named exactly:
  if (!all(c("ProbeName","Count") %in% colnames(df))) {
    stop("Expected columns ProbeName and Count in ", f)
  }
  vec <- setNames(df$Count, df$ProbeName)
  vec
})
# name each element by the sample ID (file base)
names(counts_list) <- file_path_sans_ext(basename(dcc_files))

# 2) Find genes common to all samples
common_genes <- Reduce(intersect, lapply(counts_list, names))

# 3) Build the matrix
counts_mat <- do.call(cbind, lapply(counts_list, function(v) v[common_genes]))
# ensure rownames and colnames are set
rownames(counts_mat) <- common_genes
colnames(counts_mat) <- names(counts_list)

# 4) Confirm dimensions
dim(counts_mat)  # should be (#common_genes) × (#your DCC files)
# A) How many DCC files are we pointing at?
length(dcc_files)
# should be >1
# Option A: change into your folder
setwd("/full/path/to/your/dcc_folder")
# then:
dcc_files <- list.files(pattern="\\.dcc$", full.names=TRUE)
# 1) Specify the folder where your .dcc files live
dcc_dir <- "DCC-20250407"   # ← EDIT this to your actual folder path

# 2) List all .dcc files there
dcc_files <- list.files(dcc_dir,
                        pattern = "\\.dcc$",
                        full.names = TRUE)

# 3) Check you’ve found them:
print(dcc_files)
length(dcc_files)   # should be > 0

# 4) Now proceed to read them in:
library(tools)  # for file_path_sans_ext()
counts_list <- lapply(dcc_files, function(f){
  lines <- readLines(f)
  hln   <- grep("^ProbeName", lines)[1]
  df    <- read.csv(f, skip = hln - 1, header = TRUE, stringsAsFactors = FALSE)
  setNames(df$Count, df$ProbeName)
})
names(counts_list) <- file_path_sans_ext(basename(dcc_files))

# 5) Build your count matrix
common_genes <- Reduce(intersect, lapply(counts_list, names))
counts_mat   <- do.call(cbind, lapply(counts_list, `[`, common_genes))
rownames(counts_mat) <- common_genes
colnames(counts_mat) <- names(counts_list)

# 6) Confirm
dim(counts_mat)   # genes × ROIs
# Pick the first file
f1 <- dcc_files[1]

# Read and print the first 50 lines so you can see the header
lines1 <- readLines(f1, n = 50)
cat(lines1, sep = "\n")
# Point at one example file
f1 <- dcc_files[1]

# 1) Read all lines and locate the header
all1       <- readLines(f1)
header_idx <- grep("<Code_Summary>", all1)[1]
header_idx
cat(all1[header_idx], "\n")
# → this prints e.g. "ProbeName,RTS_ID,Count,..." (and tells you the line number)

# 2) Use that index to import the table
df1 <- read.csv(f1,
                skip   = header_idx - 1,
                header = TRUE,
                stringsAsFactors = FALSE,
                check.names = FALSE)
colnames(df1)
# confirm you see at least: "ProbeName", "RTS_ID", "Count"

# 3) Now rebuild counts_list using that same header index
library(tools)
counts_list <- lapply(dcc_files, function(f){
  df <- read.csv(f,
                 skip   = header_idx - 1,
                 header = TRUE,
                 stringsAsFactors = FALSE,
                 check.names = FALSE)
  setNames(df$Count, df$ProbeName)
})
names(counts_list) <- file_path_sans_ext(basename(dcc_files))

# 4) Build your count matrix
common_genes <- Reduce(intersect, lapply(counts_list, names))
counts_mat   <- do.call(cbind, lapply(counts_list, `[`, common_genes))
rownames(counts_mat) <- common_genes
colnames(counts_mat) <- names(counts_list)

# 5) Quick check
dim(counts_mat)   # genes × ROIs

# 6) Finally remove negative probes
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[ ! rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)
dim_before[1] - dim_after[1]  # should equal length(neg_probes), e.g. 9
# 1) Function to read one .dcc’s counts from its <Code_Summary> section
read_dcc <- function(f){
  lines <- readLines(f)
  start <- grep("<Code_Summary>", lines)[1]
  end   <- grep("</Code_Summary>", lines)[1]
  # grab only the lines between the tags
  cs    <- lines[(start+1):(end-1)]
  # parse as CSV with no header
  df    <- read.csv(text = cs,
                    header = FALSE,
                    stringsAsFactors = FALSE)
  colnames(df) <- c("ProbeName","Count")
  # return a named vector
  setNames(df$Count, df$ProbeName)
}

# 2) Point at your folder and list the .dccs
dcc_dir   <- "DCC-20250407"   # ⬅ EDIT this
dcc_files <- list.files(dcc_dir,
                        pattern   = "\\.dcc$",
                        full.names = TRUE)
length(dcc_files)  # should be >0

# 3) Read them all into a list of named vectors
library(tools)  # for file_path_sans_ext()
counts_list <- lapply(dcc_files, read_dcc)
names(counts_list) <- file_path_sans_ext(basename(dcc_files))

# 4) Build a count‐matrix of genes (probes) × ROIs
common_genes <- Reduce(intersect, lapply(counts_list, names))
counts_mat   <- do.call(cbind,
                        lapply(counts_list, function(v) v[common_genes]))
rownames(counts_mat) <- common_genes
colnames(counts_mat) <- names(counts_list)

# 5) Quick sanity check
dim(counts_mat)   # e.g. ~18676 × #ROIs
# 1) Make sure you’ve pointed at your folder
dcc_files <- list.files(dcc_dir, pattern="\\.dcc$", full.names=TRUE)
length(dcc_files)  # must be > 0

# 2) A robust reader that grabs every “RTSxxxxx,count” line
read_dcc2 <- function(f){
  lines <- readLines(f)
  # grab only those lines that start with RTS
  rtlines <- grep("^RTS", lines, value=TRUE)
  # split on comma into a 2-col matrix
  m <- do.call(rbind, strsplit(rtlines, ","))
  # col1 = probe ID, col2 = count
  setNames(as.integer(m[,2]), m[,1])
}

# 3) Read all your .dccs
library(tools)
counts_list <- lapply(dcc_files, read_dcc2)
names(counts_list) <- file_path_sans_ext(basename(dcc_files))

# 4) Check each has the same length
lengths <- sapply(counts_list, length)
table(lengths)
# You should see one value (e.g. 18676) repeated for all samples

# 5) Build your count matrix
common_genes <- Reduce(intersect, lapply(counts_list, names))
length(common_genes)   # should match the length you saw above
counts_mat <- do.call(cbind,
                      lapply(counts_list, function(v) v[common_genes]))
rownames(counts_mat) <- common_genes
colnames(counts_mat) <- names(counts_list)

# 6) Sanity check
dim(counts_mat)  # genes × ROIs

# 7) Remove the negative‐control probes
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[!rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)
# confirm you dropped exactly length(neg_probes):
dim_before[1] - dim_after[1]  # should equal length(neg_probes), e.g. 9
# 1) Collect the full set of probe IDs across all ROIs
all_probes <- sort(unique(unlist(lapply(counts_list, names))))
length(all_probes)  # should be ~18,600

# 2) Initialize a zero matrix: rows = all_probes, cols = samples
counts_mat <- matrix(
  0,
  nrow = length(all_probes),
  ncol = length(counts_list),
  dimnames = list(all_probes, names(counts_list))
)

# 3) Fill in each column from your list of named vectors
for(i in seq_along(counts_list)){
  this_sample <- counts_list[[i]]
  counts_mat[names(this_sample), i] <- this_sample
}

# 4) Quick sanity check
dim(counts_mat)  
# → should now show something like 18676 × 88 (genes × ROIs)

# 5) Now drop the negative-control probes
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[ ! rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)

# 6) Confirm you dropped exactly length(neg_probes)
dim_before[1] - dim_after[1]  # should equal length(neg_probes), e.g. 9
# 1) How many negatives do you have?
length(neg_probes)  
# should be 9

# 2) How many of those actually are in your matrix?
sum(neg_probes %in% rownames(counts_mat))

# 3) Which ones didn’t match?
setdiff(neg_probes, rownames(counts_mat))

# 4) Peek at the start of your rownames to see their exact format
head(rownames(counts_mat), 20)
# A) Print out the contents
neg_probes
# B) Check its structure/type
str(neg_probes)
# 1) Re‐subset the Targets table for Negative01
neg_targets <- pkc_json$Targets[ pkc_json$Targets$CodeClass=="Negative01", ]

# 2) Pull out only the RTS_ID column as a character vector
neg_probes <- as.character(neg_targets$RTS_ID)
length(neg_probes)            # should be 9

# 3) Check how many of those are in your counts matrix
sum(neg_probes %in% rownames(counts_mat))  

# 4) Drop them
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[ ! rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)

# 5) Confirm you dropped exactly 9
dim_before[1] - dim_after[1]    # should print 9
# 1) Point at the full Targets table
tc <- pkc_json$Targets

# 2) Subset the one “Negative01” row
neg_targets <- tc[ tc$CodeClass == "Negative01", ]

# 3) Extract its probes vector
neg_probes <- neg_targets$Probes[[1]]
length(neg_probes)    # should be 9

# 4) (Optional) peek at a few
head(neg_probes)

# 5) How many of those are in your count‐matrix?
sum(neg_probes %in% rownames(counts_mat))  # should be 9

# 6) Drop them
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[ ! rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)
# 1) Grab the data.frame of negative probes
neg_df <- neg_targets$Probes[[1]]

# 2) Extract just the RTS_ID vector
neg_probes <- as.character(neg_df$RTS_ID)
length(neg_probes)            # should be 9

# 3) Check how many match your matrix rows
sum(neg_probes %in% rownames(counts_mat))  # should now be 9
intersect(neg_probes, rownames(counts_mat))

# 4) Drop them
dim_before <- dim(counts_mat)
counts_mat <- counts_mat[ ! rownames(counts_mat) %in% neg_probes, ]
dim_after  <- dim(counts_mat)

# 5) Confirm removal
dim_before[1] - dim_after[1]    # should print 9

# 7) Confirm you removed exactly 9
dim_before[1] - dim_after[1]  # should print 9

library(edgeR)

# A) attach your sample metadata (make sure Sample_ID matches your colnames)
dge <- DGEList(counts = counts_mat,
               samples = meta)

# B) compute log-CPM (with a small prior to avoid −Inf)
logCPM <- cpm(dge, log = TRUE, prior.count = 1)

# C) check dimensions
dim(logCPM)  # probes × ROIs
# peek at the distribution
boxplot(logCPM, las=2, main="logCPM per ROI")
# A) define filter
keep_g <- rowSums(logCPM > 1) >= 0.1 * ncol(logCPM)

# B) how many genes pass?
sum(keep_g)
length(keep_g) - sum(keep_g)  # how many were removed

# C) subset
dge <- dge[keep_g, , keep.lib.sizes = FALSE]
dim(dge)  # new (filtered) probes × ROIs
# A) compute normalization factors
dge <- calcNormFactors(dge)

# B) set up design (here Seizure vs Control across all segments)
design_all <- model.matrix(~0 + dge$samples$Group)
colnames(design_all) <- levels(dge$samples$Group)

# C) voom transformation + trend plot
library(limma)
v <- voom(dge, design_all, plot = TRUE)
# 1) Mean–variance scatter (voom output)
library(matrixStats)
means <- rowMeans(v$E)
vars  <- rowVars(v$E)
df_mv <- data.frame(Mean = means, Variance = vars)

ggplot(df_mv, aes(Mean, Variance)) +
  geom_point(alpha = 0.3, size = 0.5) +
  theme_minimal() +
  labs(title = "Mean vs Variance (post-voom)",
       x = "Mean log-CPM", y = "Variance")
# 2) Which genes are the top outliers by variance?
top20 <- order(vars, decreasing = TRUE)[1:20]
data.frame(
  Gene = rownames(v$E)[top20],
  Mean = round(means[top20], 2),
  Variance = round(vars[top20], 2)
)
# 3) Check your sample‐level normalization factors
hist(dge$samples$norm.factors,
     main = "TMM Normalization Factors",
     xlab = "norm.factors")
summary(dge$samples$norm.factors)
# 4) Multi‐dimensional scaling to spot sample outliers
plotMDS(dge, col = as.numeric(factor(dge$samples$Group)),
        labels = dge$samples$Sample_ID,
        main = "MDS Plot (by Group)")
legend("topright", legend = levels(dge$samples$Group),
       col = seq_along(levels(dge$samples$Group)), pch = 16)
# 1) Build a master annotation table from your pkc_json$Targets
tc <- pkc_json$Targets

# for each Target (row), pull out its Probes data.frame and add the DisplayName
annot_list <- lapply(seq_len(nrow(tc)), function(i){
  df <- tc$Probes[[i]]           # the per-probe table
  df$Symbol    <- tc$DisplayName[i]  # gene name
  df$CodeClass <- tc$CodeClass[i]    # endogenous vs negative
  df                               # return enriched df
})

# combine into one data.frame
annot_df <- do.call(rbind, annot_list)

# keep only the columns we care about
annot_df <- annot_df[, c("RTS_ID", "Symbol", "CodeClass")]

# quick check
head(annot_df)
table(annot_df$CodeClass)
# A) Grab your Targets list
tc <- pkc_json$Targets

# B) Count how many probes each Target has
probe_counts <- sapply(tc$Probes, nrow)

# C) Build a single data.frame
annot_df <- data.frame(
  RTS_ID    = unlist(lapply(tc$Probes, function(df) df$RTS_ID)),
  Symbol    = rep(tc$DisplayName, probe_counts),
  CodeClass = rep(tc$CodeClass, probe_counts),
  stringsAsFactors = FALSE
)

# D) Quick checks
head(annot_df)
table(annot_df$CodeClass)  # should show “Endogenous01” and “Negative01”
nrow(annot_df)             # ≃ total probes (e.g. ~18815)

# E) Now annotate your DGEList
dge$genes <- data.frame(
  Symbol    = annot_df$Symbol[match(rownames(dge), annot_df$RTS_ID)],
  CodeClass = annot_df$CodeClass[match(rownames(dge), annot_df$RTS_ID)],
  stringsAsFactors = FALSE
)

# F) Check annotation success
sum(is.na(dge$genes$Symbol))    # ideally 0 or very small
head(dge$genes)
# 1) Grab your Targets list
tc <- pkc_json$Targets

# 2) Build a named vector: names = RTS_ID, values = gene symbol
probe_to_symbol <- setNames(
  # repeat each DisplayName once per probe in that target
  rep(tc$DisplayName, times = sapply(tc$Probes, nrow)),
  # flatten all the RTS_IDs in the same order
  unlist(lapply(tc$Probes, function(df) df$RTS_ID))
)

# 3) Quick sanity checks
length(probe_to_symbol)      # should be ~ row count of counts_mat before filtering
head(probe_to_symbol)        # e.g. RTS0039333 → "RNF14"
sum(duplicated(names(probe_to_symbol)))  # ideally 0

# 4) Annotate your DGEList
#    (assuming 'dge' already exists)
dge$genes <- data.frame(
  Symbol = probe_to_symbol[rownames(dge)]
)

# 5) How many got mapped?
sum(is.na(dge$genes$Symbol)) # should be 0 or very small
# 6) Peek at the first few
head(dge$genes)
library(ggplot2)
library(matrixStats)

# compute per-gene mean & variance
means <- rowMeans(v$E)
vars  <- rowVars(v$E)
df_mv <- data.frame(Mean = means, Variance = vars)

# scatter with a smooth loess trend
ggplot(df_mv, aes(Mean, Variance)) +
  geom_point(alpha = 0.2, size = 0.5) +
  geom_smooth(method="loess", span=0.5, color="blue") +
  labs(title="Mean–Variance Trend (voom)", x="Mean logCPM", y="Variance") +
  theme_minimal()
# grab the 20 highest–variance genes
top20 <- order(vars, decreasing=TRUE)[1:20]
outliers <- data.frame(
  Gene   = rownames(v$E)[top20],
  Mean   = round(means[top20], 2),
  Variance = round(vars[top20], 2)
)
print(outliers)
# 1) Make sure your probe→symbol map exists (from previous step)
#    probe_to_symbol should be a named vector: names = RTS_ID, values = gene symbol
head(probe_to_symbol)

# 2) Add a Symbol column to your outliers table
outliers$Symbol <- probe_to_symbol[ outliers$Gene ]

# 3) Check for any missing mappings
sum(is.na(outliers$Symbol))  # ideally 0

# 4) View your outliers with gene names
print(outliers)
# 1) Run voom with robust=TRUE to downweight extreme variances
v_robust <- voom(dge,
                 design,
                 plot = TRUE,    # draws the mean–variance trend
                 robust = TRUE)

# 2) (Optional) compare original vs robust in one figure
#    extract mean & variance estimates
orig_mv <- data.frame(Mean = v$Amean, Var = 1/v$weights)
rob_mv  <- data.frame(Mean = v_robust$Amean, Var = 1/v_robust$weights)

library(ggplot2)
ggplot() +
  geom_smooth(data=orig_mv, aes(Mean, Var), method="loess", span=0.5, linetype="dashed") +
  geom_smooth(data=rob_mv,  aes(Mean, Var), method="loess", span=0.5, color="blue") +
  labs(title="Mean–Variance: original (dashed) vs robust (blue)",
       x="Mean logCPM", y="Variance") +
  theme_minimal()
library(limma)

# 1) Run voomWithQualityWeights
v_qw <- voomWithQualityWeights(
  dge,
  design,
  plot = TRUE    # will draw the mean–variance trend, down‐weighted
)

# 2) (Optional) overlay the original voom() trend for comparison
#    first get original v (you ran voom(dge,design) earlier)
orig_mv <- data.frame(Mean = v$Amean, Var = 1/v$weights)
qw_mv   <- data.frame(Mean = v_qw$Amean, Var = 1/v_qw$weights)

library(ggplot2)
ggplot() +
  geom_smooth(data=orig_mv, aes(Mean, Var), method="loess", span=0.5,
              linetype="dashed", se=FALSE) +
  geom_smooth(data=qw_mv,   aes(Mean, Var), method="loess", span=0.5,
              color="blue", se=FALSE) +
  labs(title="Mean–Variance: original (dashed) vs voomWithQualityWeights (blue)",
       x="Mean logCPM", y="Variance") +
  theme_minimal()
# 1) Re-create your design so it matches exactly the dge object at hand
design <- model.matrix(~ 0 + Group, data = dge$samples)
colnames(design) <- levels(dge$samples$Group)

# sanity check: number of rows in 'design' should equal number of samples
stopifnot(nrow(design) == ncol(dge))

# 2) Now run voomWithQualityWeights
library(limma)
v_qw <- voomWithQualityWeights(
  dge,
  design,
  plot = TRUE    # draws the mean–variance trend, down‐weighted
)

# 3) (Optional) compare to your original voom
orig_mv <- data.frame(Mean = v$Amean, Var = 1/v$weights)
qw_mv   <- data.frame(Mean = v_qw$Amean, Var = 1/v_qw$weights)

library(ggplot2)
ggplot() +
  geom_smooth(data=orig_mv, aes(Mean, Var), method="loess", span=0.5,
              linetype="dashed", se=FALSE) +
  geom_smooth(data=qw_mv,   aes(Mean, Var), method="loess", span=0.5,
              color="blue", se=FALSE) +
  labs(title="Original (dashed) vs QualityWeights (blue)",
       x="Mean logCPM", y="Variance") +
  theme_minimal()
# 1) Recompute the plain voom (no plotting)
library(limma)
v  <- voom(dge, design, plot = FALSE)

# 2) Recompute the quality-weighted voom
v_qw <- voomWithQualityWeights(dge, design, plot = FALSE)

# 3) Build the comparison data.frames
orig_mv <- data.frame(
  Mean = v$Amean,
  Var  = 1 / v$weights
)
qw_mv <- data.frame(
  Mean = v_qw$Amean,
  Var  = 1 / v_qw$weights
)

# 4) Overlay them with ggplot2
library(ggplot2)
ggplot() +
  geom_smooth(
    data     = orig_mv,
    aes(x = Mean, y = Var),
    method   = "loess",
    span     = 0.5,
    linetype = "dashed",
    se       = FALSE
  ) +
  geom_smooth(
    data   = qw_mv,
    aes(x = Mean, y = Var),
    method = "loess",
    span   = 0.5,
    color  = "blue",
    se     = FALSE
  ) +
  labs(
    title = "Mean–Variance: original (dashed) vs quality-weighted (blue)",
    x     = "Mean logCPM",
    y     = "Variance"
  ) +
  theme_minimal()
# 1) Recompute plain voom and quality‐weighted voom without plotting
library(limma)
v     <- voom(dge,        design, plot = FALSE)
v_qw  <- voomWithQualityWeights(dge, design, plot = FALSE)

# 2) Compute per‐gene mean & variance from the voom‐transformed E matrices
library(matrixStats)
orig_mv <- data.frame(
  Mean     = v$Amean,
  Variance = rowVars(v$E)
)
qw_mv <- data.frame(
  Mean     = v_qw$Amean,
  Variance = rowVars(v_qw$E)
)

# 3) Overlay the mean–variance trends
library(ggplot2)
ggplot() +
  geom_point(data = orig_mv, aes(Mean, Variance), color = "grey70", alpha = 0.3, size = 0.5) +
  geom_smooth(data = orig_mv, aes(Mean, Variance), method = "loess", span = 0.5,
              linetype = "dashed", se = FALSE) +
  geom_smooth(data = qw_mv,  aes(Mean, Variance), method = "loess", span = 0.5,
              color = "blue", se = FALSE) +
  labs(title = "Mean–Variance: original (dashed) vs quality‐weighted (blue)",
       x = "Mean logCPM", y = "Variance") +
  theme_minimal()

# 4) Proceed with the weighted fit
fit_qw <- lmFit(v_qw, design)
fit_qw <- eBayes(fit_qw)
# 1) Inspect what’s in v
str(v)
# you should see v$E as an (ngenes × nsamples) matrix

# 2) Build orig_mv from v$E
library(matrixStats)
orig_mv <- data.frame(
  Mean     = rowMeans(v$E),
  Variance = rowVars(v$E)
)

# 3) Do the same for your quality-weighted object v_qw
qw_mv <- data.frame(
  Mean     = rowMeans(v_qw$E),
  Variance = rowVars(v_qw$E)
)

# 4) Plot them together
library(ggplot2)
ggplot() +
  geom_point(data = orig_mv, aes(Mean, Variance),
             color="grey70", alpha=0.3, size=0.5) +
  geom_smooth(data = orig_mv, aes(Mean, Variance),
              method="loess", span=0.5,
              linetype="dashed", se=FALSE) +
  geom_smooth(data = qw_mv, aes(Mean, Variance),
              method="loess", span=0.5,
              color="blue", se=FALSE) +
  labs(title="Mean–Variance: original (dashed) vs quality-weighted (blue)",
       x="Mean logCPM", y="Variance") +
  theme_minimal()
fit_qw <- lmFit(v_qw, design)
fit_qw <- eBayes(fit_qw)
# -------------------------------
# PCA on quality‐weighted voom data
# -------------------------------
library(ggplot2)

# 1) Compute PCA
pca    <- prcomp(t(v_qw$E), scale. = TRUE)
scores <- as.data.frame(pca$x)
scores <- cbind(scores, dge$samples)

# 2) Scatter PC1 vs PC2 colored by key metadata
ggplot(scores, aes(PC1, PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2 by Group") +
  theme_minimal()

# repeat for other metadata if desired:
ggplot(scores, aes(PC1, PC2, color = Segment)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2 by Segment") +
  theme_minimal()
ggplot(scores, aes(PC1, PC2, color = Sex)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2 by Sex") +
  theme_minimal()
ggplot(scores, aes(PC1, PC2, color = WHO_Grade)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2 by WHO_Grade") +
  theme_minimal()
ggplot(scores, aes(PC1, PC2, color = Age)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2 by Age") +
  theme_minimal()
ggplot(scores, aes(PC1, PC2, color = Tissue)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2 by Tissue") +
  theme_minimal()
# -------------------------------
# Violin plots for PC1 & heatmap of PC‐metadata associations
# -------------------------------
library(pheatmap)

# 1) Violin of PC1 by Group
ggplot(scores, aes(Group, PC1)) +
  geom_violin(trim = TRUE) +
  geom_jitter(width = 0.2, size = 1) +
  labs(title = "Distribution of PC1 by Group") +
  theme_minimal()

# 2) Compute p‐values of PC1/PC2 vs covariates
cat_vars <- c("Group","Segment","Tissue","Patient_ID","Sex", "WHO_Grade")
num_vars <- c("Age","Area","Nuclei","LibrarySize")
pvals <- sapply(c(1,2), function(i){
  sapply(c(cat_vars, num_vars), function(v){
    dat <- scores
    if (v %in% cat_vars) {
      anova(lm(pca$x[,i] ~ dat[[v]]))$`Pr(>F)`[1]
    } else {
      cor.test(pca$x[,i], dat[[v]])$p.value
    }
  })
})
rownames(pvals) <- c(cat_vars, num_vars)
colnames(pvals) <- paste0("PC", 1:2)

# 3) Heatmap of –log10(p)
pheatmap(-log10(pvals),
         display_numbers = TRUE,
         main = "–log10(p) of PC vs metadata")
# 0) If you haven’t already, add LibrarySize to your DGE object:
dge$samples$LibrarySize <- colSums(dge$counts)

# 1) Re-compute PCA (so scores include the new column)
pca    <- prcomp(t(v_qw$E), scale. = TRUE)
scores <- as.data.frame(pca$x)
scores <- cbind(scores, dge$samples)

# 2) Inspect the classes of your covariates
cat_vars <- c("Group","Segment","Tissue","Patient_ID","Sex","WHO_Grade")
num_vars <- c("Age","Area","Nuclei","LibrarySize")
sapply(scores[, c(cat_vars, num_vars)], class)
# 1) Inspect column names in 'scores'
colnames(scores)
# 2) Adjust these to whatever your column names really are
cat_vars <- c("Group","Segment","Tissue","Patient_ID","Sex","WHO_Grade")
num_vars <- c("Age","Area","Nuclei._count","LibrarySize")  

# 3) Check their classes
sapply(scores[, c(cat_vars, num_vars)], class)
# 4) Example conversions
scores$`Nuclei._count` <- as.numeric(as.character(scores$`Nuclei _count`))
scores$LibrarySize     <- as.numeric(as.character(scores$LibrarySize))
# (and similarly for Age or Area if needed)
# 5) Build p-value matrix
pvals <- sapply(1:2, function(i){
  sapply(c(cat_vars, num_vars), function(v){
    if (v %in% cat_vars) {
      anova(lm(scores[[paste0("PC",i)]] ~ scores[[v]]))$`Pr(>F)`[1]
    } else {
      cor.test(scores[[paste0("PC",i)]], scores[[v]])$p.value
    }
  })
})
rownames(pvals) <- c(cat_vars, num_vars)
colnames(pvals) <- paste0("PC", 1:2)

# 6) Plot heatmap
library(pheatmap)
pheatmap(-log10(pvals), display_numbers=TRUE,
         main="–log10(p) of PC vs metadata")
# PCA scatter with points colored by Group and shaped by Segment
library(ggplot2)

ggplot(scores, aes(x = PC1, y = PC2, color = Group, shape = Segment)) +
  geom_point(size = 3) +
  labs(title = "PCA: PC1 vs PC2", x = "PC1", y = "PC2") +
  theme_minimal()
# Faceted PCA by Segment, colored by Group
ggplot(scores, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 2) +
  facet_wrap(~ Segment) +
  labs(title = "PCA by Segment (colored by Group)", x = "PC1", y = "PC2") +
  theme_minimal() +
  theme(legend.position = "bottom")
# PCA for Cortex Immune
ix_ci   <- dge$samples$Tissue == "Cortex" & dge$samples$Segment == "Immune"
expr_ci <- v_qw$E[, ix_ci]

pca_ci  <- prcomp(t(expr_ci), scale. = TRUE)
scores_ci <- as.data.frame(pca_ci$x)
scores_ci <- cbind(scores_ci, dge$samples[ix_ci, ])

library(ggplot2)
ggplot(scores_ci, aes(PC1, PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "Cortex Immune PCA", x = "PC1", y = "PC2") +
  theme_minimal()
# PCA for Tumour Immune
ix_ti   <- dge$samples$Tissue == "Tumour" & dge$samples$Segment == "Immune"
expr_ti <- v_qw$E[, ix_ti]

pca_ti  <- prcomp(t(expr_ti), scale. = TRUE)
scores_ti <- as.data.frame(pca_ti$x)
scores_ti <- cbind(scores_ti, dge$samples[ix_ti, ])

ggplot(scores_ti, aes(PC1, PC2, color = Group)) +
  geom_point(size = 3) +
  labs(title = "Tumour Immune PCA", x = "PC1", y = "PC2") +
  theme_minimal()
# 1) Define two new binary covariates in your PCA scores:
scores$CortexImmune <- factor(
  ifelse(scores$Tissue == "Cortex" & scores$Segment == "Immune", "Yes", "No")
)
scores$TumourImmune <- factor(
  ifelse(scores$Tissue == "Tumour" & scores$Segment == "Immune", "Yes", "No")
)

# 2) Update your covariate lists:
cat_vars2 <- c(cat_vars, "CortexImmune", "TumourImmune")
num_vars2 <- num_vars

# 3) Recompute the p-value matrix for PC1 & PC2:
pvals2 <- sapply(1:2, function(i){
  sapply(c(cat_vars2, num_vars2), function(v){
    if (v %in% cat_vars2) {
      anova(lm(scores[[paste0("PC",i)]] ~ scores[[v]]))$`Pr(>F)`[1]
    } else {
      cor.test(scores[[paste0("PC",i)]], scores[[v]])$p.value
    }
  })
})

rownames(pvals2) <- c(cat_vars2, num_vars2)
colnames(pvals2) <- paste0("PC", 1:2)

# 4) Draw the heatmap of –log10(p):
library(pheatmap)
pheatmap(
  -log10(pvals2),
  display_numbers = TRUE,
  main = "–log10(p) of PC vs metadata (incl. Cortex/Tumour Immune)"
)
# -------------------------------
# Segment‐wise Differential Expression
# -------------------------------
library(limma)
library(dplyr)

segments <- unique(dge$samples$Segment)

seg_DE <- lapply(segments, function(seg){
  # 1) subset samples
  idx      <- dge$samples$Segment == seg
  sub_dge  <- dge[, idx]
  
  # 2) create design matrix for Seizure vs Control
  design   <- model.matrix(~0 + Group, data = sub_dge$samples)
  colnames(design) <- levels(sub_dge$samples$Group)
  
  # 3) voom with quality weights
  v_seg    <- voomWithQualityWeights(sub_dge, design, plot = FALSE)
  
  # 4) fit linear model
  fit      <- lmFit(v_seg, design)
  cont     <- makeContrasts(Seizure - Control, levels = design)
  fit2     <- contrasts.fit(fit, cont)
  fit2     <- eBayes(fit2)
  
  # 5) extract all DE results with BH adjustment
  tt       <- topTable(fit2,
                       coef         = 1,
                       number       = Inf,
                       adjust.method= "BH")
  tt$Segment <- seg
  tt
})

# combine into one data.frame
seg_DE_df <- bind_rows(seg_DE)

# quick look at top 6 genes for Cortex Immune
seg_DE_df %>%
  filter(Segment == "Immune" & Tissue == "Cortex") %>%
  arrange(adj.P.Val) %>%
  head(6)
library(limma)
library(dplyr)

# 1) Build a data.frame of all Tissue×Segment combos
combos <- dge$samples %>%
  distinct(Tissue, Segment) %>%
  arrange(Tissue, Segment)

seg_DE_list <- list()

for(i in seq_len(nrow(combos))) {
  tis <- combos$Tissue[i]
  seg <- combos$Segment[i]
  message("Processing ", tis, " | ", seg)
  
  # subset samples
  idx     <- dge$samples$Tissue == tis & dge$samples$Segment == seg
  sub_sam <- dge$samples[idx, ]
  
  # skip if one of the groups is missing
  groups_present <- unique(sub_sam$Group)
  if(!all(c("Seizure","Control") %in% groups_present)) {
    message("  → skipping: only groups present = ", paste(groups_present, collapse=", "))
    next
  }
  
  sub_dge <- dge[, idx]
  
  # design for Seizure vs Control
  design <- model.matrix(~0 + Group, data = sub_dge$samples)
  colnames(design) <- levels(sub_dge$samples$Group)
  
  # voom with quality weights
  v_seg <- voomWithQualityWeights(sub_dge, design, plot = FALSE)
  
  # fit & contrasts
  fit   <- lmFit(v_seg, design)
  cont  <- makeContrasts(Seizure - Control, levels = design)
  fit2  <- contrasts.fit(fit, cont)
  fit2  <- eBayes(fit2)
  
  # extract
  tt <- topTable(
    fit2,
    coef          = 1,
    number        = Inf,
    adjust.method = "BH"
  )
  tt$Tissue  <- tis
  tt$Segment <- seg
  
  seg_DE_list[[paste(tis, seg, sep="_")]] <- tt
}

# combine
seg_DE_df <- bind_rows(seg_DE_list, .id = "Combo")

# peek at one, e.g. Cortex_Immune
seg_DE_df %>%
  filter(Combo == "Cortex_Immune") %>%
  arrange(adj.P.Val) %>%
  head(6)
seg_DE_list <- list()

for(i in seq_len(nrow(combos))) {
  tis <- combos$Tissue[i]
  seg <- combos$Segment[i]
  message("Processing ", tis, " | ", seg)
  
  # 1) Subset
  idx     <- dge$samples$Tissue == tis & dge$samples$Segment == seg
  sub_sam <- dge$samples[idx, ]
  
  # 2) Check groups
  gp <- droplevels(factor(sub_sam$Group))
  levs <- levels(gp)
  if(length(levs) < 2) {
    message("  → skipping: only one group present: ", levs)
    next
  }
  
  # 3) Sub‐DGEList
  sub_dge <- dge[, idx]
  sub_dge$samples$Group <- gp
  
  # 4) Design
  design <- model.matrix(~0 + Group, data = sub_dge$samples)
  colnames(design) <- levs
  
  # 5) Voom+weights
  v_seg <- voomWithQualityWeights(sub_dge, design, plot = FALSE)
  
  # 6) Fit
  fit   <- lmFit(v_seg, design)
  # build contrast string, e.g. "Seizures-Control"
  contrast <- paste0(levs[2], "-", levs[1])
  cont     <- makeContrasts(contrasts = contrast, levels = design)
  fit2     <- contrasts.fit(fit, cont) %>% eBayes()
  
  # 7) Extract
  tt <- topTable(fit2, coef=1, number=Inf, adjust.method="BH")
  tt$Tissue  <- tis
  tt$Segment <- seg
  
  seg_DE_list[[paste(tis, seg, sep="_")]] <- tt
}

seg_DE_df <- bind_rows(seg_DE_list, .id = "Combo")
tiss_DE_list <- list()
for(tis in unique(dge$samples$Tissue)) {
  message("Processing tissue: ", tis)
  idx      <- dge$samples$Tissue == tis
  sub_sam  <- dge$samples[idx, ]
  
  gp  <- droplevels(factor(sub_sam$Group))
  levs <- levels(gp)
  if(length(levs) < 2) {
    message("  → skipping: only one group present: ", levs)
    next
  }
  
  sub_dge <- dge[, idx]
  sub_dge$samples$Group <- gp
  design <- model.matrix(~0 + Group, data = sub_dge$samples)
  colnames(design) <- levs
  v_tis <- voomWithQualityWeights(sub_dge, design, plot = FALSE)
  fit   <- lmFit(v_tis, design)
  contrast <- paste0(levs[2], "-", levs[1])
  cont   <- makeContrasts(contrasts = contrast, levels = design)
  fit2   <- eBayes(contrasts.fit(fit, cont))
  tt     <- topTable(fit2, coef=1, number=Inf, adjust.method="BH")
  tt$Tissue <- tis
  tiss_DE_list[[tis]] <- tt
}
tiss_DE_df <- bind_rows(tiss_DE_list, .id="Tissue")
# Segment‐wise counts
seg_summary <- seg_DE_df %>%
  group_by(Combo) %>%
  summarize(
    Total = n(),
    Sig   = sum(adj.P.Val < 0.05),
    Up    = sum(logFC > 0 & adj.P.Val < 0.05),
    Down  = sum(logFC < 0 & adj.P.Val < 0.05)
  )
print(seg_summary)

# Tissue‐wise counts
tiss_summary <- tiss_DE_df %>%
  group_by(Tissue) %>%
  summarize(
    Total = n(),
    Sig   = sum(adj.P.Val < 0.05),
    Up    = sum(logFC > 0 & adj.P.Val < 0.05),
    Down  = sum(logFC < 0 & adj.P.Val < 0.05)
  )
print(tiss_summary)
# list top 10 by adjusted p for each combo
top_genes_seg <- seg_DE_df %>%
  filter(adj.P.Val < 0.05) %>%
  group_by(Combo) %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 10) %>%
  select(Combo, Symbol, logFC, adj.P.Val)
print(top_genes_seg)
# 0) Load dplyr if not already
library(dplyr)

# 1) Pull top 10 significant genes per Combo
top_genes_seg <- seg_DE_df %>%
  dplyr::filter(adj.P.Val < 0.05) %>%
  dplyr::group_by(Combo) %>%
  dplyr::arrange(adj.P.Val) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::select(Combo, Symbol, logFC, adj.P.Val)

# 2) View
print(top_genes_seg)
library(ggplot2)

df_vi <- seg_DE_df %>% filter(Combo == "Cortex_Immune")

ggplot(df_vi, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(alpha = 0.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text(
    data = df_vi %>% filter(adj.P.Val < 0.01 & abs(logFC) > 1) %>% slice_max(-log10(adj.P.Val), n = 5),
    aes(label = Symbol),
    vjust = 1.2, hjust = 0.5, size = 3
  ) +
  labs(
    title = "Volcano Plot: Cortex Immune (Seizure vs Control)",
    x = "log₂ fold‐change", y = "–log₁₀(adj p-value)"
  ) +
  theme_minimal()
library(ggplot2)

df_vi <- seg_DE_df %>% filter(Combo == "Tumour_Immune")

ggplot(df_vi, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(alpha = 0.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text(
    data = df_vi %>% filter(adj.P.Val < 0.01 & abs(logFC) > 1) %>% slice_max(-log10(adj.P.Val), n = 5),
    aes(label = Symbol),
    vjust = 1.2, hjust = 0.5, size = 3
  ) +
  labs(
    title = "Volcano Plot: Tumour Immune (Seizure vs Control)",
    x = "log₂ fold‐change", y = "–log₁₀(adj p-value)"
  ) +
  theme_minimal()
write.csv(seg_DE_df,  "segment_DE_results.csv", row.names = TRUE)
write.csv(tiss_DE_df, "tissue_DE_results.csv", row.names = TRUE)
# -------------------------------
# Volcano plots for all segments
# -------------------------------
library(ggplot2)
library(dplyr)

# Prepare segment‐level data
seg_volc <- seg_DE_df %>%
  mutate(Signif = adj.P.Val < 0.05)

# Plot: one facet per segment (Combo), red = significant
ggplot(seg_volc, aes(x = logFC, y = -log10(adj.P.Val), color = Signif)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  facet_wrap(~ Combo, scales = "free") +
  labs(
    title = "Volcano Plots: Differential Expression by Segment",
    x     = "log₂ Fold-Change",
    y     = "–log₁₀(Adjusted p-value)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
# -------------------------------
# Volcano plots for all tissues
# -------------------------------
# Prepare tissue‐level data
tiss_volc <- tiss_DE_df %>%
  mutate(Signif = adj.P.Val < 0.05)

# Plot: one facet per tissue, red = significant
ggplot(tiss_volc, aes(x = logFC, y = -log10(adj.P.Val), color = Signif)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  facet_wrap(~ Tissue, scales = "free") +
  labs(
    title = "Volcano Plots: Differential Expression by Tissue",
    x     = "log₂ Fold-Change",
    y     = "–log₁₀(Adjusted p-value)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
library(ggplot2)
library(dplyr)

# example for segment‐level (apply the same for tissue‐level)
seg_volc2 <- seg_DE_df %>%
  mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1))

ggplot(seg_volc2, aes(x = logFC, y = -log10(adj.P.Val), color = Signif)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  facet_wrap(~ Combo, scales = "free") +
  labs(
    title = "Volcano Plots: DE by Segment\n(red = FDR<0.05 & |log₂FC|>1)",
    x     = "log₂ Fold-Change",
    y     = "–log₁₀(Adjusted p-value)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
# Volcano plots for all tissues with standard dual thresholds
library(ggplot2)
library(dplyr)

# Prepare tissue‐level data with dual significance criterion
tiss_volc2 <- tiss_DE_df %>%
  mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1))

# Draw faceted volcano: red = FDR<0.05 & |log2FC|>1
ggplot(tiss_volc2, aes(x = logFC, y = -log10(adj.P.Val), color = Signif)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  facet_wrap(~ Tissue, scales = "free") +
  labs(
    title = "Volcano Plots: Differential Expression by Tissue\n(red = FDR<0.05 & |log₂FC|>1)",
    x     = "log₂ Fold-Change",
    y     = "–log₁₀(Adjusted p-value)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
# Volcano plot for Tumour only, labeling the top 10 genes by adjusted p-value
library(ggplot2)
library(dplyr)
library(ggrepel)

# 1) Subset to Tumour and flag significance
df_tumour <- tiss_DE_df %>%
  filter(Tissue == "Tumour") %>%
  mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1),
         negLogP = -log10(adj.P.Val))

# 2) Identify the top 10 most significant genes
top10 <- df_tumour %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 10)

# 3) Volcano plot
ggplot(df_tumour, aes(x = logFC, y = negLogP, color = Signif)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(
    data = top10,
    aes(label = Symbol),
    size = 3,
    box.padding = 0.3,
    segment.color = "grey50"
  ) +
  labs(
    title = "Tumour: Seizure vs Control Volcano Plot",
    x     = "log₂ Fold-Change",
    y     = "–log₁₀(Adjusted p-value)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
# Volcano plot for Tumour Meningioma only, labeling the top 15 genes
library(ggplot2)
library(dplyr)
library(ggrepel)

# 1) Subset to Tumour Meningioma and flag dual‐threshold significance
df_tm <- seg_DE_df %>%
  filter(Combo == "Tumour_Meningioma") %>%
  mutate(
    Signif   = (adj.P.Val < 0.05) & (abs(logFC) > 1),
    negLogP  = -log10(adj.P.Val)
  )

# 2) Pick the top 15 genes by smallest adjusted p‐value
top15_tm <- df_tm %>%
  arrange(adj.P.Val) %>%
  slice_head(n = 15)

# 3) Draw the volcano plot
ggplot(df_tm, aes(x = logFC, y = negLogP, color = Signif)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(
    data          = top15_tm,
    aes(label     = Symbol),
    size          = 3,
    box.padding   = 0.3,
    segment.color = "grey50"
  ) +
  labs(
    title = "Tumour Meningioma: Seizure vs Control Volcano Plot",
    x     = "log₂ Fold-Change",
    y     = "–log₁₀(Adjusted p-value)"
  ) +
  theme_minimal() +
  theme(legend.position = "none")
# Save CSVs for each segment with dual thresholds (FDR<0.05 & |logFC|>1)
library(dplyr)

# 1) For each segment combo
for(cmb in unique(seg_DE_df$Combo)) {
  df <- seg_DE_df %>%
    filter(Combo == cmb) %>%
    mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1)) %>%
    filter(Signif) %>%
    select(Symbol, logFC, adj.P.Val, everything())
  
  write.csv(
    df,
    file = paste0("DE_", cmb, "_sigThresh.csv"),
    row.names = FALSE
  )
}

# 2) For Cortex tissue (all segments combined)
df_cortex <- tiss_DE_df %>%
  filter(Tissue == "Cortex") %>%
  mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1)) %>%
  filter(Signif) %>%
  select(Symbol, logFC, adj.P.Val, everything())

write.csv(
  df_cortex,
  file = "DE_Cortex_sigThresh.csv",
  row.names = FALSE
)

# 3) For Tumour tissue (all segments combined)
df_tumour <- tiss_DE_df %>%
  filter(Tissue == "Tumour") %>%
  mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1)) %>%
  filter(Signif) %>%
  select(Symbol, logFC, adj.P.Val, everything())

write.csv(
  df_tumour,
  file = "DE_Tumour_sigThresh.csv",
  row.names = FALSE
)
# Save CSVs per segment, using FDR<0.05 & |logFC|>1
for(cmb in unique(seg_DE_df$Combo)) {
  df <- seg_DE_df %>%
    dplyr::filter(Combo == cmb) %>%
    dplyr::mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1)) %>%
    dplyr::filter(Signif) %>%
    dplyr::select(Symbol, logFC, adj.P.Val, dplyr::everything())
  
  write.csv(
    df,
    file = paste0("DE_", cmb, "_sigThresh.csv"),
    row.names = FALSE
  )
}

# And for Cortex and Tumour tissues:
for(tis in c("Cortex","Tumour")) {
  df_t <- tiss_DE_df %>%
    dplyr::filter(Tissue == tis) %>%
    dplyr::mutate(Signif = (adj.P.Val < 0.05) & (abs(logFC) > 1)) %>%
    dplyr::filter(Signif) %>%
    dplyr::select(Symbol, logFC, adj.P.Val, dplyr::everything())
  
  write.csv(
    df_t,
    file = paste0("DE_", tis, "_sigThresh.csv"),
    row.names = FALSE
  )
}




























# only need to install once
if (!requireNamespace("BiocManager", quietly=TRUE)) 
  install.packages("BiocManager")

BiocManager::install(c(
  "clusterProfiler",   # core enrichment functions
  "org.Hs.eg.db",      # human gene annotations
  "enrichplot",        # visualization helpers
  "DOSE"               # dependency for enrichplot
))

# load them
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
# adjust path/filename to wherever your CSV lives
dge <- read.csv("DE_Tumour_sigThresh.csv", sep="\t", header=TRUE, stringsAsFactors=FALSE)

# inspect the first few rows
head(dge)
#   Symbol       logFC  adj.P.Val  AveExpr      t     P.Value        B   Tissue Signif
#1  AZIN1 -1.260442678 0.002214731 6.898999 -6.28617 1.18e-07 7.406911  Tumour  TRUE

# 2a) extract the vector of all genes ranked by logFC (for GSEA)
geneList <- dge$logFC
names(geneList) <- dge$Symbol
geneList <- sort(geneList, decreasing=TRUE)

# 2b) get just the “significant” hits for ORA (over-representation analysis)
#     here: adj.P.Val < 0.05 AND |logFC| > 1
sig <- subset(dge, adj.P.Val < 0.05 & abs(logFC) > 1)$Symbol
length(sig)  # how many passed your filter?
# 1. Read your CSV (make sure you point to the right path & delimiter)
#    If it truly is tab-delimited, use read.delim(); if comma-delimited, use read.csv().
#    Here I assume tabs:
dge <- read.delim("DE_Tumour_sigThresh.csv", header=TRUE, stringsAsFactors=FALSE)

# 2. Inspect the object to confirm you’ve got the right columns
str(dge)
head(dge)
names(dge)
# 3. Create your named vector of log-fold-changes
geneList <- dge$logFC
names(geneList) <- dge$Symbol

# 4. Sort it (required for GSEA)
geneList <- sort(geneList, decreasing=TRUE)

# Quick sanity check
head(geneList)
# 1. Read it in as a CSV (comma-delimited):
dge <- read.csv("DE_Tumour_sigThresh.csv",
                header = TRUE,
                stringsAsFactors = FALSE,
                check.names = FALSE)   # preserves column names exactly

# 2. Verify your columns:
names(dge)
str(dge)
head(dge)
# 3. Build your named, sorted vector for GSEA:
geneList <- dge$logFC
names(geneList) <- dge$Symbol
geneList <- sort(geneList, decreasing = TRUE)

# Quick check
head(geneList)
sig <- subset(dge, adj.P.Val < 0.05 & abs(logFC) > 1)$Symbol
length(sig)
ego_bp <- enrichGO(
  gene          = sig,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "CC",            # BP = Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

# a quick table of the top 6 terms
head(ego_bp)

# visualize as a dotplot
dotplot(ego_bp, showCategory=15) +
  ggtitle("Tumour-All: GO Cellular Component")
# convert SYMBOL → ENTREZID for KEGG
entrez_ids <- bitr(sig,
                   fromType="SYMBOL",
                   toType="ENTREZID",
                   OrgDb=org.Hs.eg.db)$ENTREZID

kegg_res <- enrichKEGG(
  gene         = entrez_ids,
  organism     = "hsa",
  pAdjustMethod= "BH",
  pvalueCutoff = 0.05
)

dotplot(kegg_res, showCategory=12) +
  ggtitle("Tumour-All: KEGG Pathway Enrichment")
BiocManager::install("ReactomePA")
library(ReactomePA)
reactome_res <- enrichPathway(
  gene = entrez_ids,
  organism = "human",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)
dotplot(reactome_res, showCategory=12) + ggtitle("Reactome enrichment")
gsea_bp <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Hs.eg.db,
  keyType      = "SYMBOL",
  ont          = "BP",
  nPerm        = 1000,
  minGSSize    = 10,
  maxGSSize    = 500,
  pAdjustMethod= "BH",
  pvalueCutoff = 0.05
)

# look at top enriched gene sets
head(gsea_bp@result)

# ridge plot of the top 10 GSEA terms
ridgeplot(gsea_bp, showCategory=10) +
  ggtitle("Tumour-All: GSEA (GO BP)")
# assume you already have your dge data.frame and loaded dplyr:
library(dplyr)

# make a named vector (unsorted for now)
tmpList <- setNames(dge$logFC, dge$Symbol)

# find duplicates
dups <- names(tmpList)[duplicated(names(tmpList))]
length(dups)   # how many duplicates?
head(dups)     # see a few examples
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

# 1) Drop any control probes (e.g. those starting with "NegProbe")
dge_clean <- dge %>%
  filter(!grepl("^NegProbe", Symbol))

# 2) Confirm no more duplicates
dup_syms <- dge_clean$Symbol[duplicated(dge_clean$Symbol)]
dup_syms                # should be character(0)

# 3) (Optional) collapse true gene duplicates by strongest effect,
#    but you shouldn’t have any now. This is just a safety step:
dge_collapsed <- dge_clean %>%
  group_by(Symbol) %>%
  slice_max(order_by = abs(logFC), n = 1) %>%
  ungroup()

# 4) Build your ranked geneList vector
geneList <- setNames(dge_collapsed$logFC, dge_collapsed$Symbol) %>%
  sort(decreasing = TRUE)

# 5) Run GSEA using the multilevel method (drop nPerm)
gsea_bp <- gseGO(
  geneList     = geneList,
  OrgDb        = org.Hs.eg.db,
  keyType      = "SYMBOL",
  ont          = "BP",
  minGSSize    = 10,
  maxGSSize    = 500,
  pAdjustMethod= "BH",
  pvalueCutoff = 0.05
)

# 6) Visualize the top enriched GO terms
ridgeplot(gsea_bp, showCategory=10) +
  ggtitle("Tumour-All: GSEA on GO Biological Processes")
# turn the GSEA result into a plain data frame
gsea_df <- as.data.frame(gsea_bp)
nrow(gsea_df)          # how many rows?
head(gsea_df, 10)      # what do the top entries look like?
# 1. Run GSEA with effectively *no* p-value cutoff
gsea_bp_all <- gseGO(
  geneList      = geneList,         # your full, named & sorted vector
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  minGSSize     = 10,
  maxGSSize     = 500,
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,                # keep *all* terms
  verbose       = FALSE
)

# 2. Look at the top 10 by NES
gsea_all_df <- as.data.frame(gsea_bp_all)
head(gsea_all_df, 10)

# 3. If you want to filter afterwards, e.g. FDR < 0.25:
gsea_filtered <- subset(gsea_all_df, p.adjust < 0.25)
head(gsea_filtered, 10)

# 4. Plot the top 10 (even if raw FDR > 0.05)
ridgeplot(gsea_filtered, showCategory = 10) +
  ggtitle("Tumour-All: GSEA on GO BP (filt.)")
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

# 1. (Re)Build your cleaned, unique, ranked geneList
#    (After dropping NegProbes and collapsing duplicates—see above.)
geneList <- setNames(dge_collapsed$logFC, dge_collapsed$Symbol) %>%
  sort(decreasing = TRUE)

# 2. Run GSEA on GO Biological Processes with pAdjust/qvalue cutoff 0.1
gsea_bp_01 <- gseGO(
  geneList      = geneList,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  minGSSize     = 10,
  maxGSSize     = 500,
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.1,    # accept raw p ≤ 0.1
  qvalueCutoff  = 0.1     # accept FDR ≤ 0.1
)

# 3. See how many terms passed
gsea_df_01 <- as.data.frame(gsea_bp_01)
cat("GSEA GO-BP terms with p.adjust ≤ 0.1:", nrow(gsea_df_01), "\n")
head(gsea_df_01[, c("ID","Description","NES","pvalue","p.adjust")], 10)

# 4. Plot the top 10 passing terms
if(nrow(gsea_df_01) > 0) {
  ridgeplot(gsea_bp_01, showCategory = 10) +
    ggtitle("Tumour-All: GSEA GO-BP (FDR ≤ 0.1)")
} else {
  message("No GO-BP terms passed at FDR ≤ 0.1. You may need to loosen further or inspect all ranked terms.")
}
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

# 1) Run GSEA to retrieve all GO BP terms (raw p ≤ 1)
gsea_all <- gseGO(
  geneList      = geneList,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  minGSSize     = 10,
  maxGSSize     = 500,
  pAdjustMethod = "BH",
  pvalueCutoff  = 1,     # keep everything
  verbose       = FALSE
)

# 2) Pull it into a data frame and filter on FDR ≤ 0.1
gsea_df_all  <- as.data.frame(gsea_all)
gsea_sig     <- subset(gsea_df_all, p.adjust <= 0.1)

cat("GO BP terms with FDR ≤ 0.1:", nrow(gsea_sig), "\n")
head(gsea_sig[, c("ID","Description","NES","pvalue","p.adjust")], 10)

# 3) If you have any, plot the top 10 by adjusted p-value
if(nrow(gsea_sig) > 0) {
  topIDs <- head(gsea_sig$ID, 10)
  ridgeplot(gsea_all, showCategory = topIDs) +
    ggtitle("Tumour-All: GSEA GO-BP (FDR ≤ 0.1)")
} else {
  message("No GO BP terms pass FDR ≤ 0.1. Consider loosening or inspecting all ranked terms.")
}
# Assuming you still have v_qw in your environment from:
#   v_qw <- voomWithQualityWeights(dge, design, plot = FALSE)

# 1) Extract the normalized, log2-CPM matrix
norm_expr <- v_qw$E
#   rows = genes (RTS IDs), columns = samples

# 2) Optionally add gene symbols as the first column
#    (assuming dge$genes$Symbol exists and is in the same order)
norm_df <- data.frame(
  Symbol = dge$genes$Symbol,
  norm_expr,
  check.names = FALSE,
  row.names = rownames(norm_expr)
)

# 3) Write to CSV
write.csv(
  norm_df,
  file = "normalized_expression_matrix.csv",
  row.names = TRUE
)
# 1) Extract the voom‐normalized log2-CPM matrix
norm_expr <- v_qw$E
# rows = RTS IDs, cols = samples

# 2) Re‐build the gene symbol vector to match norm_expr rows
# Assuming you still have probe_to_symbol available:
symbol_vec <- probe_to_symbol[ rownames(norm_expr) ]

# 3) Combine into one data.frame
norm_df <- data.frame(
  Symbol = symbol_vec,
  norm_expr,
  check.names = FALSE,
  row.names = rownames(norm_expr)
)

# 4) Write to CSV
write.csv(
  norm_df,
  "normalized_expression_matrix.csv",
  row.names = TRUE
)
# 1. Install & load packages (run once)
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("GSVA", "GSEABase", "pheatmap", "reshape2"))

library(GSVA)
library(GSEABase)   # helper for gene set objects
library(pheatmap)
library(reshape2)
library(ggplot2)
# 2. Import your data
# ‣ expr_mat: rows = genes (Symbol), cols = segments (Sample_ID)
expr_mat <- read.csv("normalized_expression_matrix.csv", 
                     row.names = 1, 
                     check.names = FALSE)
# e.g. your voom‐normalized counts exported as CSV

# ‣ meta: your metadata with columns including Sample_ID, Tissue, Group, Patient_ID, etc.
meta <- read_excel("metadata0.xlsx", stringsAsFactors = FALSE)
rownames(meta) <- meta$Sample_ID
# 1. Load libraries
# -----------------
if (!requireNamespace("dplyr", quietly=TRUE)) install.packages("dplyr")
if (!requireNamespace("tidyr", quietly=TRUE)) install.packages("tidyr")
library(dplyr)
library(tidyr)

# 0. Install & load if needed
if (!requireNamespace("dplyr", quietly=TRUE)) install.packages("dplyr")
if (!requireNamespace("tibble", quietly=TRUE)) install.packages("tibble")
library(dplyr)
library(tibble)

# 1. Collapse probes → genes
expr_by_gene <- expr %>%
  select(-Probe) %>%                               # drop Probe col
  group_by(Symbol) %>%                             # group by gene symbol
  summarize(across(everything(), mean), .groups="drop") %>%  # average duplicates
  column_to_rownames("Symbol")                     # make symbols rownames
# Drop the Probe column
expr_sub <- expr[, names(expr) != "Probe"]

# Aggregate by Symbol (take the mean of all other columns)
agg <- aggregate(. ~ Symbol, data = expr_sub, FUN = mean)

# Turn Symbol into rownames and drop the column
rownames(agg)   <- agg$Symbol
expr_by_gene    <- agg[, setdiff(names(agg), "Symbol")]

# Check
dim(expr_by_gene)
head(rownames(expr_by_gene))
# Define markers
marker_list <- list(
  Astrocyte   = c("GFAP","AQP4","S100B","ALDH1L1","GJB6"),
  Neuron      = c("RBFOX3","SYN1","SYT1","MAP2","NEUN"),
  Microglia   = c("CX3CR1","ITGAM","TMEM119","P2RY12","CD68"),
  T_Cell      = c("CD3D","CD3E","CD4","CD8A","CD8B"),
  Endothelial = c("CLDN5","FLT1","VWF","PECAM1","CDH5")
)

# Compute mean-marker score per sample
cell_scores <- sapply(marker_list, function(markers) {
  present <- intersect(markers, rownames(expr_by_gene))
  if (length(present)==0) {
    warning("No markers found for ", deparse(substitute(markers)))
    return(rep(NA, ncol(expr_by_gene)))
  }
  colMeans(expr_by_gene[present, , drop=FALSE], na.rm=TRUE)
})
# Samples as rows
cell_scores <- as.data.frame(cell_scores, row.names = colnames(expr_by_gene))
# Z-score each cell type across samples
cell_scores_z <- as.data.frame(scale(cell_scores))

# Now go on to heatmaps / boxplots as before…
pheatmap(
  t(cell_scores_z),
  annotation_col = meta[, c("Tissue","Group"), drop=FALSE],
  clustering_method = "ward.D2",
  main = "Cell-Type Z-Scores"
)
library(reshape2)
library(ggplot2)
# Boxplots by tissue
scores_df <- as.data.frame(cell_scores_z)
scores_df$Sample_ID <- rownames(scores_df)
long <- melt(scores_df, id.vars="Sample_ID",
             variable.name="CellType", value.name="Score")
long <- merge(long, meta, by="Sample_ID")
ggplot(long, aes(x=Tissue, y=Score, fill=Tissue)) +
  geom_boxplot() +
  facet_wrap(~CellType, scales="free_y") +
  theme_bw() +
  ggtitle("Cell-Type Scores by Tissue")
# 1. Define extended marker sets
marker_list2 <- list(
  Astrocyte         = c("GFAP","AQP4","S100B","ALDH1L1","GJB6"),
  Reactive_Astrocyte= c("C3","LCN2","SERPINA3","GBP2"),
  Neuron            = c("RBFOX3","SYN1","SYT1","MAP2","NEUN"),
  Oligodendrocyte   = c("MBP","MOG","PLP1","OLIG1","OLIG2"),
  Microglia         = c("CX3CR1","ITGAM","TMEM119","P2RY12","CD68"),
  T_Cell            = c("CD3D","CD3E","CD4","CD8A","CD8B"),
  B_Cell            = c("CD19","MS4A1","CD79A","CD79B"),
  NK_Cell           = c("NCAM1","KLRD1","GNLY","NKG7"),
  Macrophage        = c("CD68","CD163","CSF1R"),
  Dendritic_Cell    = c("CLEC9A","CD1C","HLA-DRA"),
  Neutrophil        = c("MPO","ELANE","NCF1"),
  Endothelial       = c("CLDN5","FLT1","VWF","PECAM1","CDH5")
)

# 2. Compute mean-marker scores per sample
cell_scores2 <- sapply(marker_list2, function(markers) {
  present <- intersect(markers, rownames(expr_by_gene))
  if(length(present)==0) {
    warning("No markers found for ", paste(markers, collapse=", "))
    return(rep(NA, ncol(expr_by_gene)))
  }
  colMeans(expr_by_gene[present, , drop=FALSE], na.rm=TRUE)
})

# Samples as rows
cell_scores2 <- as.data.frame(cell_scores2, row.names = colnames(expr_by_gene))

# 3. Z-score each cell type across all segments
cell_scores2_z <- as.data.frame(scale(cell_scores2))

# 4. Pivot longer and merge metadata
library(tidyr)
library(dplyr)

scores_long2 <- cell_scores2_z %>%
  rownames_to_column("Sample_ID") %>%
  pivot_longer(-Sample_ID, names_to="CellType", values_to="Score") %>%
  left_join(meta, by="Sample_ID")

# 5. Plot: boxplots of Score by Group, faceted by Tissue and CellType
library(ggplot2)

ggplot(scores_long2, aes(x=Group, y=Score, fill=Group)) +
  geom_boxplot(outlier.size=0.8) +
  facet_grid(CellType ~ Tissue, scales="free_y") +
  theme_bw(base_size=12) +
  labs(title="Cell-Type Scores by Tissue and Clinical Group",
       x="", y="Z-scored mean-marker expression") +
  theme(
    strip.text.y = element_text(angle=0),
    axis.text.x  = element_text(angle=45, hjust=1)
  )
# make sure ggpubr is installed for stat_compare_means()
if (!requireNamespace("ggpubr", quietly=TRUE)) install.packages("ggpubr")
library(ggpubr)
library(ggplot2)

# 1. Define the two subsets
immune_types <- c("Microglia","T_Cell","B_Cell","NK_Cell")
glia_types   <- c("Astrocyte","Reactive_Astrocyte","Oligodendrocyte","Endothelial")

# 2. Subset your long dataframe
imm_df <- subset(scores_long2, CellType %in% immune_types)
glia_df<- subset(scores_long2, CellType %in% glia_types)

# 3. Plot Immune cells
p1 <- ggplot(imm_df, aes(x=Group, y=Score, fill=Group)) +
  geom_boxplot(position=position_dodge(width=0.8)) +
  facet_wrap(~Tissue) +
  stat_compare_means(aes(group=Group),
                     method="wilcox.test",
                     label="p.signif",
                     position=position_dodge(width=0.8)) +
  theme_bw(base_size=12) +
  labs(title="Immune Cell Scores by Tissue & Group",
       x="", y="Z-scored mean-marker expression") +
  theme(strip.background = element_rect(fill="#EFEFEF"),
        axis.text.x = element_text(angle=45, hjust=1))

# 4. Plot Glial/Endothelial
p2 <- ggplot(glia_df, aes(x=Group, y=Score, fill=Group)) +
  geom_boxplot(position=position_dodge(width=0.8)) +
  facet_wrap(~Tissue) +
  stat_compare_means(aes(group=Group),
                     method="wilcox.test", 
                     label="p.signif",
                     position=position_dodge(width=0.8)) +
  theme_bw(base_size=12) +
  labs(title="Glial & Endothelial Cell Scores by Tissue & Group",
       x="", y="Z-scored mean-marker expression") +
  theme(strip.background = element_rect(fill="#EFEFEF"),
        axis.text.x = element_text(angle=45, hjust=1))

# 5. Print them
print(p1)
print(p2)
library(ggplot2)
library(ggpubr)

# Define the comparisons you want:
my_comparisons <- list(c("Control", "Seizure"))

# Immune cells
p1 <- ggplot(imm_df, aes(x = Group, y = Score, fill = Group)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  facet_wrap(~ Tissue) +
  stat_compare_means(
    comparisons = my_comparisons,
    method      = "wilcox.test",
    label       = "p.signif"
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "Immune Cell Scores by Tissue & Group",
    x     = NULL,
    y     = "Z-scored mean-marker expression"
  ) +
  theme(
    strip.background = element_rect(fill = "#EFEFEF"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

# Glial & Endothelial
p2 <- ggplot(glia_df, aes(x = Group, y = Score, fill = Group)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  facet_wrap(~ Tissue) +
  stat_compare_means(
    comparisons = my_comparisons,
    method      = "wilcox.test",
    label       = "p.signif"
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "Glial & Endothelial Cell Scores by Tissue & Group",
    x     = NULL,
    y     = "Z-scored mean-marker expression"
  ) +
  theme(
    strip.background = element_rect(fill = "#EFEFEF"),
    axis.text.x      = element_text(angle = 45, hjust = 1)
  )

print(p1)
print(p2)
# --------------------------------------------------
# Cell‐type deconvolution & plotting for expanded set
# --------------------------------------------------

# 0. Required libraries
if (!requireNamespace("dplyr", quietly=TRUE)) install.packages("dplyr")
if (!requireNamespace("tidyr", quietly=TRUE)) install.packages("tidyr")
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
if (!requireNamespace("ggpubr", quietly=TRUE)) install.packages("ggpubr")

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# ----------------------------------------------------------------------------
# 1. Define your expanded marker sets, including CD4+/CD8+ and activation states
# ----------------------------------------------------------------------------
marker_list3 <- list(
  Astrocyte         = c("GFAP","AQP4","S100B","ALDH1L1","GJB6"),
  Reactive_Astrocyte= c("C3","LCN2","SERPINA3","GBP2"),
  Neuron            = c("RBFOX3","SYN1","SYT1","MAP2","NEUN"),
  Oligodendrocyte   = c("MBP","MOG","PLP1","OLIG1","OLIG2"),
  Microglia         = c("CX3CR1","ITGAM","TMEM119","P2RY12","CD68"),
  T_Cell            = c("CD3D","CD3E","CD4","CD8A","CD8B"),
  CD4_Positive      = c("CD4"),
  CD4_Activated     = c("IL2RA","CD69","HLA-DRA"),
  CD8_Positive      = c("CD8A","CD8B"),
  CD8_Activated     = c("GZMB","PRF1","CD69","HLA-DRA"),
  B_Cell            = c("CD19","MS4A1","CD79A","CD79B"),
  NK_Cell           = c("NCAM1","KLRD1","GNLY","NKG7"),
  Macrophage        = c("CD68","CD163","CSF1R"),
  Dendritic_Cell    = c("CLEC9A","CD1C","HLA-DRA"),
  Neutrophil        = c("MPO","ELANE","NCF1"),
  Endothelial       = c("CLDN5","FLT1","VWF","PECAM1","CDH5")
)

# ----------------------------------------------------------------------------
# 2. Compute mean‐marker scores per segment
#    Assumes `expr_by_gene` is a genes×samples matrix and `meta` is loaded 
# ----------------------------------------------------------------------------
cell_scores3 <- sapply(marker_list3, function(markers) {
  present <- intersect(markers, rownames(expr_by_gene))
  if (length(present) == 0) {
    warning("No markers found for: ", paste(markers, collapse=", "))
    return(rep(NA, ncol(expr_by_gene)))
  }
  colMeans(expr_by_gene[present, , drop = FALSE], na.rm = TRUE)
})

# turn into a data.frame with samples as rows
cell_scores3 <- as.data.frame(cell_scores3, row.names = colnames(expr_by_gene))

# Z‐score each column (cell type) across segments
cell_scores3_z <- as.data.frame(scale(cell_scores3))

# ----------------------------------------------------------------------------
# 3. Pivot to long form & merge metadata
# ----------------------------------------------------------------------------
scores_long3 <- cell_scores3_z %>%
  rownames_to_column("Sample_ID") %>%
  pivot_longer(-Sample_ID, names_to="CellType", values_to="Score") %>%
  left_join(meta, by="Sample_ID")

# ----------------------------------------------------------------------------
# 4. Define your comparison and plotting loop
# ----------------------------------------------------------------------------
cmp <- list(c("Control","Seizure"))

for(ct in names(marker_list3)) {
  df_ct <- filter(scores_long3, CellType == ct)
  
  p <- ggplot(df_ct, aes(x = Group, y = Score, fill = Group)) +
    geom_boxplot(width = 0.6, outlier.size = 0.8) +
    facet_wrap(~ Tissue) +
    stat_compare_means(
      comparisons = cmp,
      method      = "wilcox.test",
      label       = "p.signif"
    ) +
    theme_bw(base_size = 14) +
    labs(
      title = paste0(ct, " Scores by Tissue & Group"),
      x     = NULL,
      y     = "Z-scored mean-marker expression"
    ) +
    theme(
      legend.position   = "none",
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "#EFEFEF"),
      axis.text.x       = element_text(angle = 45, hjust = 1)
    )
  
  print(p)
}

# End of script
# 0. Load needed library
if (!requireNamespace("pheatmap", quietly=TRUE)) install.packages("pheatmap")
library(pheatmap)

# Assume you already have:
#   cell_scores3_z    data.frame: rows=Sample_ID, cols=CellType, values=Z-scores
#   meta              data.frame: rownames=Sample_ID, columns include Tissue and Group

# 1. Subset to Cortex samples
cortex_samps <- rownames(meta)[meta$Tissue == "Cortex"]
mat_cortex   <- t(cell_scores3_z[cortex_samps, ])   # rows=CellType, cols=Samples

anno_cortex <- data.frame(
  Group = meta[cortex_samps, "Group"]
)
rownames(anno_cortex) <- cortex_samps

# 2. Plot Cortex heatmap
pheatmap(
  mat_cortex,
  annotation_col   = anno_cortex,
  cluster_rows     = TRUE,
  cluster_cols     = TRUE,
  show_colnames    = FALSE,
  main             = "Cell-Type Z-Scores: Cortex",
  fontsize_row     = 10,
  fontsize_col     = 6
)

# 3. Subset to Tumour samples
tumour_samps <- rownames(meta)[meta$Tissue == "Tumour"]
mat_tumour   <- t(cell_scores3_z[tumour_samps, ])

anno_tumour <- data.frame(
  Group = meta[tumour_samps, "Group"]
)
rownames(anno_tumour) <- tumour_samps

# 4. Plot Tumour heatmap
pheatmap(
  mat_tumour,
  annotation_col   = anno_tumour,
  cluster_rows     = TRUE,
  cluster_cols     = TRUE,
  show_colnames    = FALSE,
  main             = "Cell-Type Z-Scores: Tumour",
  fontsize_row     = 10,
  fontsize_col     = 6
)
# 0. Load packages
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
if (!requireNamespace("dplyr",   quietly=TRUE)) install.packages("dplyr")
library(ggplot2)
library(dplyr)

# 1. Select only immune-related cell types from your z-scored matrix
immune_types <- c("Microglia","T_Cell","B_Cell","NK_Cell","Macrophage","Dendritic_Cell")
imm_mat <- cell_scores3_z[, immune_types]

# 2. Convert to long form and attach metadata
imm_long <- as.data.frame(imm_mat) %>%
  rownames_to_column("Sample_ID") %>%
  pivot_longer(cols = immune_types, names_to = "CellType", values_to = "Zscore") %>%
  left_join(meta, by="Sample_ID")

# 3. Within each sample, convert Z-scores to positive values and then to proportions
#    (shift by min to make all values ≥0)
imm_long <- imm_long %>%
  group_by(Sample_ID) %>%
  mutate(Shifted = Zscore - min(Zscore),              # shift so min=0
         Proportion = Shifted / sum(Shifted, na.rm=TRUE)) %>%
  ungroup()

# 4. Plot stacked bar, x = Sample_ID faceted or colored by Group
ggplot(imm_long, aes(x = Sample_ID, y = Proportion, fill = CellType)) +
  geom_bar(stat="identity") +
  facet_grid(. ~ Group, scales="free_x", space="free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
    strip.background = element_rect(fill="#EFEFEF")
  ) +
  labs(
    title = "Immune-Cell Composition per Sample",
    x     = "Sample (grouped by Control vs Seizure)",
    y     = "Proportion of immune signal (shifted Z-score)"
  )
library(dplyr)
library(ggplot2)

# 1. Prepare the long immune‐cell data with proportions (as before)
immune_types <- c("Microglia","T_Cell","B_Cell","NK_Cell","Macrophage","Dendritic_Cell")
imm_long <- cell_scores3_z[, immune_types] %>%
  as.data.frame() %>%
  rownames_to_column("Sample_ID") %>%
  pivot_longer(cols = immune_types, names_to = "CellType", values_to = "Zscore") %>%
  left_join(meta, by="Sample_ID") %>%
  group_by(Sample_ID) %>%
  mutate(Shifted    = Zscore - min(Zscore),
         Proportion = Shifted / sum(Shifted, na.rm=TRUE)) %>%
  ungroup()

# 2. Compute each sample’s B-cell proportion and define sample ordering
bcell_order <- imm_long %>%
  filter(CellType=="B_Cell") %>%
  arrange(desc(Proportion)) %>%
  pull(Sample_ID)

# 3. Make Sample_ID a factor with levels in that order
imm_long <- imm_long %>%
  mutate(Sample_ID = factor(Sample_ID, levels = bcell_order))

# 4. Plot stacked bar, now ordered by B-cell proportion
ggplot(imm_long, aes(x = Sample_ID, y = Proportion, fill = CellType)) +
  geom_bar(stat="identity") +
  facet_grid(. ~ Group, scales="free_x", space="free_x") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
    strip.background = element_rect(fill="#EFEFEF")
  ) +
  labs(
    title = "Immune Composition per Sample — ordered by B-cell abundance",
    x     = "Samples (ordered by B-cell proportion)",
    y     = "Proportion of immune signal"
  )
# 0. Install & load dplyr (only need to install once)
if (!requireNamespace("dplyr", quietly=TRUE)) install.packages("dplyr")
library(dplyr)

# also load tibble for rownames_to_column
if (!requireNamespace("tibble", quietly=TRUE)) install.packages("tibble")
library(tibble)

# 1) Drop the old Sample_ID column
meta2 <- meta %>%
  select(-Sample_ID)

# 2) Bring the rownames in as Sample_ID
meta2 <- meta2 %>%
  rownames_to_column(var = "Sample_ID")

# 3) Join to coords by ROI_ID
meta2 <- meta2 %>%
  inner_join(coords, by = "ROI_ID") %>%
  filter(Sample_ID %in% rownames(cell_scores3_z))

# Check result
dim(meta2)
head(meta2)
# 0) Make sure meta is a data.frame with rownames = your Sample_IDs
#    and that it contains a column named “ROI_ID”
#    and coords is your data.frame from read_excel with columns ROI_ID, x, y.

# 1) Build a version of meta that has exactly one Sample_ID column
meta2 <- data.frame(Sample_ID = rownames(meta),
                    meta,
                    stringsAsFactors = FALSE)
# remove the duplicate “Sample_ID” column that came in from meta itself
meta2 <- meta2[ , !duplicated(colnames(meta2))]

# 2) Merge with coords by ROI_ID (inner‐join)
meta2 <- merge(meta2, coords, by = "ROI_ID", all = FALSE)

# 3) Keep only the samples you actually scored
meta2 <- meta2[ meta2$Sample_ID %in% rownames(cell_scores3_z), ]

# 4) Make an sf points object
library(sf)
sf_pts <- st_as_sf(meta2, coords = c("x","y"), crs = NA)
library(spdep)
library(sf)

# extract coords
xy <- st_coordinates(sf_pts)

# find duplicates
dups <- duplicated(xy) | duplicated(xy, fromLast=TRUE)
table(dups)
# if some TRUE, those are the identical points

# jitter only the duplicates by up to ±0.001 units
set.seed(42)
xy_jittered <- xy
xy_jittered[dups, 1] <- xy[dups, 1] + runif(sum(dups), -0.001, 0.001)
xy_jittered[dups, 2] <- xy[dups, 2] + runif(sum(dups), -0.001, 0.001)

# now build neighbors on the jittered coords
knn4 <- knearneigh(xy_jittered, k = 4)
nb4   <- knn2nb(knn4)
lw    <- nb2listw(nb4, style="W", zero.policy=TRUE)
mI <- moran.test(cell_scores3_z[meta2$Sample_ID,"Microglia"], lw, zero.policy=TRUE)
print(mI)
lapply(colnames(cell_scores3_z), function(ct){
  moran.test(cell_scores3_z[meta2$Sample_ID,ct], lw, zero.policy=TRUE)$estimate
})
# assume global_I is a data.frame with columns CellType, Moran_I, p.value
# 1. Compute Global Moran’s I for each cell type
# ------------------------------------------------
# Assumes:
#   • lw             : a listw spatial‐weights object (from knearneigh/jitter)
#   • meta2$Sample_ID: the vector of samples in the same order used to build lw
#   • cell_scores3_z : data.frame, rows=Sample_ID, cols=CellType, values=Z‐scores

library(spdep)
library(dplyr)

global_I <- lapply(colnames(cell_scores3_z), function(ct) {
  values <- cell_scores3_z[ meta2$Sample_ID, ct ]
  mtest  <- moran.test(values, lw, zero.policy=TRUE)
  data.frame(
    CellType = ct,
    Moran_I  = mtest$estimate[["Moran I statistic"]],
    p.value  = mtest$p.value
  )
}) %>% bind_rows()

# 2. Inspect it
print(global_I)

# 3. Barplot of Global Moran’s I
# ------------------------------------------------
library(ggplot2)

ggplot(global_I, aes(x = reorder(CellType, Moran_I), y = Moran_I, fill = p.value < 0.05)) +
  geom_col() +
  geom_hline(yintercept = 0, linetype="dashed") +
  coord_flip() +
  scale_fill_manual(values = c("TRUE"="firebrick","FALSE"="grey70"), 
                    name="p < 0.05") +
  labs(x = "Cell type", 
       y = "Global Moran's I", 
       title = "Spatial autocorrelation across cell-type scores") +
  theme_minimal()
# Subset the global_I data.frame
sig_global <- subset(global_I, Moran_I > 0 & p.value < 0.05)
print(sig_global)
library(spdep)
library(dplyr)

# List of cell types to map (all those in sig_global)
to_map <- sig_global$CellType

# For each cell type, compute Local Moran’s I and attach to meta2
lisa_list <- lapply(to_map, function(ct) {
  vec <- cell_scores3_z[meta2$Sample_ID, ct]
  loc <- localmoran(vec, lw, zero.policy=TRUE)
  # return a data.frame of Sample_ID + local I + p-value
  data.frame(
    Sample_ID = meta2$Sample_ID,
    CellType  = ct,
    localI    = loc[,1],
    localP    = loc[,5]
  )
})

lisa_df <- bind_rows(lisa_list)
# First merge the spatial lag (W×value) back in
lag_list <- lapply(to_map, function(ct) {
  vec <- cell_scores3_z[meta2$Sample_ID, ct]
  lag  <- lag.listw(lw, vec, zero.policy=TRUE)
  data.frame(Sample_ID=meta2$Sample_ID, CellType=ct, lag=lag)
})
lag_df <- bind_rows(lag_list)

# Combine with lisa_df
lisa_all <- lisa_df %>%
  left_join(lag_df, by=c("Sample_ID","CellType")) %>%
  # also bring in the original value
  mutate(value = unlist(sapply(to_map, function(ct) {
    cell_scores3_z[meta2$Sample_ID, ct]
  }))) %>%
  # classify quadrants
  group_by(CellType) %>%
  mutate(
    m_val = mean(value),
    m_lag = mean(lag)
  ) %>%
  ungroup() %>%
  mutate(
    quadrant = case_when(
      value > m_val & lag > m_lag & localP <= 0.05 ~ "High-High",
      value < m_val & lag < m_lag & localP <= 0.05 ~ "Low-Low",
      value > m_val & lag < m_lag & localP <= 0.05 ~ "High-Low",
      value < m_val & lag > m_lag & localP <= 0.05 ~ "Low-High",
      TRUE                                         ~ "NotSig"
    )
  )
# 1) Re-merge meta + coords correctly on ROI_ID & Segment 
# --------------------------------------------------------
# assume you already have:
#   meta      : data.frame with rownames = Sample_ID, and columns ROI_ID, Segment, Tissue, Group, …
#   coords    : data.frame with columns ROI_ID, Segment, x, y

# turn rownames(meta) into a column
meta2 <- data.frame(Sample_ID = rownames(meta), meta, stringsAsFactors=FALSE)

# merge by both ROI_ID and Segment
meta2 <- merge(
  meta2,
  coords,
  by = c("ROI_ID","Segment"),
  all  = FALSE
)

# keep only samples present in your cell_scores3_z
meta2 <- meta2[ meta2$Sample_ID %in% rownames(cell_scores3_z), ]

# 2) Build sf object & spatial weights (assuming you jittered already)
# ---------------------------------------------------------------------
library(sf); library(spdep)

sf_pts <- st_as_sf(meta2, coords = c("x","y"), crs = NA)

# if you already have 'xy_jittered' for identical points, use that:
# knn4 <- knearneigh(xy_jittered, k=4)
# else:
knn4 <- knearneigh(st_coordinates(sf_pts), k = 4)
nb4   <- knn2nb(knn4)
lw    <- nb2listw(nb4, style="W", zero.policy=TRUE)

# 3) Compute Local Moran’s I + spatial lag + raw value in one table
# -------------------------------------------------------------------
library(dplyr)

to_map <- sig_global$CellType

lisa_all <- bind_rows(lapply(to_map, function(ct){
  # raw values
  vals <- cell_scores3_z[meta2$Sample_ID, ct]
  # local Moran
  loc  <- localmoran(vals, lw, zero.policy=TRUE)
  # spatial lag
  lagv <- lag.listw(lw, vals, zero.policy=TRUE)
  data.frame(
    Sample_ID = meta2$Sample_ID,
    CellType  = ct,
    value     = vals,
    lag       = lagv,
    localI    = loc[,1],
    localP    = loc[,5]
  )
}))

# 4) Compute global means per CellType and classify quadrants
# -----------------------------------------------------------
lisa_all <- lisa_all %>%
  group_by(CellType) %>%
  mutate(
    m_val   = mean(value),
    m_lag   = mean(lag),
    quadrant = case_when(
      value > m_val & lag > m_lag & localP <= 0.05 ~ "High-High",
      value < m_val & lag < m_lag & localP <= 0.05 ~ "Low-Low",
      value > m_val & lag < m_lag & localP <= 0.05 ~ "High-Low",
      value < m_val & lag > m_lag & localP <= 0.05 ~ "Low-High",
      TRUE                                          ~ "NotSig"
    )
  ) %>%
  ungroup()

# 5) Join back to sf_pts and plot LISA maps
# -----------------------------------------
library(ggplot2)

sf_pts2 <- st_as_sf(meta2, coords = c("x","y"), crs = NA)

for(ct in to_map) {
  df <- sf_pts2 %>%
    left_join(filter(lisa_all, CellType==ct), by="Sample_ID")
  
  p <- ggplot(df) +
    geom_sf(aes(color=quadrant), size=3) +
    scale_color_manual(values=c(
      "High-High"="red","Low-Low"="blue",
      "High-Low"="orange","Low-High"="skyblue","NotSig"="grey80"
    )) +
    facet_wrap(~ Tissue) +
    labs(
      title = paste("LISA clusters for", ct),
      color = "LISA cluster"
    ) +
    theme_minimal()
  
  print(p)
}
library(ggplot2)
library(sf)

for(ct in to_map) {
  df <- sf_pts2 %>%
    left_join(filter(lisa_all, CellType==ct), by="Sample_ID")
  
  p <- ggplot(df) +
    geom_sf(aes(color = quadrant), size=3) +
    facet_grid(Group ~ Tissue) +
    scale_color_manual(values=c(
      "High-High"="red","Low-Low"="blue",
      "High-Low"="orange","Low-High"="skyblue","NotSig"="grey80"
    )) +
    labs(
      title = paste("LISA clusters for", ct),
      subtitle = "Faceted by Group (Control vs Seizure) and Tissue",
      color = "LISA cluster"
    ) +
    theme_minimal()
  
  print(p)
  library(nichenetr)
  library(OmnipathR)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tibble)
  library(HGNChelper)
  install.packages("HGNChelper")
  if (file.exists("metadata0.xlsx")) {
    library(readxl)
    metadata <- read_excel("metadata.xlsx")
  } else {
    metadata <- read.csv("metadata.csv", stringsAsFactors = FALSE, check.names = FALSE)
  }
  expression matrix: first col Probe, second Symbol, rest are DSP sample columns
  expr_df <- read.csv("normalized_expression_matrix.csv", stringsAsFactors = FALSE, check.names = FALSE)
  # STEP 3: Prepare expression matrix
  expr_df <- expr_df[!grepl("^NegProbe", expr_df$Symbol), ]
  # set gene symbols as rownames
  rownames(expr_df) <- expr_df$Symbol
  expr_matrix <- expr_df[, -(1:2)]
  # ensure column names (DSP IDs) are character and trimmed
  colnames(expr_matrix) <- trimws(colnames(expr_matrix))
  metadata$Sample_ID <- trimws(metadata$Sample_ID)
  overlap <- intersect(metadata$Sample_ID, colnames(expr_matrix))
  cat("Samples in both metadata & expression:", length(overlap), "\n")
  if(length(overlap)==0) stop("No matching sample IDs. Check metadata vs expression colnames.")
get_samples <- function(tissue, group) {
  metadata %>% filter(Tissue==tissue & Group==group) %>% pull(Sample_ID) %>% intersect(colnames(expr_matrix))
}
# Seizure
send_seq <- get_samples("Tumour","Seizure")
recv_seq <- get_samples("Cortex","Seizure")
# Control
send_ctrl <- get_samples("Tumour","Control")
recv_ctrl <- get_samples("Cortex","Control")
cat("Seizure: senders",length(send_seq),"receivers",length(recv_seq),"\n")
cat("Control: senders",length(send_ctrl),"receivers",length(recv_ctrl),"\n")
if(length(send_seq)==0|length(recv_seq)==0) stop("No seizure group samples found after matching.")
get_samples <- function(tissue, group) {
  metadata %>% filter(Tissue==tissue & Group==group) %>% pull(Sample_ID) %>% intersect(colnames(expr_matrix))
}
# Seizure
send_seq <- get_samples("Tumour","Seizure")
recv_seq <- get_samples("Cortex","Seizure")
# Control
send_ctrl <- get_samples("Tumour","Control")
recv_ctrl <- get_samples("Cortex","Control")
cat("Seizure: senders",length(send_seq),"receivers",length(recv_seq),"\n")
cat("Control: senders",length(send_ctrl),"receivers",length(recv_ctrl),"\n")
if(length(send_seq)==0|length(recv_seq)==0) stop("No seizure group samples found after matching.")
avg_expr <- function(mat, samples) rowMeans(mat[,samples,drop=FALSE])
avg_send_seq <- avg_expr(expr_matrix, send_seq)
avg_recv_seq <- avg_expr(expr_matrix, recv_seq)
avg_send_ctrl <- avg_expr(expr_matrix, send_ctrl)
avg_recv_ctrl <- avg_expr(expr_matrix, recv_ctrl)
expr_genes <- function(x) names(x[x>0])
send_genes_seq <- expr_genes(avg_send_seq)
recv_genes_seq <- expr_genes(avg_recv_seq)
send_genes_ctrl <- expr_genes(avg_send_ctrl)
recv_genes_ctrl <- expr_genes(avg_recv_ctrl)
lr_net <- OmnipathR::omnipath_interactions() %>%
  filter(consensus_direction==1, consensus_stimulation==1) %>%
  transmute(from=toupper(source_genesymbol), to=toupper(target_genesymbol)) %>% distinct()
# STEP 9: Identify L-R pairs
lr_seq <- lr_net %>% filter(from %in% toupper(send_genes_seq) & to %in% toupper(recv_genes_seq))
lr_ctrl <- lr_net %>% filter(from %in% toupper(send_genes_ctrl) & to %in% toupper(recv_genes_ctrl))
cat("L-R pairs Seizure:",nrow(lr_seq),"Control:",nrow(lr_ctrl),"\n")

# STEP 10: Drug repurposing for seizure ligands
# Use small molecule-protein interactions (drug-targets) from OmniPath
drug_targs <- OmnipathR::import_small_molecule_protein_interactions()
# Filter for approved drugs: keep only entries with source being known drug names
# Here we assume source column contains drug compound names or IDs
# If needed, map to DrugBank IDs separately

# Identify drugs targeting our ligands
potential_drugs <- drug_targs %>%
  filter(toupper(target_genesymbol) %in% unique(lr_seq$from))
cat("Potential drugs targeting seizure ligands:", nrow(potential_drugs), "
")
print(head(potential_drugs))
drug_targs <- OmnipathR::small_molecule_protein_interactions()()
# Filter for approved drugs: keep only entries with source being known drug names
# Here we assume source column contains drug compound names or IDs
# If needed, map to DrugBank IDs separately

# Identify drugs targeting our ligands
potential_drugs <- drug_targs %>%
  filter(toupper(target_genesymbol) %in% unique(lr_seq$from))
cat("Potential drugs targeting seizure ligands:", nrow(potential_drugs), "
")
print(head(potential_drugs))
small_mol_targs <- OmnipathR::small_molecule()

# Filter for approved drugs if a status column exists
if("status" %in% colnames(small_mol_targs)) {
  drug_targs <- small_mol_targs %>% filter(status == "approved")
} else {
  drug_targs <- small_mol_targs
}

# Identify drugs targeting our seizure ligands
potential_drugs <- drug_targs %>%
  filter(toupper(target_genesymbol) %in% unique(lr_seq$from))

cat("Potential drugs targeting seizure ligands:", nrow(potential_drugs), "
")
print(head(potential_drugs))
# STEP 9b: Plot L-R dot table comparing Seizure vs Control
library(ggplot2)
# Count occurrences of each ligand-receptor pair (binary presence)
lr_df <- bind_rows(
  lr_seq %>% mutate(Condition="Seizure"),
  lr_ctrl %>% mutate(Condition="Control")
)
# Create dot plot data: count per pair
lr_plot_df <- lr_df %>%
  group_by(Condition, from, to) %>%
  summarize(count = n(), .groups="drop")
# Basic dot plot
ggplot(lr_plot_df, aes(x=from, y=to, size=count, color=Condition)) +
  geom_point(alpha=0.7) +
  theme(axis.text.x = element_text(angle=90, hjust=1, size=6),
        axis.text.y = element_text(size=6)) +
  labs(title="Ligand-Receptor Pairs: Seizure vs Control", x="Ligand", y="Receptor", size="Count")
,"Control:",nrow(lr_ctrl),"\n")

# STEP 10: Drug repurposing for seizure ligands
# Use small molecule–protein interactions (drug–targets) from OmniPath
# The `small_molecule()` function provides drug–target interactions
small_mol_targs <- OmnipathR::small_molecule()

# Filter for approved drugs if a status column exists
if("status" %in% colnames(small_mol_targs)) {
  drug_targs <- small_mol_targs %>% filter(status == "approved")
} else {
  drug_targs <- small_mol_targs
}

# Identify drugs targeting our seizure ligands
potential_drugs <- drug_targs %>%
  filter(toupper(target_genesymbol) %in% unique(lr_seq$from))

cat("Potential drugs targeting seizure ligands:", nrow(potential_drugs), "
")
print(head(potential_drugs))
write.csv(lr_seq, "lr_pairs_seizure.csv", row.names = FALSE)
write.csv(lr_ctrl, "lr_pairs_control.csv", row.names = FALSE)
# STEP 9b: Compare and rank L-R differences between Seizure and Control
# Create presence matrix for each pair
lr_all <- full_join(
  lr_seq %>% mutate(Seizure=1) %>% select(from,to,Seizure),
  lr_ctrl %>% mutate(Control=1) %>% select(from,to,Control),
  by=c("from","to")
) %>% replace_na(list(Seizure=0, Control=0))

# Identify pairs unique or enriched in Seizure
lr_all <- lr_all %>%
  mutate(
    difference = Seizure - Control,
    status = case_when(
      difference==1 ~ "Seizure_only",
      difference==0 & Seizure==1 ~ "Both",
      difference==-1 ~ "Control_only",
      TRUE ~ "None"
    )
  )

# Rank by difference (Seizure_only highest), then by Seizure count
lr_ranked <- lr_all %>% arrange(desc(difference), desc(Seizure))

# Save ranked table
write.csv(lr_ranked, "lr_pairs_ranked.csv", row.names=FALSE)

# Print top 10 pairs most specific to seizure
cat("Top 10 L-R pairs specific to seizure:
")
print(head(filter(lr_ranked, status=="Seizure_only"),10))

# Dot plot of top 20 ranked pairs
top20 <- head(lr_ranked,20)
ggplot(top20, aes(x=from, y=to)) +
  geom_point(aes(size=Seizure, color=status), alpha=0.8) +
  theme(axis.text.x=element_text(angle=90,hjust=1,size=6), axis.text.y=element_text(size=6)) +
  labs(title="Top 20 Ranked L-R Differences: Seizure vs Control", x="Ligand", y="Receptor")




# STEP 2: Read inputs
# metadata may be CSV or Excel (e.g., metadata.csv, metadata.xlsx, metadata0.xlsx)
meta_files <- list.files(pattern = "metadata.*\.csv$|metadata.*\.xlsx$")
if (length(meta_files) == 0) stop("No metadata file found matching 'metadata*.csv/xlsx'")
meta_file <- meta_files[1]
if (grepl("\.xlsx$", meta_file, ignore.case = TRUE)) {
  metadata <- read_excel(meta_file)
} else {
  metadata <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
}
# Ensure metadata has Sample_ID column
if (!"Sample_ID" %in% colnames(metadata)) {
  names(metadata)[1] <- "Sample_ID"
}

# expression matrix: first col Probe, second Symbol, rest are DSP sample columns
expr_df <- read.csv("normalized_expression_matrix.csv", stringsAsFactors = FALSE, check.names = FALSE)("normalized_expression_matrix.csv", stringsAsFactors = FALSE, check.names = FALSE)

# STEP 3: Prepare expression matrix
# set gene symbols as rownames and drop Probe/Symbol columns
# remove negative control probes
expr_df <- expr_df[!grepl("^NegProbe", expr_df$Symbol), ]
# set gene symbols as rownames
rownames(expr_df) <- expr_df$Symbol
expr_matrix <- expr_df[, -(1:2)]
# ensure column names (DSP IDs) are character and trimmed
colnames(expr_matrix) <- trimws(colnames(expr_matrix))

# STEP 4: Validate matching of metadata to expression columns
metadata$Sample_ID <- trimws(metadata$Sample_ID)
overlap <- intersect(metadata$Sample_ID, colnames(expr_matrix))
cat("Samples in both metadata & expression:", length(overlap), "\n")
if(length(overlap)==0) stop("No matching sample IDs. Check metadata vs expression colnames.")

# STEP 5: Define sender/receiver for each condition
get_samples <- function(tissue, group) {
  metadata %>% filter(Tissue==tissue & Group==group) %>% pull(Sample_ID) %>% intersect(colnames(expr_matrix))
}
# Seizure
send_seq <- get_samples("Tumour","Seizure")
recv_seq <- get_samples("Cortex","Seizure")
# Control
send_ctrl <- get_samples("Tumour","Control")
recv_ctrl <- get_samples("Cortex","Control")
cat("Seizure: senders",length(send_seq),"receivers",length(recv_seq),"\n")
cat("Control: senders",length(send_ctrl),"receivers",length(recv_ctrl),"\n")
if(length(send_seq)==0|length(recv_seq)==0) stop("No seizure group samples found after matching.")

# STEP 6: Compute average expression per gene
avg_expr <- function(mat, samples) rowMeans(mat[,samples,drop=FALSE])
avg_send_seq <- avg_expr(expr_matrix, send_seq)
avg_recv_seq <- avg_expr(expr_matrix, recv_seq)
avg_send_ctrl <- avg_expr(expr_matrix, send_ctrl)
avg_recv_ctrl <- avg_expr(expr_matrix, recv_ctrl)

# STEP 7: Define expressed genes (any expression > 0)
expr_genes <- function(x) names(x[x>0])
send_genes_seq <- expr_genes(avg_send_seq)
recv_genes_seq <- expr_genes(avg_recv_seq)
send_genes_ctrl <- expr_genes(avg_send_ctrl)
recv_genes_ctrl <- expr_genes(avg_recv_ctrl)

# STEP 8: Build ligand-receptor network from OmniPath
lr_net <- OmnipathR::omnipath_interactions() %>%
  filter(consensus_direction==1, consensus_stimulation==1) %>%
  transmute(from=toupper(source_genesymbol), to=toupper(target_genesymbol)) %>% distinct()

# STEP 9: Identify L-R pairs
lr_seq <- lr_net %>% filter(from %in% toupper(send_genes_seq) & to %in% toupper(recv_genes_seq))
lr_ctrl <- lr_net %>% filter(from %in% toupper(send_genes_ctrl) & to %in% toupper(recv_genes_ctrl))
cat("L-R pairs Seizure:",nrow(lr_seq),"Control:",nrow(lr_ctrl),"
")

# Print first few L-R pairs for inspection
cat("First 10 Seizure L-R pairs:
")
print(head(lr_seq,10))
cat("First 10 Control L-R pairs:
")
print(head(lr_ctrl,10))

# After identifying L-R pairs, save them to CSVs
write.csv(lr_seq, "lr_pairs_seizure.csv", row.names = FALSE)
write.csv(lr_ctrl, "lr_pairs_control.csv", row.names = FALSE)

# STEP 9b: Compare and rank L-R differences between Seizure and Control
# Create presence matrix for each pair
lr_all <- full_join(
  lr_seq %>% mutate(Seizure=1) %>% select(from,to,Seizure),
  lr_ctrl %>% mutate(Control=1) %>% select(from,to,Control),
  by=c("from","to")
) %>% replace_na(list(Seizure=0, Control=0))

# Identify pairs unique or enriched in Seizure
lr_all <- lr_all %>%
  mutate(
    difference = Seizure - Control,
    status = case_when(
      difference==1 ~ "Seizure_only",
      difference==0 & Seizure==1 ~ "Both",
      difference==-1 ~ "Control_only",
      TRUE ~ "None"
    )
  )

# Rank by difference (Seizure_only highest), then by Seizure count
lr_ranked <- lr_all %>% arrange(desc(difference), desc(Seizure))

# Save ranked table
write.csv(lr_ranked, "lr_pairs_ranked.csv", row.names=FALSE)

# Print top 10 pairs most specific to seizure
cat("Top 10 L-R pairs specific to seizure:
")
print(head(filter(lr_ranked, status=="Seizure_only"),10))

# Dot plot of top 20 ranked pairs
top20 <- head(lr_ranked,20)
ggplot(top20, aes(x=from, y=to)) +
  geom_point(aes(size=Seizure, color=status), alpha=0.8) +
  theme(axis.text.x=element_text(angle=90,hjust=1,size=6), axis.text.y=element_text(size=6)) +
  labs(title="Top 20 Ranked L-R Differences: Seizure vs Control", x="Ligand", y="Receptor")

# assume lr_seq and lr_ctrl are tibbles with columns: from, to

library(dplyr)
library(ggplot2)
library(tidyr)

# 1. build combined presence table
lr_all <- full_join(
  lr_seq    %>% mutate(Seizure = 1) %>% select(from,to,Seizure),
  lr_ctrl   %>% mutate(Control = 1) %>% select(from,to,Control),
  by = c("from","to")
) %>% replace_na(list(Seizure=0, Control=0))

# 2. compute difference & rank
lr_diff <- lr_all %>%
  mutate(
    diff = Seizure - Control,
    status = case_when(
      diff == 1 ~ "Seizure_only",
      diff == 0 & Seizure==1 ~ "Both",
      diff == -1 ~ "Control_only",
      TRUE ~ "None"
    )
  ) %>%
  arrange(desc(diff), desc(Seizure)) 

# write out full ranked table
write.csv(lr_diff, "lr_pairs_ranked.csv", row.names=FALSE)

# 3. select top 20 by diff then seizure count
top20 <- lr_diff %>% slice_head(n=20)

# 4. dot‐plot: ligand on x, receptor on y
ggplot(top20, aes(x=from, y=to)) +
  geom_point(aes(size = Seizure, color = status), alpha=0.8) +
  scale_size_continuous(name="Seizure presence") +
  labs(
    title="Top 20 Ranked Ligand–Receptor Differences\nSeizure vs Control",
    x="Ligand", y="Receptor"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, size=8),
    axis.text.y = element_text(size=8)
  )
# libraries
library(dplyr)
library(tidyr)
library(ggplot2)

# — assume lr_seq and lr_ctrl already exist in your workspace —
# lr_seq: data.frame/tibble of Seizure L-R pairs with columns (from, to)
# lr_ctrl: data.frame/tibble of Control L-R pairs with columns (from, to)

# 1) Merge presence/absence
lr_all <- full_join(
  lr_seq  %>% mutate(Seizure=1) %>% select(from,to,Seizure),
  lr_ctrl %>% mutate(Control=1) %>% select(from,to,Control),
  by=c("from","to")
) %>%
  replace_na(list(Seizure=0, Control=0))

# 2) Compute difference and status, then rank
lr_diff <- lr_all %>%
  mutate(
    diff = Seizure - Control,
    status = case_when(
      diff == 1                  ~ "Seizure_only",
      diff == 0 & Seizure == 1    ~ "Both",
      diff == -1                 ~ "Control_only",
      TRUE                        ~ "None"
    )
  ) %>%
  arrange(desc(diff), desc(Seizure))

# 3) Export full ranked table
write.csv(lr_diff, "lr_pairs_ranked.csv", row.names=FALSE)

# 4) Take the top 20 by this ranking
top20 <- lr_diff %>% slice_head(n=20)

# 5) Plot them
ggplot(top20, aes(x=from, y=to)) +
  geom_point(aes(size=Seizure, color=status), alpha=0.8) +
  scale_size_continuous(name="Seizure presence") +
  labs(
    title="Top 20 Ligand–Receptor Pairs: Seizure vs Control",
    x="Ligand", y="Receptor"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle=45, hjust=1, size=8),
    axis.text.y = element_text(size=8)
  )
library(dplyr)
library(tidyr)
library(broom)    # to tidy test results

# assume you have:
#   lr_seq  – tibble of L-R pairs detected in each Seizure sample (with sample column)
#   lr_ctrl – same for Control
#   expr_sender, expr_receiver – expression matrices (genes × samples)

# For demonstration, we’ll reconstruct a presence/absence matrix per pair:
# 1) Build a data.frame listing each sample’s detection of each pair
build_presence_df <- function(lr_pairs, samples, condition) {
  # lr_pairs: tibble with from,to
  # samples: vector of sample IDs in that condition
  # condition: “Seizure” or “Control”
  expand.grid(
    from = lr_pairs$from,
    to   = lr_pairs$to,
    sample = samples,
    stringsAsFactors = FALSE
  ) %>%
    mutate(present = 1, Condition = condition)
}

# presence in each group
pres_seq  <- build_presence_df(lr_seq,  send_seq,  "Seizure")
pres_ctrl <- build_presence_df(lr_ctrl, send_ctrl, "Control")

# combine and fill zeros
pres_all <- bind_rows(pres_seq, pres_ctrl) %>%
  complete(from, to, sample, Condition, fill = list(present = 0)) %>%
  group_by(from,to,Condition) %>%
  summarize(detected = sum(present), total = n(), .groups="drop") %>%
  pivot_wider(names_from = Condition, values_from = detected, values_fill = 0)

# pres_all now has columns: from,to, Control (count), Seizure (count)

# 1) Fisher’s Exact Test per pair
fish_results <- pres_all %>%
  rowwise() %>%
  mutate(
    # build contingency table:    Seizure_present, Seizure_absent; Control_present, Control_absent
    pval = fisher.test(matrix(c(Seizure, length(send_seq)-Seizure,
                                Control, length(send_ctrl)-Control), nrow=2))$p.value
  ) %>%
  ungroup() %>%
  mutate(adj.p = p.adjust(pval, method="BH")) %>%
  arrange(adj.p)

# fish_results now ranked by adjusted p-value

# 2) Expression-based score: mean(sender_expr[ligand])×mean(receiver_expr[receptor])
expr_score <- function(lig, rec) {
  mean(expr_sender[lig, send_seq]) * mean(expr_receiver[rec, recv_seq])
}
expr_df <- fish_results %>%
  rowwise() %>%
  mutate(
    exprScore = expr_score(from, to)
  ) %>%
  ungroup() %>%
  arrange(desc(exprScore))

# Merge both metrics
final_rank <- fish_results %>%
  left_join(expr_df %>% select(from,to,exprScore), by=c("from","to")) %>%
  arrange(adj.p, desc(exprScore))

# Export
write.csv(final_rank, "lr_pairs_with_significance.csv", row.names=FALSE)

# View top 10 most significant
head(final_rank,10)

# 1) Read your metadata (if not already in `meta`)
if (!exists("meta")) {
  if(!requireNamespace("readxl", quietly=TRUE)) install.packages("readxl")
  library(readxl)
  meta <- read_excel("metadata0.xlsx", col_names=TRUE)
}

# 2) Turn into a data.frame and set rownames
meta2 <- as.data.frame(meta, stringsAsFactors=FALSE)
rownames(meta2) <- meta2$Sample_ID

# 3) Quick check
head(meta2[, c("Sample_ID","Tissue","Segment","Group")], 5)

# 1) Subset samples
tm_samps <- meta2$Sample_ID[
  meta2$Tissue == "Tumour" & meta2$Segment == "Meningioma"
]
mat_tm <- expr_by_gene[, tm_samps, drop=FALSE]
# 0.1) Read in the normalized expression CSV
#     (first column = Probe, second = Symbol, then sample columns)
expr <- read.csv("normalized_expression_matrix.csv",
                 header = TRUE,
                 stringsAsFactors = FALSE,
                 check.names = FALSE)

# 0.2) Collapse multiple probes per gene by taking the mean
expr_by_gene <- aggregate(. ~ Symbol,
                          data = expr[, -1],   # drop Probe column
                          FUN  = mean)

# 0.3) Move Symbol into rownames
rownames(expr_by_gene) <- expr_by_gene$Symbol
expr_by_gene <- expr_by_gene[ , setdiff(colnames(expr_by_gene),"Symbol"), drop=FALSE]

# 0.4) Quick sanity
dim(expr_by_gene)        # genes × samples
head(expr_by_gene[,1:3])
# 1.1) Read the Excel if not already
if (!exists("meta")) {
  library(readxl)
  meta <- read_excel("metadata0.xlsx", col_names = TRUE)
}
meta2 <- as.data.frame(meta, stringsAsFactors=FALSE)
rownames(meta2) <- meta2$Sample_ID

# 1.2) Check
head(meta2[,c("Sample_ID","Tissue","Segment","Group")], 5)
# 2.1) Subset to Tumour–Meningioma samples
tm_samps <- meta2$Sample_ID[
  meta2$Tissue == "Tumour" &
    meta2$Segment == "Meningioma"
]
mat_tm <- expr_by_gene[, tm_samps, drop=FALSE]
# 1. Define your combined marker list
marker_tm <- list(
  # — Tumor/Meningioma cell states —
  Tumor_CNV_Positive    = c("VIM","MUC1","SSTR2A"),
  Mesenchymal           = c("VIM","FN1","CDH2","S100A4","SPARC","ACTA2"),
  Fibro_Cluster1        = c("PCNA","MKI67"),
  Fibro_Cluster2        = c("TGFBI","CTGF"),
  Fibro_Cluster3        = c("COL1A1","COL3A1","HLA-DRA","HLA-DPA1","HLA-DPB1"),
  Fib_Layer_Dural       = c("MGP","GJA1","FXYD5"),
  Fib_Layer_Arachnoid   = c("TAGLN","OGN"),
  Fib_Layer_Pia         = c("RDH10","GJB6","CRABP2"),
  Pericytes             = c("PDGFRB","RGS5","CSPG4"),
  VSMC                  = c("ACTA2","MYH11","CNN1"),
  Perivascular_StemLike = c("NOTCH3","NES"),
  Endothelial           = c("PECAM1","CDH5","VWF"),
  Endo_Fenestrated      = c("PLVAP"),
  Endo_BBB              = c("CLDN5"),
  # — Immune compartment —
  Tcell_Naive           = c("TCF7","IL7R"),
  Tcell_EM_CD4          = c("GZMA","IFNG"),
  Tcell_EM_CD8          = c("GZMB","PRF1"),
  TRM                   = c("CD69","ITGAE"),
  B_Cell                = c("MS4A1","CD79A"),
  NK_Cell               = c("NCR1","KLRD1"),
  Monocyte_Classical    = c("CD14","LYZ"),
  MDSC_like             = c("S100A8","S100A9","HLA-DRA"),
  BAM                   = c("LYVE1","MRC1"),
  Microglia_Like        = c("P2RY12","TMEM119"),
  DC_cDC                = c("ITGAX","CD1C"),
  DC_mig                = c("CCR7","LAMP3"),
  Mast                  = c("KIT","TPSAB1"),
  CSC                   = c("CXCR4","CXCR7","PROM1"),
  MSC                   = c("NT5E","THY1","ENG")
)

# 2. Subset to your Tumour–Meningioma segments
tm_samps <- meta2$Sample_ID[
  meta2$Tissue=="Tumour" & meta2$Segment=="Meningioma"
]
mat_tm <- expr_by_gene[, tm_samps, drop=FALSE]

# 3. Compute mean‐marker scores and Z‐score
cell_scores_tm <- sapply(marker_tm, function(markers){
  genes <- intersect(markers, rownames(mat_tm))
  colMeans(mat_tm[genes, , drop=FALSE], na.rm=TRUE)
})
cell_scores_tm_z <- scale(cell_scores_tm)
rownames(cell_scores_tm_z) <- tm_samps  # samples as rows

# 4. Heatmap
library(pheatmap)
pheatmap(cell_scores_tm_z,
         annotation_row = meta2[tm_samps,"Group",drop=FALSE],
         main = "Tumour–Meningioma: Cell-Type Z-Scores")

# 5. Boxplots by Group
library(reshape2); library(ggplot2)
df_tm <- as.data.frame(cell_scores_tm_z)
df_tm$Sample_ID <- rownames(df_tm)
long_tm <- melt(df_tm, id.vars="Sample_ID",
                variable.name="CellType", value.name="Zscore")
long_tm <- merge(long_tm,
                 meta2[,c("Sample_ID","Group")],
                 by="Sample_ID")

ggplot(long_tm, aes(x=CellType, y=Zscore, fill=Group)) +
  geom_boxplot(position=position_dodge(0.8)) +
  stat_compare_means(aes(group=Group),
                     method="wilcox.test",
                     label="p.signif",
                     position=position_dodge(0.8)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  labs(title="Tumour–Meningioma: Meningioma-State & Immune",
       x="", y="Z-scored expression")
# install ggpubr if you haven’t already
if (!requireNamespace("ggpubr", quietly=TRUE)) install.packages("ggpubr")
library(ggpubr)

library(ggpubr)  # for stat_compare_means()

# define the comparison
cmp <- list(c("Control", "Seizure"))

ggplot(long_tm, aes(x = CellType, y = Zscore, fill = Group)) +
  geom_boxplot(position = position_dodge(0.8)) +
  stat_compare_means(
    comparisons = cmp,
    method      = "wilcox.test",
    label       = "p.signif",
    position    = position_dodge(0.8)
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Tumour–Meningioma: Meningioma-State & Immune",
    x     = NULL,
    y     = "Z-scored expression"
  )

# 0) Libraries
if(!requireNamespace("pheatmap", quietly=TRUE)) install.packages("pheatmap")
if(!requireNamespace("tidyr",    quietly=TRUE)) install.packages("tidyr")
if(!requireNamespace("dplyr",    quietly=TRUE)) install.packages("dplyr")
if(!requireNamespace("ggplot2",  quietly=TRUE)) install.packages("ggplot2")
if(!requireNamespace("ggpubr",   quietly=TRUE)) install.packages("ggpubr")

library(pheatmap)
library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)

# 1) Recompute & clean cell_scores_tm_z (skip if already in env)
# --------------------------------------------------------------
# marker_tm and mat_tm should already exist from your prior chunk

# Compute raw scores
cell_scores_tm <- sapply(marker_tm, function(markers){
  genes <- intersect(markers, rownames(mat_tm))
  if(length(genes)==0) return(rep(NA, ncol(mat_tm)))
  colMeans(mat_tm[genes, , drop=FALSE], na.rm=TRUE)
})
rownames(cell_scores_tm) <- tm_samps

# Drop any all-NA columns (no markers present)
keep <- !apply(cell_scores_tm, 2, function(x) all(is.na(x)))
cell_scores_tm <- cell_scores_tm[,keep, drop=FALSE]

# Z-score
cell_scores_tm_z <- scale(cell_scores_tm)

# 2) Build long-form table
# ------------------------
df_tm <- as.data.frame(cell_scores_tm_z) %>%
  rownames_to_column("Sample_ID")

long_tm <- df_tm %>%
  pivot_longer(-Sample_ID, names_to="CellType", values_to="Zscore") %>%
  left_join(meta2 %>% select(Sample_ID, Group), by="Sample_ID") %>%
  filter(!is.na(Zscore))

# 3) Define immune vs nonimmune cell‐type sets
# ---------------------------------------------
immune_types <- c(
  "Tcell_Naive","Tcell_EM_CD4","Tcell_EM_CD8","TRM",
  "B_Cell","NK_Cell","Monocyte_Classical","MDSC_like",
  "BAM","Microglia_Like","DC_cDC","DC_mig","Mast"
)
nonimmune_types <- setdiff(unique(long_tm$CellType), immune_types)

# 4) Plot: Immune only
# ---------------------
cmp <- list(c("Control","Seizure"))

long_imm <- filter(long_tm, CellType %in% immune_types)

ggplot(long_imm, aes(x = CellType, y = Zscore, fill = Group)) +
  geom_boxplot(position = position_dodge(0.8)) +
  stat_compare_means(
    comparisons = cmp,
    method      = "wilcox.test",
    label       = "p.signif",
    position    = position_dodge(0.8),
    hide.ns     = TRUE
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle=45, hjust=1),
    plot.title  = element_text(hjust=0.5)
  ) +
  labs(
    title = "Tumour–Meningioma: Immune Cell Scores by Group",
    x     = "", y = "Z-scored mean-marker expression"
  )

# 5) Plot: Non‐immune (meningioma‐state & stromal)
# ------------------------------------------------
long_non <- filter(long_tm, CellType %in% nonimmune_types)

ggplot(long_non, aes(x = CellType, y = Zscore, fill = Group)) +
  geom_boxplot(position = position_dodge(0.8)) +
  stat_compare_means(
    comparisons = cmp,
    method      = "wilcox.test",
    label       = "p.signif",
    position    = position_dodge(0.8),
    hide.ns     = TRUE
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle=45, hjust=1),
    plot.title  = element_text(hjust=0.5)
  ) +
  labs(
    title = "Tumour–Meningioma: Tumor/Stromal Cell Scores by Group",
    x     = "", y = "Z-scored mean-marker expression"
  )
library(dplyr)
library(ggplot2)
library(ggpubr)

# 1) Compute per‐CellType differences
# ------------------------------------
# immune
diff_imm <- long_imm2 %>%
  group_by(CellType) %>%
  summarize(
    mean_ctrl = mean(Zscore[Group=="Control"]),
    mean_seq  = mean(Zscore[Group=="Seizure"]),
    diff       = abs(mean_ctrl - mean_seq)
  ) %>%
  arrange(desc(diff))

# nonimmune
diff_non <- long_non2 %>%
  group_by(CellType) %>%
  summarize(
    mean_ctrl = mean(Zscore[Group=="Control"]),
    mean_seq  = mean(Zscore[Group=="Seizure"]),
    diff       = abs(mean_ctrl - mean_seq)
  ) %>%
  arrange(desc(diff))

# 2) Reorder factor levels in the long data
# ------------------------------------------
long_imm2$CellType <- factor(
  long_imm2$CellType,
  levels = diff_imm$CellType
)
long_non2$CellType <- factor(
  long_non2$CellType,
  levels = diff_non$CellType
)

# 3) Define comparison list
cmp <- list(c("Control","Seizure"))

# 4) Plot Immune (ordered)
# -------------------------
p_imm_ord <- ggplot(long_imm2, aes(x = CellType, y = Zscore, fill = Group)) +
  geom_boxplot(position = position_dodge(0.8)) +
  stat_compare_means(
    comparisons = cmp,
    method      = "wilcox.test",
    label       = "p.signif",
    position    = position_dodge(0.8),
    hide.ns     = TRUE
  ) +
  scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title  = element_text(hjust = 0.5)
  ) +
  labs(
    title = "Tumour–Meningioma: Immune Cell Scores (sorted by Δ mean)",
    x     = NULL,
    y     = "Z-scored expression"
  )
print(p_imm_ord)

# 0) Load required packages
if (!requireNamespace("dplyr", quietly=TRUE))   install.packages("dplyr")
if (!requireNamespace("tidyr", quietly=TRUE))   install.packages("tidyr")
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
if (!requireNamespace("ggpubr", quietly=TRUE))  install.packages("ggpubr")
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# 1) Define Tumour–Meningioma marker list (meningioma states + immune)
marker_tm <- list(
  "Tumor CNV Positive"        = c("VIM","MUC1","SSTR2A"),
  "Mesenchymal"               = c("VIM","FN1","CDH2","S100A4","SPARC","ACTA2"),
  "Fibroblast Prolif"         = c("PCNA","MKI67"),
  "Fibroblast TGFβ-Activated" = c("TGFBI","CTGF"),
  "Fibroblast ECM/Immune"     = c("COL1A1","COL3A1","HLA-DRA","HLA-DPA1","HLA-DPB1"),
  "Dural Fibroblast"          = c("MGP","GJA1","FXYD5"),
  "Arachnoid Fibroblast"      = c("TAGLN","OGN"),
  "Pia Fibroblast"            = c("RDH10","GJB6","CRABP2"),
  "Pericytes"                 = c("PDGFRB","RGS5","CSPG4"),
  "VSMC"                      = c("ACTA2","MYH11","CNN1"),
  "Perivascular Stem-like"    = c("NOTCH3","NES"),
  "Endothelial"               = c("PECAM1","CDH5","VWF"),
  "Fenestrated Endothelial"   = c("PLVAP"),
  "BBB Endothelial"           = c("CLDN5"),
  "T cell Naive"              = c("TCF7","IL7R"),
  "T cell EM CD4"             = c("GZMA","IFNG"),
  "T cell EM CD8"             = c("GZMB","PRF1"),
  "TRM"                       = c("CD69","ITGAE"),
  "B cell"                    = c("MS4A1","CD79A"),
  "NK cell"                   = c("NCR1","KLRD1"),
  "Monocyte Classical"        = c("CD14","LYZ"),
  "MDSC-like"                 = c("S100A8","S100A9","HLA-DRA"),
  "BAM"                       = c("LYVE1","MRC1"),
  "Microglia-like"            = c("P2RY12","TMEM119"),
  "DC cDC-like"               = c("ITGAX","CD1C"),
  "DC mig"                    = c("CCR7","LAMP3"),
  "Mast cell"                 = c("KIT","TPSAB1"),
  "Cancer Stem-like"          = c("CXCR4","CXCR7","PROM1"),
  "Mesenchymal Stem-like"     = c("NT5E","THY1","ENG")
)

# 2) Subset to Tumour–Meningioma samples and expression matrix
tm_samps <- meta2$Sample_ID[meta2$Tissue=="Tumour" & meta2$Segment=="Meningioma"]
mat_tm   <- expr_by_gene[, tm_samps, drop=FALSE]

# 3) Compute mean-marker scores and Z-score
cell_scores_tm <- sapply(marker_tm, function(markers){
  genes <- intersect(markers, rownames(mat_tm))
  if (length(genes)==0) return(rep(NA, ncol(mat_tm)))
  colMeans(mat_tm[genes, , drop=FALSE], na.rm=TRUE)
})
rownames(cell_scores_tm) <- tm_samps
cell_scores_tm_z <- scale(cell_scores_tm)

# 4) Build long-format dataframe and merge Group
long_tm <- as.data.frame(cell_scores_tm_z) %>%
  rownames_to_column("Sample_ID") %>%
  pivot_longer(-Sample_ID, names_to="CellType", values_to="Zscore") %>%
  left_join(meta2 %>% select(Sample_ID, Group), by="Sample_ID") %>%
  filter(!is.na(Zscore))

# 5) Split immune vs non-immune
immune_types <- c("T cell Naive","T cell EM CD4","T cell EM CD8","TRM",
                  "B cell","NK cell","Monocyte Classical","MDSC-like",
                  "BAM","Microglia-like","DC cDC-like","DC mig","Mast cell")
long_imm <- filter(long_tm, CellType %in% immune_types)
long_non <- filter(long_tm, !(CellType %in% immune_types))

# 6) Keep only CellTypes with both groups present
long_imm  <- long_imm  %>% group_by(CellType) %>% filter(n_distinct(Group)==2) %>% ungroup()
long_non  <- long_non  %>% group_by(CellType) %>% filter(n_distinct(Group)==2) %>% ungroup()

# 7) Compute |Δmean| per CellType and reorder
diff_imm <- long_imm %>%
  group_by(CellType) %>%
  summarize(diff = abs(mean(Zscore[Group=="Control"]) - mean(Zscore[Group=="Seizure"]))) %>%
  arrange(desc(diff))
long_imm$CellType <- factor(long_imm$CellType, levels=diff_imm$CellType)

diff_non <- long_non %>%
  group_by(CellType) %>%
  summarize(diff = abs(mean(Zscore[Group=="Control"]) - mean(Zscore[Group=="Seizure"]))) %>%
  arrange(desc(diff))
long_non$CellType <- factor(long_non$CellType, levels=diff_non$CellType)

# 8) Define comparison
cmp <- list(c("Control","Seizure"))

# 9) Plot Immune (ordered)
p_imm <- ggplot(long_imm, aes(x=CellType, y=Zscore, fill=Group)) +
  geom_boxplot(position=position_dodge(0.8)) +
  stat_compare_means(comparisons=cmp, method="wilcox.test",
                     label="p.signif", hide.ns=TRUE,
                     position=position_dodge(0.8)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle=45, hjust=1),
        plot.title = element_text(hjust=0.5)) +
  labs(title="Tumour–Meningioma: Immune Cell Scores (Δ-sorted)",
       x=NULL, y="Z-scored expression")

# 10) Plot Non-Immune (ordered)
p_non <- ggplot(long_non, aes(x=CellType, y=Zscore, fill=Group)) +
  geom_boxplot(position=position_dodge(0.8)) +
  stat_compare_means(comparisons=cmp, method="wilcox.test",
                     label="p.signif", hide.ns=TRUE,
                     position=position_dodge(0.8)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle=45, hjust=1),
        plot.title = element_text(hjust=0.5)) +
  labs(title="Tumour–Meningioma: Tumor/Stromal Scores (Δ-sorted)",
       x=NULL, y="Z-scored expression")

# 11) Print plots
print(p_imm)
print(p_non)
# 1) Combine your immune and non‐immune difference tables
diff_all <- bind_rows(
  diff_imm  %>% mutate(Category = "Immune"),
  diff_non  %>% mutate(Category = "Tumor/Stromal")
)

# 2) (Optional) also compute per‐CellType variance difference
var_all <- long_tm %>%
  group_by(CellType, Group) %>%
  summarize(Var = var(Zscore), .groups="drop") %>%
  pivot_wider(names_from=Group, values_from=Var, names_prefix="Var_") %>%
  mutate(Var_diff = abs(Var_Control - Var_Seizure))

# 3) Join the variance info if you want
diff_full <- left_join(diff_all, var_all, by="CellType")

# 4) Save to CSV
write.csv(diff_full,
          file = "celltype_group_differences.csv",
          row.names = FALSE)

cat("Wrote cell-type differences to", normalizePath("celltype_group_differences.csv"), "\n")
# 1) Load necessary packages
if(!requireNamespace("pheatmap", quietly=TRUE)) install.packages("pheatmap")
if(!requireNamespace("dplyr", quietly=TRUE))   install.packages("dplyr")
if(!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
library(pheatmap)
library(dplyr)
library(ggplot2)

# 2) Define which cellTypes are “immune” vs “stromal”
immune_ct <- c("T cell Naive","T cell EM CD4","T cell EM CD8","TRM",
               "B cell","NK cell","Monocyte Classical","MDSC-like",
               "BAM","Microglia-like","DC cDC-like","DC mig","Mast cell")
stromal_ct <- setdiff(colnames(cell_scores_tm_z), immune_ct)

# 3) Compute per-ROI summary scores
summary_scores <- data.frame(
  Sample_ID   = rownames(cell_scores_tm_z),
  ImmuneScore = rowMeans(cell_scores_tm_z[, intersect(immune_ct, colnames(cell_scores_tm_z))], na.rm=TRUE),
  StromaScore = rowMeans(cell_scores_tm_z[, intersect(stromal_ct, colnames(cell_scores_tm_z))], na.rm=TRUE)
)

# 4) Cluster into two groups (k-means on the two scores)
set.seed(123)
km <- kmeans(summary_scores[,c("ImmuneScore","StromaScore")], centers=2)
summary_scores$Subtype <- factor(km$cluster, labels=c("Immune-rich","Stroma-rich"))

# 5) Merge back to metadata and test association with seizure
meta_sub <- meta2 %>% 
  filter(Sample_ID %in% summary_scores$Sample_ID) %>%
  left_join(summary_scores, by="Sample_ID")

# contingency table
tbl <- table(meta_sub$Subtype, meta_sub$Group)
print(tbl)

# Fisher’s exact test
fisher.test(tbl)

# 6) Visualize
#   A) Scatter of summary scores colored by subtype
ggplot(summary_scores, aes(x=StromaScore, y=ImmuneScore, color=Subtype)) +
  geom_point(size=4) +
  geom_text(aes(label=Sample_ID), hjust=1.1, vjust=1.1, size=2) +
  labs(x="Stromal z-score", y="Immune z-score", title="ROI subtypes by immune vs stroma") +
  theme_minimal()

#   B) Heatmap of full cell-type matrix, ordered by subtype
anno <- data.frame(Subtype = summary_scores$Subtype)
rownames(anno) <- summary_scores$Sample_ID
pheatmap(cell_scores_tm_z[anno$Sample_ID, ], 
         annotation_row = anno,
         show_rownames = FALSE,
         main = "Tumour–Meningioma ROIs clustered into Immune-rich vs Stroma-rich")
library(ggplot2)

# 1) Run PCA (samples × cell-types)
pca <- prcomp(cell_scores_tm_z, scale.=FALSE)

# 2) Build a plotting data.frame
pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  Sample_ID = rownames(pca$x),
  Group = meta2$Group[match(rownames(pca$x), meta2$Sample_ID)]
)

# 3) Plot
ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
  geom_point(size=3) +
  stat_ellipse(aes(fill=Group), alpha=0.2, geom="polygon") +
  labs(
    title="PCA of Tumour–Meningioma Cell-type Profiles",
    x="PC1 (…% var)", y="PC2 (…% var)"
  ) +
  theme_minimal()
# 1) k-means in PCA space (use first 3 PCs)
set.seed(42)
km <- kmeans(pca$x[,1:3], centers=2)
cluster <- factor(km$cluster, labels=c("Cluster1","Cluster2"))

# 2) Test association with Group
tbl <- table(cluster, pca_df$Group)
print(tbl)
print(fisher.test(tbl))

# 3) Visualize clusters on PC1/2
pca_df$Cluster <- cluster
ggplot(pca_df, aes(x=PC1, y=PC2, shape=Cluster, color=Group)) +
  geom_point(size=3) +
  labs(title="K-means clusters vs Group") +
  theme_bw()
# Re‐run PCA on Tumour–Meningioma AND Tumour–Immune segments together

# 0) Load packages
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
library(ggplot2)

# 1) Define your combined marker list (marker_tm from before)
#    — make sure marker_tm is already in your session

# 2) Subset to all Tumour segments, both Meningioma & Immune
tu_samps <- meta2$Sample_ID[
  meta2$Tissue=="Tumour" &
    meta2$Segment %in% c("Meningioma","Immune")
]

# 3) Build the expression matrix and compute cell‐type scores
mat_tu <- expr_by_gene[, tu_samps, drop=FALSE]

cell_scores_tu <- sapply(marker_tm, function(markers){
  genes <- intersect(markers, rownames(mat_tu))
  if(length(genes)==0) return(rep(NA, ncol(mat_tu)))
  colMeans(mat_tu[genes, , drop=FALSE], na.rm=TRUE)
})
rownames(cell_scores_tu) <- tu_samps
# drop any all‐NA columns
cell_scores_tu <- cell_scores_tu[, colSums(!is.na(cell_scores_tu))>0, drop=FALSE]

# 4) Z‐score across ROIs
cell_scores_tu_z <- scale(cell_scores_tu)

# 5) Run PCA
pca_tu <- prcomp(cell_scores_tu_z, center=FALSE, scale.=FALSE)

# 6) Build a plotting data.frame
var_exp <- pca_tu$sdev^2 / sum(pca_tu$sdev^2) * 100
pca_df <- data.frame(
  PC1 = pca_tu$x[,1],
  PC2 = pca_tu$x[,2],
  Sample_ID = rownames(pca_tu$x)
) %>%
  # add metadata for coloring/shaping
  merge(meta2[,c("Sample_ID","Segment","Group")], by="Sample_ID")

# 7) Plot PCA, coloring by Segment (Meningioma vs Immune) and shaping by Group
ggplot(pca_df, aes(x=PC1, y=PC2, color=Segment, shape=Group)) +
  geom_point(size=3) +
  stat_ellipse(aes(fill=Segment), alpha=0.2, geom="polygon", color=NA) +
  labs(
    x = sprintf("PC1 (%.1f%% var)", var_exp[1]),
    y = sprintf("PC2 (%.1f%% var)", var_exp[2]),
    title = "PCA of Tumour Cell‐Type Profiles\nIncluding Meningioma & Immune Segments"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    plot.title      = element_text(hjust=0.5)
  )
# 1) Load packages
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
if (!requireNamespace("dplyr",   quietly=TRUE)) install.packages("dplyr")
library(ggplot2)
library(dplyr)

# 2) Assume `cell_scores_tu_z` & `pca_tu` & `pca_df` exist from the combined tumour PCA

# 2A) Run k-means on the first two PCs of all tumour segments
set.seed(42)
km_tu <- kmeans(pca_tu$x[,1:2], centers = 2)

# 2B) Attach cluster labels
pca_df$Cluster <- factor(km_tu$cluster, labels = c("Cluster1","Cluster2"))

# 2C) Plot combined tumour PCA with k-means clusters
ggplot(pca_df, aes(x = PC1, y = PC2, color = Cluster, shape = Segment)) +
  geom_point(size=3) +
  labs(
    title = "Tumour segments: PCA + K-means (k=2)",
    x = sprintf("PC1 (%.1f%% var)", var_exp[1]),
    y = sprintf("PC2 (%.1f%% var)", var_exp[2])
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust=0.5))

# -------------------------------------------------------
# 3) Now repeat PCA + k-means for Tumour–Immune segments only

# 3A) Subset sample IDs
imm_samps <- meta2$Sample_ID[
  meta2$Tissue  == "Tumour" &
    meta2$Segment == "Immune"
]

# 3B) Compute cell-type scores (reuse marker_tm)
mat_imm <- expr_by_gene[, imm_samps, drop=FALSE]
cell_scores_imm <- sapply(marker_tm, function(markers){
  genes <- intersect(markers, rownames(mat_imm))
  if(length(genes)==0) return(rep(NA, ncol(mat_imm)))
  colMeans(mat_imm[genes, , drop=FALSE], na.rm=TRUE)
})
rownames(cell_scores_imm) <- imm_samps
# drop all-NA cols
cell_scores_imm <- cell_scores_imm[,colSums(!is.na(cell_scores_imm))>0]
# Z-score
cell_scores_imm_z <- scale(cell_scores_imm)

# 3C) PCA
pca_imm <- prcomp(cell_scores_imm_z, center=FALSE, scale.=FALSE)
var_imm <- pca_imm$sdev^2 / sum(pca_imm$sdev^2) * 100

# 3D) Build plot DF
pca_imm_df <- data.frame(
  PC1      = pca_imm$x[,1],
  PC2      = pca_imm$x[,2],
  Sample_ID = rownames(pca_imm$x)
) %>%
  left_join(meta2 %>% select(Sample_ID, Group), by="Sample_ID")

# 3E) k-means on PCs
set.seed(42)
km_imm <- kmeans(pca_imm$x[,1:2], centers = 2)
pca_imm_df$Cluster <- factor(km_imm$cluster, labels = c("Cluster1","Cluster2"))

# 3F) Plot tumour-immune PCA + clusters
ggplot(pca_imm_df, aes(x = PC1, y = PC2, color = Cluster, shape = Group)) +
  geom_point(size=3) +
  labs(
    title = "Tumour–Immune segments: PCA + K-means (k=2)",
    x = sprintf("PC1 (%.1f%% var)", var_imm[1]),
    y = sprintf("PC2 (%.1f%% var)", var_imm[2])
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust=0.5))
# Pathway analysis on the “tumour-all” DGE results
# (this combines meningioma and immune segments)

# 0) Install & load required packages
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
pkgs <- c("clusterProfiler","org.Hs.eg.db","ReactomePA","enrichplot",
          "msigdbr","fgsea","SPIA","GSVA","GSVAdata")
for (p in pkgs) {
  if (!requireNamespace(p, quietly=TRUE)) BiocManager::install(p)
  library(p, character.only=TRUE)
}
library(ggplot2)

# 1) Read your tumour-all DGE CSV
#    Replace with your actual filename
dge_tumour_all <- read.csv("DE_Tumour_sigThresh.csv", stringsAsFactors=FALSE)

# 2) Prepare ranked gene list (logFC named by Entrez ID)
# 2A) Map SYMBOL → ENTREZID
mapping <- bitr(
  dge_tumour_all$Symbol,
  fromType   = "SYMBOL",
  toType     = "ENTREZID",
  OrgDb      = org.Hs.eg.db
)
# 2B) Build a named vector of logFC, dropping NAs
geneList <- dge_tumour_all$logFC[match(mapping$SYMBOL, dge_tumour_all$Symbol)]
names(geneList) <- mapping$ENTREZID
geneList <- sort(geneList, decreasing=TRUE)

# 3) ORA on significant genes (adj.P.Val < 0.05)
sig_entrez <- mapping$ENTREZID[match(
  subset(dge_tumour_all, adj.P.Val < 0.05)$Symbol,
  mapping$SYMBOL
)]
sig_entrez <- na.omit(sig_entrez)

# 3A) GO Biological Process
ego <- enrichGO(gene         = sig_entrez,
                OrgDb        = org.Hs.eg.db,
                ont          = "BP",
                pAdjustMethod= "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 0.1,
                readable     = TRUE)
dotplot(ego, showCategory=20) + ggtitle("Tumour-All: GO BP ORA")

# 3B) KEGG ORA
ekk <- enrichKEGG(gene         = sig_entrez,
                  organism     = 'hsa',
                  pAdjustMethod= "BH",
                  pvalueCutoff = 0.1)
dotplot(ekk, showCategory=15) + ggtitle("Tumour-All: KEGG ORA")

# 3C) Reactome ORA
erp <- enrichPathway(gene         = sig_entrez,
                     organism     = "human",
                     pAdjustMethod= "BH",
                     pvalueCutoff = 0.05)
dotplot(erp, showCategory=15) + ggtitle("Tumour-All: Reactome ORA")

# 4) Preranked GSEA (Hallmark + GO BP)
# 4A) Hallmark
halls <- msigdbr("Homo sapiens", category="H") %>%
  split(x=.$entrez_gene, f=.$gs_name)
fg_hall <- fgsea(pathways=halls, stats=geneList,
                 minSize=15, maxSize=500, nperm=10000)
top_hall <- fg_hall[order(fg_hall$padj),][1:10,]
ggplot(top_hall, aes(reorder(pathway, NES), NES)) +
  geom_col(aes(fill=padj<0.05)) + coord_flip() +
  labs(x="", title="Tumour-All: GSEA Hallmark") +
  scale_fill_manual(values=c("TRUE"="firebrick","FALSE"="grey"))

# 5A) Prepare the ‘de’ vector for SPIA
#    We want all Entrez IDs with |logFC| > 1 & adj.P.Val < 0.05
sig_syms <- subset(dge_tumour_all, abs(logFC) > 1 & adj.P.Val < 0.05)$Symbol
sig_entrez <- mapping$ENTREZID[mapping$SYMBOL %in% sig_syms]

# geneList is your named logFC vector (names=EntrezID)
de <- geneList[sig_entrez]
# drop any NAs (in case some symbols didn’t map)
de <- de[!is.na(de)]

# 5B) Re‐run SPIA with the named fold‐changes
library(SPIA)
spia_res <- spia(
  de        = de,              # named numeric vector of logFC
  all       = names(geneList), # background = all tested Entrez IDs
  organism  = "hsa",
  nB        = 2000
)

# 5C) Inspect the top pathways
head(
  spia_res[order(spia_res$pG), c("Name","pNDE","pPERT","pG","FDR")],
  10
)
# See what columns SPIA returned
colnames(spia_res)
# 5C) Inspect the top 10 SPIA pathways
top_spia <- spia_res[order(spia_res$pG), c("Name","pNDE","pPERT","pG","pGFdr")]
head(top_spia, 20)
# 1) Prepare the SPIA results for plotting
top_spia <- spia_res[order(spia_res$pG), ]
# Take the top 10 pathways
top_spia <- head(top_spia, 15)
# Compute –log10(pG) and flag FDR-significant
top_spia$log10pG  <- -log10(top_spia$pG)
top_spia$Signif   <- top_spia$pGFdr < 0.05
# Clean up pathway names for display
top_spia$Name <- factor(top_spia$Name, levels=rev(top_spia$Name))

# 2) Plot: bar chart of –log10(pG)
library(ggplot2)
ggplot(top_spia, aes(x=log10pG, y=Name, fill=Signif)) +
  geom_col(width=0.6) +
  scale_fill_manual(values = c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(
    x     = expression(-log[10](italic(p[G]))),
    y     = NULL,
    fill  = "FDR < 0.05",
    title = "SPIA: Top Perturbed KEGG Pathways"
  ) +
  theme_bw() +
  theme(
    axis.text.y   = element_text(size=10),
    plot.title    = element_text(hjust=0.5),
    legend.position = "right"
  )
# 0) Install & load required packages
if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
if(!requireNamespace("msigdbr", quietly=TRUE)) BiocManager::install("msigdbr")
if(!requireNamespace("fgsea", quietly=TRUE))  BiocManager::install("fgsea")
if(!requireNamespace("dplyr", quietly=TRUE)) install.packages("dplyr")
if(!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")

library(msigdbr)
library(fgsea)
library(dplyr)
library(ggplot2)

# 1) Prepare your preranked vector: 
#    `geneList2` should be a named numeric vector of logFC,
#    names=EntrezIDs, sorted decreasingly.
#    Example:
# geneList2 <- sort(your_geneList2, decreasing=TRUE)

# 2A) Load Hallmark pathways
halls <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  select(gs_name, entrez_gene) %>%
  group_by(gs_name) %>%
  summarize(pathway = list(entrez_gene), .groups="drop") %>%
  deframe()

# 2B) Run GSEA with fgseaMultilevel
fg_hall <- fgseaMultilevel(
  pathways = halls,
  stats    = geneList2
)

# 2C) Get the top 10 by adjusted p-value
top_hall <- fg_hall %>%
  arrange(padj) %>%
  head(10)

# 2D) Plot
ggplot(top_hall, aes(x = reorder(pathway, NES), y = NES, fill = padj < 0.05)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(
    x     = NULL,
    y     = "Normalized Enrichment Score (NES)",
    fill  = "FDR < 0.05",
    title = "Tumour-All: GSEA Hallmark"
  ) +
  theme_minimal()


# 3A) Load GO Biological-Process pathways
go_bp <- msigdbr(
  species      = "Homo sapiens",
  category     = "C5",
  subcollection = "GO:BP"
) %>%
  select(gs_name, entrez_gene) %>%
  group_by(gs_name) %>%
  summarize(pathway = list(entrez_gene), .groups="drop") %>%
  deframe()

# 3B) Run GSEA on GO BP
fg_go <- fgseaMultilevel(
  pathways = go_bp,
  stats    = geneList2
)

# 3C) Top 10 GO BP
top_go <- fg_go %>%
  arrange(padj) %>%
  head(10)

# 3D) Plot
ggplot(top_go, aes(x = reorder(pathway, NES), y = NES, fill = padj < 0.05)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(
    x     = NULL,
    y     = "Normalized Enrichment Score (NES)",
    fill  = "FDR < 0.05",
    title = "Tumour-All: GSEA GO Biological Process"
  ) +
  theme_minimal()
# 0) Install & load required packages
if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
if(!requireNamespace("msigdbr", quietly=TRUE)) BiocManager::install("msigdbr")
if(!requireNamespace("fgsea",   quietly=TRUE)) BiocManager::install("fgsea")
if(!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")

library(msigdbr)
library(fgsea)
library(ggplot2)

# 1) Ensure you have your preranked vector:
#    geneList2 <- named numeric vector of logFC, names = Entrez IDs, sorted decreasingly.

# 2) Hallmark GSEA
# ----------------
# 2A) Fetch Hallmark gene‐sets
mh <- msigdbr(species="Homo sapiens", category="H")
# 2B) Build a list: names = gs_name, elements = vector of Entrez IDs
halls <- split(mh$entrez_gene, mh$gs_name)

# 2C) Run preranked GSEA with fgseaMultilevel
fg_hall <- fgseaMultilevel(
  pathways = halls,
  stats    = geneList2
)

# 2D) Extract top 10 by adjusted p-value
top_hall <- fg_hall[order(fg_hall$padj), ][1:10, ]

# 2E) Plot
ggplot(top_hall, aes(x = reorder(pathway, NES), y = NES, fill = padj < 0.05)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(
    x     = NULL,
    y     = "Normalized Enrichment Score (NES)",
    fill  = "FDR < 0.05",
    title = "Tumour-All: GSEA Hallmark"
  ) +
  theme_minimal()

# 3) GO Biological‐Process GSEA
# -----------------------------
# 3A) Fetch GO BP gene‐sets
gobp <- msigdbr(
  species       = "Homo sapiens",
  category      = "C5",
  subcollection = "GO:BP"
)
# 3B) Split into list
go_bp <- split(gobp$entrez_gene, gobp$gs_name)

# 3C) Run fgsea
fg_go <- fgseaMultilevel(
  pathways = go_bp,
  stats    = geneList2
)

# 3D) Top 10
top_go <- fg_go[order(fg_go$padj), ][1:10, ]

# 3E) Plot
ggplot(top_go, aes(x = reorder(pathway, NES), y = NES, fill = padj < 0.05)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(
    x     = NULL,
    y     = "Normalized Enrichment Score (NES)",
    fill  = "FDR < 0.05",
    title = "Tumour-All: GSEA GO Biological Process"
  ) +
  theme_minimal()
# Preranked GSEA on the “tumour-all” DGE list, full script

# 0) Install & load needed packages
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
for (pkg in c("msigdbr","fgsea","clusterProfiler","org.Hs.eg.db")) {
  if (!requireNamespace(pkg, quietly=TRUE)) BiocManager::install(pkg)
  library(pkg, character.only=TRUE)
}
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2")
library(ggplot2)

# 1) Read your tumour‐all DGE CSV
dge_all <- read.csv("DE_Tumour_sigThresh.csv", stringsAsFactors=FALSE)

# 2) Map SYMBOL → ENTREZID and build ranked vector geneList2
mapping <- bitr(
  dge_all$Symbol,
  fromType="SYMBOL",
  toType="ENTREZID",
  OrgDb=org.Hs.eg.db
)
# match and extract logFC
geneList2 <- dge_all$logFC[match(mapping$SYMBOL, dge_all$Symbol)]
names(geneList2) <- mapping$ENTREZID
geneList2 <- sort(geneList2, decreasing=TRUE)

# 3A) Hallmark GSEA
mh     <- msigdbr(species="Homo sapiens", category="H")
halls  <- split(mh$entrez_gene, mh$gs_name)
fg_hall <- fgseaMultilevel(pathways=halls, stats=geneList2)
top_hall <- fg_hall[order(fg_hall$padj), ][1:10, ]

ggplot(top_hall, aes(x=reorder(pathway, NES), y=NES, fill=padj<0.05)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values=c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(x=NULL, y="NES", fill="FDR < 0.05", title="Tumour-All: GSEA Hallmark") +
  theme_minimal()

# 3B) GO Biological Process GSEA
gobp   <- msigdbr(species="Homo sapiens", category="C5", subcollection="GO:BP")
go_bp  <- split(gobp$entrez_gene, gobp$gs_name)
fg_go  <- fgseaMultilevel(pathways=go_bp, stats=geneList2)
top_go <- fg_go[order(fg_go$padj), ][1:10, ]

ggplot(top_go, aes(x=reorder(pathway, NES), y=NES, fill=padj<0.05)) +
  geom_col() + coord_flip() +
  scale_fill_manual(values=c("TRUE"="firebrick","FALSE"="grey70")) +
  labs(x=NULL, y="NES", fill="FDR < 0.05", title="Tumour-All: GSEA GO BP") +
  theme_minimal()
