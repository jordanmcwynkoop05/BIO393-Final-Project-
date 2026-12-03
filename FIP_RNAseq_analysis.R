
############################################################
# FIP RNA-seq Analysis
# Dataset: GSE152676
# Languages: R, Bash, Git
############################################################


############################
# 1. SETUP
############################

setwd("/Users/jordanmcdaniel/FIP_RNAseq")

library(GEOquery)
library(DESeq2)
library(ggplot2)
library(ggrepel)
 
# Analysis settings
padj_cutoff <- 0.1
count_dir <- "data/supplementary"


############################
# 2. IMPORT GEO METADATA
############################

library(GEOquery)

gse <- getGEO(
  "GSE152676",
  GSEMatrix = TRUE,
  getGPL = FALSE
)
all_metadata <- do.call(rbind, lapply(gse, function(eset) {
  metadata <- pData(eset)
  metadata$platform_id <- annotation(eset)
  metadata
}))

all_metadata <- all_metadata[
  !duplicated(all_metadata$geo_accession),
]


############################
# 3. IMPORT COUNT FILES
############################

files <- sort(list.files(
  count_dir,
  pattern = "\\.txt\\.gz$",
  full.names = TRUE
))

if (length(files) != 24) {
  stop("Expected 24 count files.")
}

# Read and combine all count files
count_list <- lapply(files, function(file) {
  read.delim(gzfile(file), stringsAsFactors = FALSE)
})

gene_ids <- count_list[[1]]$Identifier

count_matrix <- do.call(cbind, lapply(count_list, function(data) {
  data <- data[match(gene_ids, data$Identifier), ]
  data$matchCounts
}))

rownames(count_matrix) <- gene_ids

sample_names <- sub(
  "\\.txt\\.gz$",
  "",
  basename(files)
)

colnames(count_matrix) <- sample_names

storage.mode(count_matrix) <- "integer"


############################
# 4. SAMPLE METADATA
############################

sample_info <- data.frame(
  sample = sample_names,
  geo_accession = sub("_.*$", "", sample_names),
  group = sub(
    "^.*_(G1_Neg|G1_Pos|G2)_.*$",
    "\\1",
    sample_names
  )
)

sample_info$platform_id <- all_metadata$platform_id[
  match(
    sample_info$geo_accession,
    all_metadata$geo_accession
  )
]

rownames(sample_info) <- sample_info$sample

sample_info$group <- factor(
  sample_info$group,
  levels = c("G1_Neg", "G1_Pos", "G2")
)

sample_info$platform_id <- factor(sample_info$platform_id)

# Verify sample alignment
stopifnot(
  identical(rownames(sample_info), colnames(count_matrix)),
  !anyNA(sample_info$group),
  !anyNA(sample_info$platform_id)
)

print(table(sample_info$platform_id, sample_info$group))


############################
# 5. QUALITY CHECKS
############################

cat("Missing counts:", sum(is.na(count_matrix)), "\n")
cat("Negative counts:", sum(count_matrix < 0), "\n")
cat("All counts are integers:", all(count_matrix == round(count_matrix)), "\n")


############################
# 6. DESEQ2 ANALYSIS
############################

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sample_info,
  design = ~ platform_id + group
)

dds <- DESeq(dds)


############################
# 7. DIFFERENTIAL EXPRESSION
############################

# Define all three comparisons
comparisons <- list(
  G1_Pos_vs_G1_Neg = c("G1_Pos", "G1_Neg"),
  G2_vs_G1_Neg = c("G2", "G1_Neg"),
  G2_vs_G1_Pos = c("G2", "G1_Pos")
)

# Run each comparison
results_list <- lapply(comparisons, function(groups) {
  as.data.frame(results(
    dds,
    contrast = c("group", groups)
  ))
})

# Add gene identifiers
results_list <- lapply(names(results_list), function(name) {
  results_table <- results_list[[name]]
  results_table$Identifier <- rownames(results_table)
  results_table
})

names(results_list) <- names(comparisons)


############################
# 8. GENE ANNOTATION
############################

annotation_files <- c(
  "GSE152676_differentiallyExpressedGenes.FIP--over--non-FIP.tsv.gz",
  "GSE152676_differentiallyExpressedGenes.G1_Neg--over--G1_Pos.tsv.gz",
  "GSE152676_differentiallyExpressedGenes.G1_Neg--over--G2.tsv.gz",
  "GSE152676_differentiallyExpressedGenes.G1_Pos--over--G2.tsv.gz"
)

base_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE152nnn/GSE152676/suppl/"
)

# Download missing annotation files
for (file in annotation_files) {
  if (!file.exists(file)) {
    download.file(
      paste0(base_url, file),
      file,
      mode = "wb",
      quiet = TRUE
    )
  }
}

# Combine annotation files
annotation_list <- lapply(annotation_files, function(file) {
  read.delim(gzfile(file), check.names = FALSE)
})

annotation_data <- do.call(rbind, annotation_list)

annotation_data <- annotation_data[
  !duplicated(annotation_data$Identifier),
]

# Add annotations to each comparison
annotate_results <- function(data) {
  merge(
    data,
    annotation_data,
    by = "Identifier",
    all.x = TRUE,
    sort = FALSE
  )
}

results_list <- lapply(results_list, annotate_results)


############################
# 9. SIGNIFICANT GENES AND TOP 10
############################


# TOP 10 FIP GENES

fip_results <- results_list[["G2_vs_G1_Neg"]]

# Select top 10 by adjusted p-value
top10_fip <- fip_results[
  order(fip_results$padj, na.last = NA),
]

top10_fip <- head(top10_fip, 10)

# Identify annotation status
top10_fip$annotation_status <- ifelse(
  is.na(top10_fip$gene_name) |
    trimws(top10_fip$gene_name) == "",
  "Unannotated",
  "Annotated"
)

# Create readable labels
top10_fip$plot_label <- ifelse(
  top10_fip$annotation_status == "Unannotated",
  "Unannotated",
  top10_fip$gene_name
)

# Make every label unique to prevent factor errors
top10_fip$plot_label <- make.unique(
  top10_fip$plot_label
)

# Ensure annotation categories match graph colors
top10_fip$annotation_status <- factor(
  top10_fip$annotation_status,
  levels = c("Annotated", "Unannotated")
)

# Order genes by fold change
top10_fip <- top10_fip[
  order(top10_fip$log2FoldChange),
]

top10_fip$plot_label <- factor(
  top10_fip$plot_label,
  levels = top10_fip$plot_label
)

# Create graph
p_top10 <- ggplot(
  top10_fip,
  aes(
    x = plot_label,
    y = log2FoldChange,
    fill = annotation_status
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = round(log2FoldChange, 2)),
    hjust = -0.2,
    size = 3.8
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Annotated" = "#2C7FB8",
      "Unannotated" = "#FDAE61"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.18))
  ) +
  labs(
    title = "Top 10 Differentially Expressed Genes in FIP",
    subtitle = "FIP samples compared with FCoV-negative controls",
    x = "Gene",
    y = "Log2 Fold Change",
    fill = "Gene Annotation"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    legend.position = "bottom",
    panel.grid.major.y = element_blank()
  )

print(p_top10)

ggsave(
  "Top10_FIP_Genes.png",
  p_top10,
  width = 9,
  height = 6,
  dpi = 300
)



############################
# 10. COMPARISON SUMMARY
############################

# Identify significant genes in each comparison
significant_list <- lapply(results_list, function(df) {
  df[!is.na(df$padj) & df$padj < 0.1, ]
})

# Create comparison summary
comparison_summary <- data.frame(
  Comparison = names(significant_list),
  Significant_Genes = sapply(significant_list, nrow)
)

write.csv(
  comparison_summary,
  "Comparison_Summary.csv",
  row.names = FALSE
)

comparison_summary <- data.frame(
  Comparison = names(significant_list),
  Significant_Genes = sapply(significant_list, nrow)
)

print(comparison_summary)

write.csv(
  comparison_summary,
  "Comparison_Summary.csv",
  row.names = FALSE
)


############################
# 11. PCA PLOT
############################


# PCA ANALYSIS

vsd <- vst(dds, blind = FALSE)

# Calculate PCA
pca_data <- plotPCA(
  vsd,
  intgroup = "platform_id",
  returnData = TRUE
)

# Attach group information using sample names
pca_data$group <- colData(dds)[rownames(pca_data), "group"]

# Convert to factors
pca_data$group <- factor(
  pca_data$group,
  levels = c("G1_Neg", "G1_Pos", "G2")
)

pca_data$platform_id <- factor(pca_data$platform_id)

# Plot PCA
pca_plot <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = group,
    shape = platform_id
  )
) +
  geom_point(size = 4) +
  scale_color_manual(
    values = c(
      "G1_Neg" = "#2878B5",
      "G1_Pos" = "#E69F00",
      "G2" = "#D55E00"
    )
  ) +
  labs(
    title = "PCA of FIP RNA-seq Samples",
    x = "PC1",
    y = "PC2",
    color = "Experimental Group",
    shape = "Sequencing Platform"
  ) +
  theme_minimal(base_size = 12)

print(pca_plot)

ggsave(
  "PCA_FIP_samples.png",
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

############################
# 12. VOLCANO PLOT
############################


# VOLCANO PLOT: G2 vs G1_Neg

library(ggrepel)

volcano_data <- results_list[["G2_vs_G1_Neg"]]

volcano_data$significance <- ifelse(
  !is.na(volcano_data$padj) &
    volcano_data$padj < 0.1 &
    abs(volcano_data$log2FoldChange) >= 1,
  "Significant",
  "Not Significant"
)

# Select genes to label
genes_to_label <- c("RSAD2", "ISG15", "IRF7")

volcano_data$label <- ifelse(
  volcano_data$gene_name %in% genes_to_label,
  volcano_data$gene_name,
  NA
)

p_volcano <- ggplot(
  volcano_data,
  aes(x = log2FoldChange, y = -log10(padj))
) +
  geom_point(
    aes(color = significance),
    alpha = 0.65,
    size = 1.5,
    na.rm = TRUE
  ) +
  geom_text_repel(
    aes(label = label),
    color = "black",
    size = 4,
    max.overlaps = Inf,
    na.rm = TRUE
  ) +
  scale_color_manual(
    values = c(
      "Significant" = "#2C7FB8",
      "Not Significant" = "gray75"
    )
  ) +
  coord_cartesian(xlim = c(-8, 8)) +
  labs(
    title = "Differential Gene Expression in FIP",
    subtitle = "FIP samples compared with FCoV-negative controls",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-value",
    color = "Gene significance"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16),
    legend.position = "bottom"
  )

print(p_volcano)

ggsave(
  "Volcano_FIP_vs_Negative.png",
  p_volcano,
  width = 8,
  height = 6,
  dpi = 300
)


############################
# 13. TOP 10 FIP GENES PLOT
############################


# TOP 10 FIP-ASSOCIATED GENES

fip_results <- results_list[["G2_vs_G1_Neg"]]

# Select the 10 genes with the lowest adjusted p-values
top10_fip <- fip_results[order(fip_results$padj, na.last = NA), ]
top10_fip <- head(top10_fip, 10)

# Identify annotated and unannotated genes
top10_fip$annotation_status <- ifelse(
  is.na(top10_fip$gene_name) | trimws(top10_fip$gene_name) == "",
  "Unannotated",
  "Annotated"
)

# Create readable labels
top10_fip$plot_label <- ifelse(
  top10_fip$annotation_status == "Annotated",
  top10_fip$gene_name,
  top10_fip$Identifier
)

# Make labels unique
top10_fip$plot_label <- make.unique(top10_fip$plot_label)

# Set annotation categories
top10_fip$annotation_status <- factor(
  top10_fip$annotation_status,
  levels = c("Annotated", "Unannotated")
)

# Order genes by fold change
top10_fip <- top10_fip[order(top10_fip$log2FoldChange), ]

top10_fip$plot_label <- factor(
  top10_fip$plot_label,
  levels = top10_fip$plot_label
)

# Create plot
top10_plot <- ggplot(
  top10_fip,
  aes(x = plot_label, y = log2FoldChange, fill = annotation_status)
) +
  geom_col() +
  geom_text(
    aes(label = round(log2FoldChange, 2)),
    hjust = -0.2,
    size = 3.5
  ) +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Annotated" = "#2878B5",
      "Unannotated" = "#E69F00"
    )
  ) +
  labs(
    title = "Top 10 Genes in FIP vs. FIP-Negative Cats",
    subtitle = "Ranked by adjusted p-value",
    x = "Gene",
    y = "Log2 Fold Change",
    fill = "Gene Annotation"
  ) +
  theme_minimal(base_size = 12) +
  expand_limits(y = max(top10_fip$log2FoldChange) + 1)

# Display and save
print(top10_plot)

ggsave(
  "Top10_FIP_Genes.png",
  plot = top10_plot,
  width = 9,
  height = 6,
  dpi = 300
)
############################
# 14. SAVE ANALYSIS OBJECTS
############################

saveRDS(dds, "FIP_DESeq2_Object.rds")

writeLines(
  capture.output(sessionInfo()),
  "sessionInfo.txt"
)

cat("\nFIP RNA-seq analysis completed!\n")



table(pca_data$group, useNA = "ifany")
table(pca_data$platform_id, useNA = "ifany")