#!/usr/bin/env Rscript
# Differential expression analysis with DESeq2.

suppressPackageStartupMessages({
  library(argparse)
  library(DESeq2)
  library(ggplot2)
})

parser <- ArgumentParser(
  description = "DESeq2 differential expression with PCA, MA and volcano plots."
)
parser$add_argument("--counts", required = TRUE, help = "Counts matrix CSV (gene_id in first column)")
parser$add_argument("--metadata", required = TRUE, help = "Sample metadata CSV")
parser$add_argument("--out-dir", required = TRUE, help = "Output directory")
parser$add_argument("--sample-col", default = "sample", help = "Sample ID column")
parser$add_argument("--group-col", default = "group", help = "Group/condition column")
parser$add_argument("--batch-col", default = "batch", help = "Optional batch column; use '' to ignore")
parser$add_argument("--reference", default = NULL, help = "Reference group level (default: first level)")
parser$add_argument("--test", default = NULL, help = "Test group level (default: other level for two groups)")
parser$add_argument("--min-count", type = "integer", default = 10, help = "Keep genes with total count >= this")
parser$add_argument("--padj", type = "double", default = 0.05, help = "FDR threshold")
parser$add_argument("--log2fc", type = "double", default = 1, help = "Absolute log2 fold-change threshold")
args <- parser$parse_args()

if (!dir.exists(args$out_dir)) {
  dir.create(args$out_dir, recursive = TRUE)
}

counts_raw <- read.csv(
  args$counts, row.names = 1, check.names = FALSE,
  stringsAsFactors = FALSE
)
meta <- read.csv(
  args$metadata, check.names = FALSE, stringsAsFactors = FALSE
)

if (!args$sample_col %in% names(meta)) {
  stop("Missing sample column '", args$sample_col, "' in metadata.")
}
if (!args$group_col %in% names(meta)) {
  stop("Missing group column '", args$group_col, "' in metadata.")
}
if (anyDuplicated(meta[[args$sample_col]])) {
  stop("Duplicated sample IDs in metadata.")
}
if (!all(meta[[args$sample_col]] %in% colnames(counts_raw))) {
  missing <- setdiff(meta[[args$sample_col]], colnames(counts_raw))
  stop("Samples in metadata but not in counts: ", paste(missing, collapse = ", "))
}

counts <- as.matrix(counts_raw[, as.character(meta[[args$sample_col]]), drop = FALSE])
storage.mode(counts) <- "numeric"
if (anyNA(counts)) stop("Counts matrix contains NA values.")
if (any(counts < 0)) stop("Counts matrix contains negative values.")
if (any(abs(counts - round(counts)) > 1e-6)) {
  warning("Counts are not integers; rounding for DESeq2.")
  counts <- round(counts)
}
storage.mode(counts) <- "integer"

meta[[args$sample_col]] <- as.character(meta[[args$sample_col]])
group <- factor(as.character(meta[[args$group_col]]))
if (nlevels(group) < 2) stop("At least two group levels are required.")

reference <- args$reference
if (is.null(reference)) reference <- levels(group)[1]
if (!reference %in% levels(group)) {
  stop("Reference level '", reference, "' is not in group levels: ",
       paste(levels(group), collapse = ", "))
}
group <- relevel(group, ref = reference)

test <- args$test
if (is.null(test)) {
  if (nlevels(group) != 2) {
    stop("Multiple group levels found; specify --test and --reference.")
  }
  test <- setdiff(levels(group), reference)[1]
}
if (!test %in% levels(group)) {
  stop("Test level '", test, "' is not in group levels: ",
       paste(levels(group), collapse = ", "))
}
if (identical(test, reference)) stop("--test and --reference must differ.")
meta[[args$group_col]] <- group

has_batch <- nzchar(args$batch_col) &&
  args$batch_col %in% names(meta) &&
  length(unique(meta[[args$batch_col]])) > 1
if (has_batch) {
  meta[[args$batch_col]] <- factor(meta[[args$batch_col]])
  if (nlevels(meta[[args$batch_col]]) >= nrow(meta)) {
    stop("Batch column '", args$batch_col, "' has at least one level per sample; ",
         "a batch effect cannot be estimated.")
  }
  tab <- table(meta[[args$group_col]], meta[[args$batch_col]])
  if (any(rowSums(tab > 0) < 2)) {
    warning("Some groups occur in only one batch; group and batch may be confounded.")
  }
}

rownames(meta) <- meta[[args$sample_col]]
design_terms <- c(if (has_batch) args$batch_col, args$group_col)
design <- reformulate(design_terms)
message("Design: ", paste(deparse(design), collapse = " "))

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = meta,
  design = design
)
keep <- rowSums(counts(dds)) >= args$min_count
dds <- dds[keep, ]
if (nrow(dds) == 0) stop("No genes pass --min-count.")
message("Genes after filtering: ", nrow(dds))

dds <- DESeq(dds, quiet = TRUE)
contrast <- c(args$group_col, test, reference)
res <- results(dds, contrast = contrast, alpha = args$padj)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[, c("gene_id", setdiff(colnames(res_df), "gene_id"))]
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
write.csv(
  res_df,
  file = file.path(args$out_dir, "deseq2_all_results.csv"),
  row.names = FALSE
)

res_shrunk <- tryCatch(
  lfcShrink(dds, contrast = contrast, type = "normal"),
  error = function(e) NULL
)
if (!is.null(res_shrunk)) {
  shrink_df <- as.data.frame(res_shrunk)
  shrink_df$gene_id <- rownames(shrink_df)
  shrink_df <- shrink_df[, c("gene_id", setdiff(colnames(shrink_df), "gene_id"))]
  shrink_df <- shrink_df[order(shrink_df$padj, na.last = TRUE), ]
  write.csv(
    shrink_df,
    file = file.path(args$out_dir, "deseq2_shrunken_results.csv"),
    row.names = FALSE
  )
}

deg <- subset(
  res_df,
  !is.na(padj) & padj < args$padj & abs(log2FoldChange) >= args$log2fc
)
write.csv(
  deg,
  file = file.path(args$out_dir, "deseq2_deg.csv"),
  row.names = FALSE
)
write_lines <- function(x, path) {
  writeLines(as.character(x), con = path)
}
write_lines(deg$gene_id, file.path(args$out_dir, "deseq2_deg_genes.txt"))
write_lines(deg$gene_id[deg$log2FoldChange > 0],
            file.path(args$out_dir, "deseq2_up_genes.txt"))
write_lines(deg$gene_id[deg$log2FoldChange < 0],
            file.path(args$out_dir, "deseq2_down_genes.txt"))

write.csv(
  data.frame(
    gene_id = res_df$gene_id,
    stat = res_df$stat,
    log2FoldChange = res_df$log2FoldChange,
    padj = res_df$padj,
    stringsAsFactors = FALSE
  ),
  file = file.path(args$out_dir, "deseq2_ranked.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    metric = c(
      "genes_tested", "deg_total", "deg_up", "deg_down",
      "padj_threshold", "log2fc_threshold"
    ),
    value = c(
      nrow(res_df), nrow(deg), sum(deg$log2FoldChange > 0),
      sum(deg$log2FoldChange < 0), args$padj, args$log2fc
    )
  ),
  file = file.path(args$out_dir, "deseq2_summary.csv"),
  row.names = FALSE
)

# PCA on variance-stabilized data.
vsd <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = args$group_col, returnData = TRUE)
pca_data$group <- pca_data[[args$group_col]]
percent_var <- round(100 * attr(pca_data, "percentVar"))
p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = group)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  theme_bw()
ggsave(file.path(args$out_dir, "pca.pdf"), p, width = 6, height = 5)

# Volcano plot.
vol <- res_df[!is.na(res_df$padj), ]
vol$neg_log10_padj <- -log10(vol$padj)
vol$status <- ifelse(
  vol$padj < args$padj & vol$log2FoldChange >= args$log2fc, "Up",
  ifelse(vol$padj < args$padj & vol$log2FoldChange <= -args$log2fc, "Down", "NS")
)
p <- ggplot(vol, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_color_manual(values = c(Up = "#D94801", Down = "#2171B5", NS = "#BDBDBD")) +
  geom_vline(xintercept = c(-args$log2fc, args$log2fc), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(args$padj), linetype = "dashed", color = "grey50") +
  labs(x = "log2 fold change", y = "-log10(FDR)", color = NULL) +
  theme_bw()
ggsave(file.path(args$out_dir, "volcano.pdf"), p, width = 6, height = 5)

# MA plot.
pdf(file.path(args$out_dir, "ma.pdf"))
plotMA(res, ylim = c(-10, 10))
dev.off()

# Sample-distance heatmap.
if (requireNamespace("pheatmap", quietly = TRUE)) {
  sample_dists <- dist(t(assay(vsd)))
  sample_dist_matrix <- as.matrix(sample_dists)
  rownames(sample_dist_matrix) <- paste(
    meta[[args$group_col]], meta[[args$sample_col]], sep = " | "
  )
  colnames(sample_dist_matrix) <- NULL
  pdf(file.path(args$out_dir, "sample_distance_heatmap.pdf"))
  pheatmap::pheatmap(
    sample_dist_matrix,
    clustering_distance_rows = sample_dists,
    clustering_distance_cols = sample_dists,
    main = "Sample distance (VST)"
  )
  dev.off()
}

saveRDS(dds, file.path(args$out_dir, "dds.rds"))

sink(file.path(args$out_dir, "sessionInfo.txt"))
cat("DESeq2 analysis\n")
cat("contrast:", paste(contrast, collapse = " vs "), "\n")
cat("design:", paste(deparse(design), collapse = " "), "\n")
print(sessionInfo())
sink()

cat("Done. DESeq2 results are in:", args$out_dir, "\n")
cat("Tested genes:", nrow(res_df), " DEGs:", nrow(deg), "\n")
