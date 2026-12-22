#!/usr/bin/env Rscript
# Differential expression analysis with edgeR (TMM + quasi-likelihood GLM).

suppressPackageStartupMessages({
  library(argparse)
  library(edgeR)
  library(ggplot2)
})

parser <- ArgumentParser(
  description = "edgeR differential expression with TMM normalization and QL F-test."
)
parser$add_argument("--counts", required = TRUE, help = "Counts matrix CSV (gene_id in first column)")
parser$add_argument("--metadata", required = TRUE, help = "Sample metadata CSV")
parser$add_argument("--out-dir", required = TRUE, help = "Output directory")
parser$add_argument("--sample-col", default = "sample", help = "Sample ID column")
parser$add_argument("--group-col", default = "group", help = "Group/condition column")
parser$add_argument("--batch-col", default = "batch", help = "Optional batch column; use '' to ignore")
parser$add_argument("--reference", default = NULL, help = "Reference group level (default: first level)")
parser$add_argument("--test", default = NULL, help = "Test group level (default: other level for two groups)")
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
  warning("Counts are not integers; rounding for edgeR.")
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

design_terms <- c(if (has_batch) args$batch_col, args$group_col)
design_formula <- reformulate(design_terms)
design <- model.matrix(design_formula, data = meta)
rownames(design) <- meta[[args$sample_col]]
message("Design: ", paste(deparse(design_formula), collapse = " "))

y <- DGEList(counts = counts, group = group)
keep <- filterByExpr(y, design = design)
y <- y[keep, , keep.lib.sizes = FALSE]
if (nrow(y) == 0) stop("No genes pass filterByExpr.")
message("Genes after filtering: ", nrow(y))

y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)

test_col <- make.names(paste0(args$group_col, test))
if (!test_col %in% colnames(design)) {
  stop(
    "Could not find contrast column '", test_col, "' in design: ",
    paste(colnames(design), collapse = ", ")
  )
}
# The reference level is the baseline after relevel(), so the test-level
# coefficient is already the test-vs-reference contrast.
con <- limma::makeContrasts(
  contrasts = test_col,
  levels = design
)
qlf <- glmQLFTest(fit, contrast = con)

tab <- as.data.frame(topTags(qlf, n = Inf, sort.by = "PValue")$table)
tab$gene_id <- rownames(tab)
tab <- tab[, c("gene_id", setdiff(colnames(tab), "gene_id"))]
write.csv(
  tab,
  file = file.path(args$out_dir, "edger_all_results.csv"),
  row.names = FALSE
)

deg <- tab[tab$FDR < args$padj & abs(tab$logFC) >= args$log2fc, , drop = FALSE]
write.csv(
  deg,
  file = file.path(args$out_dir, "edger_deg.csv"),
  row.names = FALSE
)
writeLines(deg$gene_id, con = file.path(args$out_dir, "edger_deg_genes.txt"))
writeLines(deg$gene_id[deg$logFC > 0],
           con = file.path(args$out_dir, "edger_up_genes.txt"))
writeLines(deg$gene_id[deg$logFC < 0],
           con = file.path(args$out_dir, "edger_down_genes.txt"))

write.csv(
  data.frame(
    gene_id = tab$gene_id,
    logFC = tab$logFC,
    F = tab$F,
    PValue = tab$PValue,
    FDR = tab$FDR,
    stringsAsFactors = FALSE
  ),
  file = file.path(args$out_dir, "edger_ranked.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    metric = c(
      "genes_tested", "deg_total", "deg_up", "deg_down",
      "padj_threshold", "log2fc_threshold"
    ),
    value = c(
      nrow(tab), nrow(deg), sum(deg$logFC > 0), sum(deg$logFC < 0),
      args$padj, args$log2fc
    )
  ),
  file = file.path(args$out_dir, "edger_summary.csv"),
  row.names = FALSE
)

pdf(file.path(args$out_dir, "mds.pdf"))
plotMDS(
  y,
  labels = meta[[args$sample_col]],
  col = as.numeric(group),
  pch = 19,
  main = "MDS (TMM-normalized logCPM)"
)
legend(
  "topright",
  legend = levels(group),
  col = seq_along(levels(group)),
  pch = 19,
  bty = "n"
)
dev.off()

pdf(file.path(args$out_dir, "bcv.pdf"))
plotBCV(y)
dev.off()

pdf(file.path(args$out_dir, "smear.pdf"))
plotSmear(qlf, de.tags = deg$gene_id)
dev.off()

vol <- tab[!is.na(tab$FDR), , drop = FALSE]
vol$neg_log10_fdr <- -log10(vol$FDR)
vol$status <- ifelse(
  vol$FDR < args$padj & vol$logFC >= args$log2fc, "Up",
  ifelse(vol$FDR < args$padj & vol$logFC <= -args$log2fc, "Down", "NS")
)
p <- ggplot(vol, aes(x = logFC, y = neg_log10_fdr, color = status)) +
  geom_point(size = 1, alpha = 0.7) +
  scale_color_manual(values = c(Up = "#D94801", Down = "#2171B5", NS = "#BDBDBD")) +
  geom_vline(xintercept = c(-args$log2fc, args$log2fc), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(args$padj), linetype = "dashed", color = "grey50") +
  labs(x = "logFC", y = "-log10(FDR)", color = NULL) +
  theme_bw()
ggsave(file.path(args$out_dir, "volcano.pdf"), p, width = 6, height = 5)

sink(file.path(args$out_dir, "sessionInfo.txt"))
cat("edgeR analysis\n")
cat("contrast:", test_col, "vs", reference, "\n")
cat("design:", paste(deparse(design_formula), collapse = " "), "\n")
print(sessionInfo())
sink()

cat("Done. edgeR results are in:", args$out_dir, "\n")
cat("Tested genes:", nrow(tab), " DEGs:", nrow(deg), "\n")
