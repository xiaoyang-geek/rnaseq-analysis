#!/usr/bin/env Rscript
# Gene set enrichment analysis (GSEA) with fgsea.

suppressPackageStartupMessages({
  library(argparse)
  library(fgsea)
  library(ggplot2)
})

parser <- ArgumentParser(
  description = "Ranked GSEA with fgsea using a GMT gene-set file."
)
parser$add_argument("--ranked", required = TRUE, help = "Ranked gene table (CSV)")
parser$add_argument("--gene-col", default = "gene_id", help = "Gene ID column")
parser$add_argument("--metric-col", default = "stat", help = "Ranking metric column (e.g. stat or log2FoldChange)")
parser$add_argument("--gmt", required = TRUE, help = "GMT gene-set file")
parser$add_argument("--out-dir", required = TRUE, help = "Output directory")
parser$add_argument("--min-size", type = "integer", default = 15, help = "Minimum gene-set size")
parser$add_argument("--max-size", type = "integer", default = 500, help = "Maximum gene-set size")
parser$add_argument("--nperm", type = "integer", default = 10000, help = "Permutations / simple permutations")
parser$add_argument("--padj", type = "double", default = 0.25, help = "FDR threshold for reporting")
parser$add_argument("--seed", type = "integer", default = 123, help = "Random seed")
parser$add_argument("--top-plots", type = "integer", default = 5, help = "Number of top pathways to plot")
args <- parser$parse_args()

if (!dir.exists(args$out_dir)) {
  dir.create(args$out_dir, recursive = TRUE)
}
if (!file.exists(args$ranked)) stop("Ranked table not found: ", args$ranked)
if (!file.exists(args$gmt)) stop("GMT file not found: ", args$gmt)

ranked <- read.csv(
  args$ranked, check.names = FALSE, stringsAsFactors = FALSE
)
if (!args$gene_col %in% colnames(ranked)) {
  stop("Gene column '", args$gene_col, "' not found. Columns: ",
       paste(colnames(ranked), collapse = ", "))
}
if (!args$metric_col %in% colnames(ranked)) {
  stop("Metric column '", args$metric_col, "' not found. Columns: ",
       paste(colnames(ranked), collapse = ", "))
}

stats <- setNames(
  as.numeric(ranked[[args$metric_col]]),
  as.character(ranked[[args$gene_col]])
)
stats <- stats[!is.na(stats) & nzchar(names(stats))]
stats <- sort(stats, decreasing = TRUE)
stats <- stats[!duplicated(names(stats))]

if (length(stats) < 10) stop("Too few ranked genes after removing NA/duplicates.")

pathways <- fgsea::gmtPathways(args$gmt)
message("Pathways: ", length(pathways), " Ranked genes: ", length(stats))

set.seed(args$seed)
fgsea_args <- list(
  pathways = pathways,
  stats = stats,
  minSize = args$min_size,
  maxSize = args$max_size
)
fgsea_formals <- names(formals(fgsea::fgsea))
if ("nPermSimple" %in% fgsea_formals) {
  fgsea_args$nPermSimple <- args$nperm
} else if ("nperm" %in% fgsea_formals) {
  fgsea_args$nperm <- args$nperm
}
fgsea_res <- do.call(fgsea::fgsea, fgsea_args)

res_df <- as.data.frame(fgsea_res)
if ("leadingEdge" %in% colnames(res_df)) {
  res_df$leadingEdge <- vapply(
    res_df$leadingEdge,
    function(x) paste(x, collapse = ";"),
    character(1)
  )
}
if ("pathway" %in% colnames(res_df)) {
  res_df <- res_df[order(res_df$padj), , drop = FALSE]
}
write.csv(
  res_df,
  file = file.path(args$out_dir, "gsea_results.csv"),
  row.names = FALSE
)

significant <- if ("padj" %in% colnames(res_df)) {
  res_df[!is.na(res_df$padj) & res_df$padj < args$padj, , drop = FALSE]
} else {
  data.frame()
}
if ("NES" %in% colnames(significant)) {
  write.csv(
    data.frame(
      metric = c("pathways_tested", "pathways_significant", "up", "down", "padj_threshold"),
      value = c(
        nrow(res_df), nrow(significant),
        sum(significant$NES > 0), sum(significant$NES < 0), args$padj
      )
    ),
    file = file.path(args$out_dir, "gsea_summary.csv"),
    row.names = FALSE
  )
}

if (nrow(res_df) > 0 && args$top_plots > 0) {
  top <- head(res_df[order(res_df$padj), , drop = FALSE], args$top_plots)
  pdf(file.path(args$out_dir, "gsea_top_pathways.pdf"))
  for (i in seq_len(nrow(top))) {
    pathway <- as.character(top$pathway[i])
    if (!pathway %in% names(pathways)) next
    p <- fgsea::plotEnrichment(pathways[[pathway]], stats) +
      labs(
        title = pathway,
        subtitle = sprintf("NES = %.2f, FDR = %.2g", top$NES[i], top$padj[i])
      ) +
      theme_bw()
    print(p)
  }
  dev.off()
}

sink(file.path(args$out_dir, "sessionInfo.txt"))
cat("GSEA analysis\n")
cat("ranked metric:", args$metric_col, "\n")
cat("pathways:", length(pathways), "\n")
cat("ranked genes:", length(stats), "\n")
print(sessionInfo())
sink()

cat("Done. GSEA results are in:", args$out_dir, "\n")
cat("Pathways tested:", nrow(res_df), " significant:", nrow(significant), "\n")
