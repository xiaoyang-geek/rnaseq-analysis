#!/usr/bin/env Rscript
# Over-representation analysis (ORA) for GO / KEGG gene sets.
# Supports custom TERM2GENE tables (recommended for de novo transcriptomes)
# and model-organism OrgDb/KEGG enrichment.

suppressPackageStartupMessages({
  library(argparse)
  library(clusterProfiler)
  library(ggplot2)
})

parser <- ArgumentParser(
  description = "GO/KEGG over-representation analysis with clusterProfiler."
)
parser$add_argument("--genes", required = TRUE, help = "One-column gene list (or CSV whose first column is the gene ID)")
parser$add_argument("--background", default = NULL, help = "Optional one-column background gene list")
parser$add_argument("--out-dir", required = TRUE, help = "Output directory")
parser$add_argument("--mode", choices = c("custom", "orgdb"), default = "custom",
                    help = "custom: TERM2GENE table; orgdb: Bioconductor OrgDb package")
parser$add_argument("--term2gene", default = NULL, help = "TERM2GENE TSV with columns term and gene (custom mode)")
parser$add_argument("--term2name", default = NULL, help = "Optional TERM2NAME TSV with columns term and name")
parser$add_argument("--orgdb", default = NULL, help = "OrgDb package, e.g. org.Hs.eg.db (orgdb mode)")
parser$add_argument("--keytype", default = "SYMBOL", help = "Gene ID type for enrichGO (orgdb mode)")
parser$add_argument("--ontology", default = "ALL", help = "GO ontology: BP, MF, CC or ALL")
parser$add_argument("--kegg", action = "store_true", help = "Also run enrichKEGG in orgdb mode")
parser$add_argument("--organism", default = "hsa", help = "KEGG organism code (orgdb mode, e.g. hsa)")
parser$add_argument("--kegg-keytype", default = "ncbi-geneid",
                    help = "keyType for enrichKEGG (e.g. ncbi-geneid, kegg)")
parser$add_argument("--padj", type = "double", default = 0.05, help = "p.adjust cutoff")
parser$add_argument("--qvalue", type = "double", default = 0.05, help = "q-value cutoff")
parser$add_argument("--min-gs-size", type = "integer", default = 5, help = "Minimum gene-set size")
parser$add_argument("--max-gs-size", type = "integer", default = 500, help = "Maximum gene-set size")
args <- parser$parse_args()

if (!dir.exists(args$out_dir)) {
  dir.create(args$out_dir, recursive = TRUE)
}

read_one_column <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0) stop("Empty gene list: ", path)
  keys <- sub("[,;\t].*", "", lines)
  keys <- trimws(keys)
  if (tolower(keys[1]) %in% c("gene", "genes", "gene_id", "geneid", "id", "symbol", "query")) {
    keys <- keys[-1]
  }
  keys <- unique(keys[nzchar(keys)])
  if (length(keys) == 0) stop("No gene IDs found in: ", path)
  keys
}

genes <- read_one_column(args$genes)
background <- if (is.null(args$background)) NULL else read_one_column(args$background)

if (args$mode == "custom") {
  if (is.null(args$term2gene) || !file.exists(args$term2gene)) {
    stop("--term2gene is required for custom mode and must exist.")
  }
  t2g <- read.delim(
    args$term2gene, header = TRUE, sep = "\t",
    check.names = FALSE, stringsAsFactors = FALSE,
    quote = "", comment.char = ""
  )
  if (!all(c("term", "gene") %in% colnames(t2g))) {
    t2g <- read.delim(
      args$term2gene, header = FALSE, sep = "\t",
      check.names = FALSE, stringsAsFactors = FALSE,
      quote = "", comment.char = ""
    )
    if (ncol(t2g) < 2) stop("--term2gene must contain at least term and gene columns.")
    names(t2g)[1:2] <- c("term", "gene")
  }
  t2g <- unique(t2g[, c("term", "gene")])
  t2g <- t2g[nzchar(as.character(t2g$term)) & nzchar(as.character(t2g$gene)), ]

  t2n <- NULL
  if (!is.null(args$term2name) && file.exists(args$term2name)) {
    tn <- read.delim(
      args$term2name, header = TRUE, sep = "\t",
      check.names = FALSE, stringsAsFactors = FALSE,
      quote = "", comment.char = ""
    )
    if (!all(c("term", "name") %in% colnames(tn))) {
      tn <- read.delim(
        args$term2name, header = FALSE, sep = "\t",
        check.names = FALSE, stringsAsFactors = FALSE,
        quote = "", comment.char = ""
      )
      names(tn)[1:2] <- c("term", "name")
    }
    tn <- unique(tn[, c("term", "name")])
    t2n <- data.frame(
      term = as.character(tn$term),
      name = as.character(tn$name),
      stringsAsFactors = FALSE
    )
  }

  enricher_args <- list(
    gene = genes,
    universe = background,
    TERM2GENE = t2g,
    pvalueCutoff = args$padj,
    qvalueCutoff = args$qvalue,
    pAdjustMethod = "BH",
    minGSSize = args$min_gs_size,
    maxGSSize = args$max_gs_size
  )
  if (!is.null(t2n)) enricher_args$TERM2NAME <- t2n
  enrich <- do.call(enricher, enricher_args)

  result_df <- if (is.null(enrich)) {
    data.frame()
  } else {
    as.data.frame(enrich)
  }
  write.csv(
    result_df,
    file = file.path(args$out_dir, "enrichment_results.csv"),
    row.names = FALSE
  )

  if (nrow(result_df) > 0) {
    ggsave(
      file.path(args$out_dir, "enrichment_dotplot.pdf"),
      dotplot(enrich, showCategory = 20) + theme_bw(),
      width = 8, height = 7
    )
    ggsave(
      file.path(args$out_dir, "enrichment_barplot.pdf"),
      barplot(enrich, showCategory = 20) + theme_bw(),
      width = 8, height = 7
    )
  }
  cat("Custom ORA complete. Terms:", nrow(result_df), "\n")
} else {
  if (is.null(args$orgdb)) stop("--orgdb is required for orgdb mode.")
  if (!requireNamespace(args$orgdb, quietly = TRUE)) {
    stop("OrgDb package is not installed: ", args$orgdb)
  }
  suppressPackageStartupMessages(library(args$orgdb, character.only = TRUE))
  orgdb_obj <- get(args$orgdb)

  go <- enrichGO(
    gene = genes,
    universe = background,
    OrgDb = orgdb_obj,
    keyType = args$keytype,
    ont = args$ontology,
    pAdjustMethod = "BH",
    pvalueCutoff = args$padj,
    qvalueCutoff = args$qvalue,
    minGSSize = args$min_gs_size,
    maxGSSize = args$max_gs_size,
    readable = TRUE
  )
  go_df <- if (is.null(go)) data.frame() else as.data.frame(go)
  write.csv(
    go_df,
    file = file.path(args$out_dir, "go_results.csv"),
    row.names = FALSE
  )
  if (nrow(go_df) > 0) {
    ggsave(
      file.path(args$out_dir, "go_dotplot.pdf"),
      dotplot(go, showCategory = 20) + theme_bw(),
      width = 8, height = 7
    )
    ggsave(
      file.path(args$out_dir, "go_barplot.pdf"),
      barplot(go, showCategory = 20) + theme_bw(),
      width = 8, height = 7
    )
  }
  cat("GO ORA complete. Terms:", nrow(go_df), "\n")

  if (args$kegg) {
    kegg <- enrichKEGG(
      gene = genes,
      universe = background,
      organism = args$organism,
      keyType = args$kegg_keytype,
      pAdjustMethod = "BH",
      pvalueCutoff = args$padj,
      qvalueCutoff = args$qvalue,
      minGSSize = args$min_gs_size,
      maxGSSize = args$max_gs_size
    )
    kegg_df <- if (is.null(kegg)) data.frame() else as.data.frame(kegg)
    write.csv(
      kegg_df,
      file = file.path(args$out_dir, "kegg_results.csv"),
      row.names = FALSE
    )
    if (nrow(kegg_df) > 0) {
      ggsave(
        file.path(args$out_dir, "kegg_dotplot.pdf"),
        dotplot(kegg, showCategory = 20) + theme_bw(),
        width = 8, height = 7
      )
      ggsave(
        file.path(args$out_dir, "kegg_barplot.pdf"),
        barplot(kegg, showCategory = 20) + theme_bw(),
        width = 8, height = 7
      )
    }
    cat("KEGG ORA complete. Terms:", nrow(kegg_df), "\n")
  }
}

sink(file.path(args$out_dir, "sessionInfo.txt"))
cat("Functional enrichment\n")
cat("mode:", args$mode, "\n")
cat("genes:", length(genes), "\n")
cat("background:", if (is.null(background)) "not supplied" else length(background), "\n")
print(sessionInfo())
sink()

cat("Done. Results are in:", args$out_dir, "\n")
