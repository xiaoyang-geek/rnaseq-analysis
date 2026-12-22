#!/usr/bin/env Rscript
# Merge per-sample RSEM .genes.results files into count / TPM / FPKM matrices.

suppressPackageStartupMessages(library(argparse))

parser <- ArgumentParser(
  description = "Merge RSEM *.genes.results files into expression matrices."
)
parser$add_argument(
  "--quant-dir", required = TRUE,
  help = "Directory containing <sample>.genes.results files"
)
parser$add_argument(
  "--out-dir", required = TRUE,
  help = "Output directory for the merged matrices"
)
args <- parser$parse_args()

files <- list.files(
  args$quant_dir,
  pattern = "\\.genes\\.results$",
  full.names = TRUE
)
if (length(files) == 0) {
  stop("No *.genes.results files found in: ", args$quant_dir)
}

sample_names <- sub("\\.genes\\.results$", "", basename(files))
tabs <- lapply(files, function(f) {
  read.delim(
    f,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
})

required_cols <- c("gene_id", "expected_count", "TPM", "FPKM")
for (i in seq_along(tabs)) {
  missing <- setdiff(required_cols, colnames(tabs[[i]]))
  if (length(missing) > 0) {
    stop(
      "Missing column(s) in ", basename(files[[i]]), ": ",
      paste(missing, collapse = ", ")
    )
  }
}

gene_ids <- tabs[[1]]$gene_id
for (i in seq_along(tabs)) {
  if (!identical(tabs[[i]]$gene_id, gene_ids)) {
    stop(
      "gene_id order differs between ", basename(files[[1]]), " and ",
      basename(files[[i]]), ". All samples must be quantified against the same ",
      "reference and in the same order."
    )
  }
}

expected <- do.call(
  cbind,
  lapply(tabs, function(x) as.numeric(x$expected_count))
)
tpm <- do.call(cbind, lapply(tabs, function(x) as.numeric(x$TPM)))
fpkm <- do.call(cbind, lapply(tabs, function(x) as.numeric(x$FPKM)))

colnames(expected) <- sample_names
colnames(tpm) <- sample_names
colnames(fpkm) <- sample_names

counts <- round(expected)
if (anyNA(counts)) {
  stop("NA values found in expected_count after rounding.")
}
storage.mode(counts) <- "integer"

if (!dir.exists(args$out_dir)) {
  dir.create(args$out_dir, recursive = TRUE)
}

write_matrix <- function(mat, gene_ids, path) {
  out <- cbind(
    data.frame(gene_id = gene_ids, stringsAsFactors = FALSE),
    as.data.frame(mat, stringsAsFactors = FALSE)
  )
  write.csv(out, file = path, row.names = FALSE, quote = FALSE)
}

write_matrix(expected, gene_ids, file.path(args$out_dir, "rsem_expected_count_matrix.csv"))
write_matrix(counts, gene_ids, file.path(args$out_dir, "rsem_counts_matrix.csv"))
write_matrix(tpm, gene_ids, file.path(args$out_dir, "rsem_tpm_matrix.csv"))
write_matrix(fpkm, gene_ids, file.path(args$out_dir, "rsem_fpkm_matrix.csv"))

summary_path <- file.path(args$out_dir, "rsem_matrix_summary.txt")
sink(summary_path)
cat("RSEM expression matrix summary\n")
cat("samples:", length(files), "\n")
cat("genes:", length(gene_ids), "\n")
cat("samples:", paste(sample_names, collapse = ", "), "\n")
cat("counts: rounded expected_count (DESeq2/edgeR input)\n")
cat("expected_count: unrounded RSEM expected_count\n")
cat("TPM / FPKM: as reported by RSEM\n")
cat("\nSession info:\n")
print(sessionInfo())
sink()

cat("Wrote matrices to:", args$out_dir, "\n")
cat("Genes:", length(gene_ids), " Samples:", length(sample_names), "\n")
cat("Note: rsem_counts_matrix.csv contains rounded expected_count values.\n")
