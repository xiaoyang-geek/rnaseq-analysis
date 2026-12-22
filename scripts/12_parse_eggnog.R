#!/usr/bin/env Rscript
# Convert eggNOG-mapper annotations into clean tables and TERM2GENE files
# suitable for clusterProfiler::enricher() (GO and KEGG pathway ORA).

suppressPackageStartupMessages(library(argparse))

parser <- ArgumentParser(
  description = "Parse eggNOG-mapper annotations into GO/KEGG TERM2GENE tables."
)
parser$add_argument(
  "--annotations", required = TRUE,
  help = "eggNOG-mapper *.emapper.annotations file"
)
parser$add_argument(
  "--out-dir", required = TRUE,
  help = "Output directory"
)
args <- parser$parse_args()

if (!file.exists(args$annotations)) {
  stop("Annotation file not found: ", args$annotations)
}
if (!dir.exists(args$out_dir)) {
  dir.create(args$out_dir, recursive = TRUE)
}

read_eggnog <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  lines <- trimws(lines)
  lines <- lines[nzchar(lines)]
  lines <- lines[!grepl("^##", lines)]

  if (length(lines) == 0) {
    stop("No annotation lines found in: ", path)
  }

  header_idx <- grep("^#?query\\t", lines)
  default_cols <- c(
    "query", "seed_ortholog", "evalue", "score", "eggNOG_OGs",
    "max_annot_lvl", "COG_category", "Description", "Preferred_name",
    "GOs", "EC", "KEGG_ko", "KEGG_Pathway", "KEGG_Module",
    "KEGG_Reaction", "KEGG_rclass", "BRITE", "KEGG_TC", "CAZy",
    "BiGG_Reaction", "PFAMs"
  )

  if (length(header_idx) > 0) {
    header_idx <- header_idx[1]
    header <- sub("^#", "", lines[header_idx])
    header <- strsplit(header, "\t", fixed = TRUE)[[1]]
    body <- lines[-seq_len(header_idx)]
  } else {
    header <- NULL
    body <- lines[!grepl("^#", lines)]
    if (length(body) == 0) {
      stop("No data lines found in: ", path)
    }
    first <- strsplit(body[1], "\t", fixed = TRUE)[[1]]
    if (any(grepl("query", first, ignore.case = TRUE))) {
      header <- first
      body <- body[-1]
    }
  }

  if (length(body) == 0) {
    stop("No annotation data lines found in: ", path)
  }

  con <- textConnection(body)
  on.exit(close(con), add = TRUE)
  tab <- read.delim(
    con,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    fill = TRUE,
    check.names = FALSE
  )

  if (is.null(header)) {
    header <- default_cols
  }
  if (length(header) < ncol(tab)) {
    header <- c(header, paste0("extra_", seq_len(ncol(tab) - length(header))))
  }
  names(tab) <- header[seq_len(ncol(tab))]
  tab
}

tab <- read_eggnog(args$annotations)

required <- c(
  "query", "Description", "Preferred_name", "COG_category",
  "GOs", "KEGG_ko", "KEGG_Pathway", "PFAMs"
)
missing <- setdiff(required, colnames(tab))
if (length(missing) > 0) {
  stop(
    "Missing expected eggNOG columns: ", paste(missing, collapse = ", "),
    ". Found: ", paste(colnames(tab), collapse = ", ")
  )
}

clean_field <- function(x) {
  x <- trimws(as.character(x))
  x[x == "-" | x == ""] <- NA_character_
  x
}

for (col in intersect(
  c("Description", "Preferred_name", "COG_category", "GOs",
    "KEGG_ko", "KEGG_Pathway", "PFAMs"),
  colnames(tab)
)) {
  tab[[col]] <- clean_field(tab[[col]])
}

annotation_out <- tab[, intersect(
  c("query", "Description", "Preferred_name", "COG_category",
    "GOs", "KEGG_ko", "KEGG_Pathway", "PFAMs", "seed_ortholog", "evalue"),
  colnames(tab)
), drop = FALSE]

write.table(
  annotation_out,
  file = file.path(args$out_dir, "eggnog_annotations.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, na = ""
)

split_terms <- function(x) {
  x <- as.character(x)
  out <- lapply(x, function(value) {
    if (is.na(value) || value == "-" || value == "") return(character(0))
    v <- strsplit(value, "[,;]")[[1]]
    v <- trimws(v)
    unique(v[nzchar(v) & v != "-"])
  })
  out
}

make_term2gene <- function(column, gene_column = "query", split = TRUE) {
  values <- tab[[column]]
  terms_list <- if (split) split_terms(values) else lapply(values, function(v) {
    if (is.na(v) || v == "-" || v == "") character(0) else trimws(v)
  })
  rows <- lapply(seq_along(terms_list), function(i) {
    if (length(terms_list[[i]]) == 0) return(NULL)
    data.frame(
      term = terms_list[[i]],
      gene = tab[[gene_column]][i],
      stringsAsFactors = FALSE
    )
  })
  rows <- do.call(rbind, rows)
  if (is.null(rows)) {
    data.frame(term = character(0), gene = character(0), stringsAsFactors = FALSE)
  } else {
    unique(rows)
  }
}

write_tsv <- function(df, path) {
  write.table(
    df, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, na = ""
  )
}

go_t2g <- make_term2gene("GOs")
write_tsv(
  go_t2g,
  file.path(args$out_dir, "eggnog_go_term2gene.tsv")
)

if (nrow(go_t2g) > 0) {
  go_ids <- unique(go_t2g$term)
  go_names <- data.frame(
    term = go_ids,
    name = go_ids,
    stringsAsFactors = FALSE
  )
  if (requireNamespace("GO.db", quietly = TRUE) &&
      requireNamespace("AnnotationDbi", quietly = TRUE)) {
    names_try <- tryCatch({
      suppressMessages(library(GO.db))
      suppressMessages(
        AnnotationDbi::select(
          GO.db::GO.db,
          keys = go_ids,
          columns = c("TERM", "ONTOLOGY"),
          keytype = "GOID"
        )
      )
    }, error = function(e) NULL)
    if (!is.null(names_try) && nrow(names_try) > 0) {
      names_try <- unique(names_try[, c("GOID", "TERM", "ONTOLOGY")])
      names_try$TERM[is.na(names_try$TERM)] <- names_try$GOID[is.na(names_try$TERM)]
      go_names <- data.frame(
        term = names_try$GOID,
        name = names_try$TERM,
        ontology = names_try$ONTOLOGY,
        stringsAsFactors = FALSE
      )
    }
  }
  write_tsv(
    go_names,
    file.path(args$out_dir, "eggnog_go_term2name.tsv")
  )
}

kegg_pathway_t2g <- make_term2gene("KEGG_Pathway")
write_tsv(
  kegg_pathway_t2g,
  file.path(args$out_dir, "eggnog_kegg_pathway_term2gene.tsv")
)
if (nrow(kegg_pathway_t2g) > 0) {
  write_tsv(
    data.frame(
      term = unique(kegg_pathway_t2g$term),
      name = unique(kegg_pathway_t2g$term),
      stringsAsFactors = FALSE
    ),
    file.path(args$out_dir, "eggnog_kegg_pathway_term2name.tsv")
  )
}

kegg_ko_t2g <- make_term2gene("KEGG_ko")
write_tsv(
  kegg_ko_t2g,
  file.path(args$out_dir, "eggnog_kegg_ko_term2gene.tsv")
)

cat("eggNOG annotation summary\n")
cat("  genes:", nrow(tab), "\n")
cat("  genes with GO:", sum(!is.na(tab$GOs)), "\n")
cat("  genes with KEGG pathway:", sum(!is.na(tab$KEGG_Pathway)), "\n")
cat("  GO term-gene pairs:", nrow(go_t2g), "\n")
cat("  KEGG pathway-gene pairs:", nrow(kegg_pathway_t2g), "\n")
cat("  wrote tables to:", args$out_dir, "\n")
