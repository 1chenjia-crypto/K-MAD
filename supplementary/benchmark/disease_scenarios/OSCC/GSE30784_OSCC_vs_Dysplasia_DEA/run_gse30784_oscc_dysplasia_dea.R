## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
suppressPackageStartupMessages({
  library(limma)
  library(GEOquery)
})

options(stringsAsFactors = FALSE)

base_dir <- file.path(PROJECT_ROOT, "multi-disease/OSCC"
series_file <- file.path(base_dir, "GSE30784_series_matrix.txt.gz")
out_dir <- file.path(base_dir, "GSE30784_OSCC_vs_Dysplasia_DEA")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

parse_tsv_line <- function(line) {
  as.character(read.delim(
    text = line, header = FALSE, sep = "\t", quote = "\"",
    comment.char = "", check.names = FALSE
  )[1, ])
}

read_series <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)

  sample_lines <- grep("^!Sample_", lines, value = TRUE)
  sample_meta <- list()
  dup_i <- list()
  for (line in sample_lines) {
    fields <- parse_tsv_line(line)
    key <- sub("^!", "", fields[1])
    if (key %in% names(sample_meta)) {
      dup_i[[key]] <- if (is.null(dup_i[[key]])) 2L else dup_i[[key]] + 1L
      key <- paste0(key, "_", dup_i[[sub("_[0-9]+$", "", key)]])
    }
    sample_meta[[key]] <- fields[-1]
  }
  sample_meta <- as.data.frame(sample_meta, check.names = FALSE)

  begin <- grep("^!series_matrix_table_begin", lines)
  end <- grep("^!series_matrix_table_end", lines)
  if (length(begin) != 1 || length(end) != 1) {
    stop("Could not locate the series matrix table in ", path)
  }
  expr_df <- read.delim(
    text = paste(lines[(begin + 1):(end - 1)], collapse = "\n"),
    header = TRUE, sep = "\t", quote = "\"", na.strings = c("null", "NA", ""),
    check.names = FALSE, comment.char = ""
  )
  rownames(expr_df) <- expr_df[[1]]
  expr <- as.matrix(expr_df[, -1, drop = FALSE])
  storage.mode(expr) <- "numeric"
  list(meta = sample_meta, expr = expr, lines = lines)
}

read_gpl_annot <- function(platform, out_dir) {
  annot_file <- file.path(out_dir, paste0(platform, ".annot.gz"))
  if (!file.exists(annot_file)) {
    got <- try(getGEOfile(platform, destdir = out_dir, AnnotGPL = TRUE), silent = TRUE)
    if (!inherits(got, "try-error") && file.exists(got)) file.rename(got, annot_file)
  }
  if (!file.exists(annot_file)) stop("Could not download ", platform, " AnnotGPL.")

  con <- gzfile(annot_file, "rt")
  lines <- readLines(con, warn = FALSE)
  close(con)
  b <- grep("^!platform_table_begin", lines)
  e <- grep("^!platform_table_end", lines)
  if (length(b) != 1 || length(e) != 1) stop("Could not locate platform table in ", annot_file)
  annot <- read.delim(
    text = paste(lines[(b + 1):(e - 1)], collapse = "\n"),
    header = TRUE, sep = "\t", quote = "\"", check.names = FALSE, comment.char = ""
  )
  names(annot) <- make.names(names(annot))
  id_col <- names(annot)[tolower(names(annot)) == "id"][1]
  sym_col <- grep("^gene.?symbol$", names(annot), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(id_col) || is.na(sym_col)) stop("Could not identify ID/Gene symbol columns.")
  list(table = data.frame(ID = annot[[id_col]], symbol = annot[[sym_col]]),
       source = annot_file)
}

standardize_symbol <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("^\\s+|\\s+$", "", x)
  x <- gsub("\\s+", "", x)
  x <- gsub("^[-]+$", "", x)
  x <- gsub("///", ";", x, fixed = TRUE)
  x <- gsub("//", ";", x, fixed = TRUE)
  x <- gsub("\\|", ";", x)
  x <- gsub(",", ";", x)
  x <- gsub("/", ";", x)
  vapply(strsplit(x, ";", fixed = TRUE), function(parts) {
    parts <- parts[nzchar(parts)]
    if (length(parts) == 0) "" else parts[1]
  }, character(1))
}

mean_by_group <- function(mat, group) {
  idx <- split(seq_len(nrow(mat)), group)
  out <- do.call(rbind, lapply(idx, function(i) {
    if (length(i) == 1) mat[i, , drop = FALSE][1, ] else colMeans(mat[i, , drop = FALSE], na.rm = TRUE)
  }))
  out[!is.finite(out)] <- NA_real_
  rownames(out) <- names(idx)
  out
}

series <- read_series(series_file)
meta <- series$meta
expr <- series$expr

if (!all(meta$Sample_geo_accession == colnames(expr))) {
  stop("Sample metadata order does not match expression matrix columns.")
}

status_raw <- sub("^status:\\s*", "", meta$Sample_characteristics_ch1, ignore.case = TRUE)
group <- ifelse(status_raw == "cancer", "OSCC",
                ifelse(status_raw == "dysplasia", "Dysplasia",
                       ifelse(status_raw == "control", "Normal", NA_character_)))

sample_info <- data.frame(
  gsm = meta$Sample_geo_accession,
  title = meta$Sample_title,
  group = group,
  status_raw = status_raw,
  age = sub("^age:\\s*", "", meta$Sample_characteristics_ch1_2, ignore.case = TRUE),
  sex = sub("^Sex:\\s*", "", meta$Sample_characteristics_ch1_3, ignore.case = TRUE),
  platform = meta$Sample_platform_id,
  stringsAsFactors = FALSE
)

write.csv(sample_info, file.path(out_dir, "GSE30784_sample_manifest_all.csv"), row.names = FALSE)

keep <- sample_info$group %in% c("Dysplasia", "OSCC")
target_info <- sample_info[keep, ]
target_info$group <- factor(target_info$group, levels = c("Dysplasia", "OSCC"))
expr_target <- expr[, target_info$gsm, drop = FALSE]
colnames(expr_target) <- target_info$gsm

platform <- unique(target_info$platform)
if (length(platform) != 1) stop("Expected one platform; got: ", paste(platform, collapse = ","))
annot_res <- read_gpl_annot(platform, out_dir)
annot <- annot_res$table
annot$symbol <- standardize_symbol(annot$symbol)
annot <- annot[nzchar(annot$symbol), ]
annot <- annot[!duplicated(annot$ID), ]

common_ids <- intersect(rownames(expr_target), annot$ID)
expr_annot <- expr_target[common_ids, , drop = FALSE]
symbols <- annot$symbol[match(common_ids, annot$ID)]
gene_expr <- mean_by_group(expr_annot, symbols)

design <- model.matrix(~ group, data = target_info)
fit <- eBayes(lmFit(gene_expr, design))
tt <- topTable(fit, coef = "groupOSCC", number = Inf, adjust.method = "BH", sort.by = "P")
tt$gene_symbol <- rownames(tt)
tt <- tt[, c("gene_symbol", setdiff(names(tt), "gene_symbol"))]
tt$DEG <- !is.na(tt$adj.P.Val) & !is.na(tt$logFC) & tt$adj.P.Val < 0.001 & abs(tt$logFC) > 1

write.csv(target_info, file.path(out_dir, "GSE30784_OSCC_Dysplasia_sample_manifest.csv"), row.names = FALSE)
write.csv(data.frame(probe_id = common_ids, gene_symbol = symbols),
          file.path(out_dir, "GSE30784_GPL570_probe_gene_map_used.csv"), row.names = FALSE)
write.csv(gene_expr, file.path(out_dir, "GSE30784_OSCC_Dysplasia_gene_expression_gcRMA_processed.csv"))
write.csv(tt, file.path(out_dir, "GSE30784_OSCC_vs_Dysplasia_limma_all_genes.csv"), row.names = FALSE)
write.csv(tt[tt$DEG %in% TRUE, ],
          file.path(out_dir, "GSE30784_OSCC_vs_Dysplasia_DEG_adjP0.001_logFC1.csv"),
          row.names = FALSE)

pdf(file.path(out_dir, "GSE30784_OSCC_vs_Dysplasia_QC_plots.pdf"), width = 10, height = 8)
boxplot(gene_expr, las = 2, outline = FALSE, main = "GSE30784 OSCC/Dysplasia gene-level expression",
        ylab = "processed gcRMA expression")
pca <- prcomp(t(gene_expr[complete.cases(gene_expr), ]), center = TRUE, scale. = TRUE)
plot(pca$x[, 1], pca$x[, 2], pch = 19,
     col = ifelse(target_info$group == "OSCC", "firebrick", "steelblue"),
     xlab = "PC1", ylab = "PC2", main = "PCA")
legend("topright", legend = levels(target_info$group), pch = 19,
       col = c("steelblue", "firebrick"), bty = "n")
cors <- cor(gene_expr, use = "pairwise.complete.obs", method = "pearson")
heatmap(cors, symm = TRUE, margins = c(5, 5), main = "Sample correlation")
dev.off()

mean_cor <- rowMeans(cors, na.rm = TRUE)
outlier_table <- data.frame(
  gsm = names(mean_cor),
  group = as.character(target_info$group[match(names(mean_cor), target_info$gsm)]),
  mean_sample_correlation = as.numeric(mean_cor),
  stringsAsFactors = FALSE
)
outlier_table <- outlier_table[order(outlier_table$mean_sample_correlation), ]
write.csv(outlier_table, file.path(out_dir, "GSE30784_OSCC_vs_Dysplasia_sample_correlation_outlier_audit.csv"),
          row.names = FALSE)

sig <- tt$DEG %in% TRUE
up <- sig & tt$logFC > 1
down <- sig & tt$logFC < -1
expr_range <- range(expr_target, na.rm = TRUE)

manifest <- c(
  "dataset: GSE30784",
  paste0("platform: ", platform),
  paste0("input_series_matrix: ", series_file),
  "analysis: OSCC vs oral dysplasia DEA",
  "comparison: OSCC - Dysplasia",
  "excluded_samples: Normal/control",
  "processed_raw_status: processed GEO series matrix expression values",
  "normalization_from_user/GEO: processed gcRMA expression",
  "extra_log2_transform: none",
  "normalization_performed_here: none",
  "annotation: official GPL570 AnnotGPL via GEO",
  paste0("annotation_source: ", annot_res$source),
  "multi_symbol_rule: split common delimiters and keep first non-empty symbol; remove empty symbols",
  "multi_probe_gene_rule: mean aggregation",
  "limma: lmFit + eBayes + topTable",
  "p_adjustment: Benjamini-Hochberg",
  "contrast: OSCC - Dysplasia",
  "deg_criterion: adj.P.Val < 0.001 and abs(logFC) > 1",
  paste0("original_total_arrays: ", ncol(expr)),
  paste0("Normal_excluded: ", sum(sample_info$group == "Normal")),
  paste0("Dysplasia_samples_used: ", sum(target_info$group == "Dysplasia")),
  paste0("OSCC_samples_used: ", sum(target_info$group == "OSCC")),
  paste0("probe_level_matrix_dimension: ", paste(dim(expr_target), collapse = " x ")),
  paste0("annotated_probes_used: ", length(common_ids)),
  paste0("gene_level_matrix_dimension: ", paste(dim(gene_expr), collapse = " x ")),
  paste0("expression_range: ", paste(signif(expr_range, 5), collapse = " to ")),
  paste0("significant_DEG_count: ", sum(sig, na.rm = TRUE)),
  paste0("OSCC_up_count: ", sum(up, na.rm = TRUE)),
  paste0("OSCC_down_count: ", sum(down, na.rm = TRUE)),
  paste0("lowest_mean_sample_correlations: ",
         paste(head(paste(outlier_table$gsm, outlier_table$group,
                          signif(outlier_table$mean_sample_correlation, 4), sep = "="), 10),
               collapse = "; "))
)
writeLines(manifest, file.path(out_dir, "GSE30784_OSCC_vs_Dysplasia_DEA_manifest.txt"))

summary_df <- data.frame(
  metric = c("original_total_arrays", "Normal_excluded", "Dysplasia_samples_used",
             "OSCC_samples_used", "probe_level_rows", "probe_level_cols",
             "annotated_probes_used", "gene_level_rows", "gene_level_cols",
             "expr_min", "expr_max", "DEG_count", "OSCC_up", "OSCC_down"),
  value = c(ncol(expr), sum(sample_info$group == "Normal"), sum(target_info$group == "Dysplasia"),
            sum(target_info$group == "OSCC"), dim(expr_target)[1], dim(expr_target)[2],
            length(common_ids), dim(gene_expr)[1], dim(gene_expr)[2],
            expr_range[1], expr_range[2], sum(sig, na.rm = TRUE),
            sum(up, na.rm = TRUE), sum(down, na.rm = TRUE))
)
write.csv(summary_df, file.path(out_dir, "GSE30784_OSCC_vs_Dysplasia_DEA_summary.csv"), row.names = FALSE)

cat(paste(manifest, collapse = "\n"), "\n")
