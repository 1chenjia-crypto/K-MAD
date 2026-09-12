## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
suppressPackageStartupMessages({
  library(limma)
  library(GEOquery)
})

options(stringsAsFactors = FALSE)

base_dir <- file.path(PROJECT_ROOT, "multi-disease/PIN"
series_file <- file.path(base_dir, "GSE6099_series_matrix.txt.gz")
out_dir <- file.path(base_dir, "GSE6099_PIN_vs_PCA_DEA")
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
  for (line in sample_lines) {
    fields <- parse_tsv_line(line)
    sample_meta[[sub("^!", "", fields[1])]] <- fields[-1]
  }
  sample_meta <- as.data.frame(sample_meta, check.names = FALSE)

  begin <- grep("^!series_matrix_table_begin", lines)
  end <- grep("^!series_matrix_table_end", lines)
  if (length(begin) != 1 || length(end) != 1) {
    stop("Could not locate the series matrix table in ", path)
  }
  mat_txt <- paste(lines[(begin + 1):(end - 1)], collapse = "\n")
  expr_df <- read.delim(
    text = mat_txt, header = TRUE, sep = "\t", quote = "\"",
    na.strings = c("null", "NA", ""), check.names = FALSE,
    comment.char = ""
  )
  rownames(expr_df) <- expr_df[[1]]
  expr <- as.matrix(expr_df[, -1, drop = FALSE])
  storage.mode(expr) <- "numeric"

  list(meta = sample_meta, expr = expr, lines = lines)
}

download_gpl_annotation <- function(out_dir) {
  annot_file <- file.path(out_dir, "GPL2013.annot.gz")
  submitter_file <- file.path(out_dir, "GPL2013_family.soft.gz")

  if (!file.exists(annot_file)) {
    res <- try(getGEOfile("GPL2013", destdir = out_dir, AnnotGPL = TRUE), silent = TRUE)
    if (!inherits(res, "try-error") && file.exists(res)) {
      file.rename(res, annot_file)
    }
  }

  if (file.exists(annot_file)) {
    con <- gzfile(annot_file, "rt")
    annot_lines <- readLines(con, warn = FALSE)
    close(con)
    b <- grep("^!platform_table_begin", annot_lines)
    e <- grep("^!platform_table_end", annot_lines)
    if (length(b) == 1 && length(e) == 1) {
      annot <- read.delim(
        text = paste(annot_lines[(b + 1):(e - 1)], collapse = "\n"),
        header = TRUE, sep = "\t", quote = "\"", check.names = FALSE,
        comment.char = ""
      )
    } else {
      annot <- read.delim(annot_file, comment.char = "#", quote = "\"", check.names = FALSE)
    }
    names(annot) <- make.names(names(annot))
    id_col <- names(annot)[tolower(names(annot)) == "id"][1]
    sym_col <- grep("^gene.?symbol$", names(annot), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(id_col) && !is.na(sym_col)) {
      return(list(table = data.frame(ID = annot[[id_col]], symbol = annot[[sym_col]]),
                  source = annot_file, source_type = "GEO AnnotGPL"))
    }
  }

  if (!file.exists(submitter_file)) {
    res <- try(getGEOfile("GPL2013", destdir = out_dir, amount = "full"), silent = TRUE)
    if (!inherits(res, "try-error") && file.exists(res)) {
      file.rename(res, submitter_file)
    }
  }
  if (!file.exists(submitter_file)) {
    stop("GPL2013 annotation could not be downloaded from GEO.")
  }

  gpl <- getGEO(filename = submitter_file)
  tab <- Table(gpl)
  names(tab) <- make.names(names(tab))
  id_col <- names(tab)[tolower(names(tab)) == "id"][1]
  sym_col <- grep("gene.?symbol|symbol", names(tab), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(id_col) || is.na(sym_col)) {
    stop("Could not identify probe ID and gene symbol columns in GPL2013.")
  }
  list(table = data.frame(ID = tab[[id_col]], symbol = tab[[sym_col]]),
       source = submitter_file, source_type = "GEO submitter GPL")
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
  split_idx <- split(seq_len(nrow(mat)), group)
  res <- lapply(split_idx, function(idx) {
    if (length(idx) == 1) mat[idx, , drop = FALSE][1, ] else colMeans(mat[idx, , drop = FALSE], na.rm = TRUE)
  })
  out <- do.call(rbind, res)
  out[!is.finite(out)] <- NA_real_
  rownames(out) <- names(split_idx)
  out
}

series <- read_series(series_file)
meta <- series$meta
expr <- series$expr

if (!all(meta$Sample_geo_accession == colnames(expr))) {
  stop("Sample metadata order does not match expression matrix columns.")
}

sample_info <- data.frame(
  gsm = meta$Sample_geo_accession,
  title = meta$Sample_title,
  characteristics = meta$Sample_characteristics_ch1,
  description = meta$Sample_description,
  data_processing = meta$Sample_data_processing,
  stringsAsFactors = FALSE
)

target_hybs <- grepl("^PCA_", sample_info$title) | grepl("^PIN_", sample_info$title)
sample_info <- sample_info[target_hybs, ]
expr_target <- expr[, sample_info$gsm, drop = FALSE]
colnames(expr_target) <- sample_info$title

sample_info$group <- ifelse(grepl("^PCA_", sample_info$title), "PCA", "PIN")
sample_info$case_id <- sub("([0-9]+)[ab]$", "\\1", sample_info$title)
sample_info$case_id <- sub("^(PCA|PIN)_", "\\1_", sample_info$case_id)

all_sample_text <- apply(meta, 1, paste, collapse = " ")
print_candidates <- grep("print|print-run|print run|array run|run [12]", all_sample_text,
                         ignore.case = TRUE, value = FALSE)
sample_info$print_run <- NA_character_

if (length(print_candidates) > 0) {
  # Kept intentionally conservative: use only per-sample text that explicitly says print run 1/2.
  target_text <- all_sample_text[match(sample_info$gsm, meta$Sample_geo_accession)]
  hit <- regmatches(target_text, regexpr("print[- ]?run[^0-9]*[12]|print[^0-9]*[12]",
                                        target_text, ignore.case = TRUE))
  sample_info$print_run <- ifelse(grepl("1", hit), "run1",
                                  ifelse(grepl("2", hit), "run2", NA_character_))
}

raw_hybridization_counts <- table(sample_info$group)

replicate_sets <- list(
  PCA_11 = c("PCA_11a", "PCA_11b"),
  PCA_30 = c("PCA_30a", "PCA_30b")
)
expr_cases <- expr_target
case_info <- sample_info
for (new_name in names(replicate_sets)) {
  reps <- replicate_sets[[new_name]]
  if (!all(reps %in% colnames(expr_cases))) stop("Missing replicate set: ", new_name)
  collapsed <- rowMeans(expr_cases[, reps, drop = FALSE], na.rm = TRUE)
  collapsed[!is.finite(collapsed)] <- NA_real_
  expr_cases <- cbind(expr_cases, collapsed)
  colnames(expr_cases)[ncol(expr_cases)] <- new_name
}
drop_reps <- unlist(replicate_sets, use.names = FALSE)
keep_cols <- setdiff(colnames(expr_cases), drop_reps)
expr_cases <- expr_cases[, keep_cols, drop = FALSE]

case_info <- unique(data.frame(
  case_id = sample_info$case_id,
  group = sample_info$group,
  print_run = sample_info$print_run,
  source_hybridizations = sample_info$title,
  stringsAsFactors = FALSE
))
case_rows <- lapply(colnames(expr_cases), function(case) {
  rows <- sample_info[sample_info$case_id == case | sample_info$title == case, ]
  pr <- unique(na.omit(rows$print_run))
  data.frame(
    case_id = case,
    group = unique(rows$group)[1],
    print_run = if (length(pr) == 1) pr else if (length(pr) > 1) "mixed" else NA_character_,
    source_hybridizations = paste(rows$title, collapse = "+"),
    stringsAsFactors = FALSE
  )
})
case_info <- do.call(rbind, case_rows)
case_info$group <- factor(case_info$group, levels = c("PIN", "PCA"))

expr_range <- range(expr_target, na.rm = TRUE)
probe_dim <- dim(expr_cases)

annot_res <- download_gpl_annotation(out_dir)
annot <- annot_res$table
annot$symbol <- standardize_symbol(annot$symbol)
annot <- annot[nzchar(annot$symbol), ]
annot <- annot[!duplicated(annot$ID), ]
common_ids <- intersect(rownames(expr_cases), annot$ID)
expr_annot <- expr_cases[common_ids, , drop = FALSE]
symbols <- annot$symbol[match(common_ids, annot$ID)]
gene_expr <- mean_by_group(expr_annot, symbols)

write.csv(sample_info, file.path(out_dir, "GSE6099_PIN_PCA_hybridization_manifest.csv"), row.names = FALSE)
write.csv(case_info, file.path(out_dir, "GSE6099_PIN_PCA_case_manifest.csv"), row.names = FALSE)
write.csv(data.frame(probe_id = common_ids, gene_symbol = symbols),
          file.path(out_dir, "GSE6099_GPL2013_probe_gene_map_used.csv"), row.names = FALSE)
write.csv(gene_expr, file.path(out_dir, "GSE6099_PIN_PCA_gene_expression_log2_processed.csv"))

print_tab <- table(case_info$group, ifelse(is.na(case_info$print_run), "missing", case_info$print_run))
print_run_estimable <- !any(is.na(case_info$print_run)) &&
  !("mixed" %in% case_info$print_run) &&
  ncol(print_tab) > 1 &&
  all(rowSums(print_tab > 0) > 1) &&
  qr(model.matrix(~ group + print_run, data = case_info))$rank ==
    ncol(model.matrix(~ group + print_run, data = case_info))

design_unadj <- model.matrix(~ group, data = case_info)
fit_unadj <- eBayes(lmFit(gene_expr, design_unadj))
tt_unadj <- topTable(fit_unadj, coef = "groupPCA", number = Inf, adjust.method = "BH", sort.by = "P")
tt_unadj$gene_symbol <- rownames(tt_unadj)
tt_unadj <- tt_unadj[, c("gene_symbol", setdiff(names(tt_unadj), "gene_symbol"))]
tt_unadj$DEG <- !is.na(tt_unadj$adj.P.Val) & !is.na(tt_unadj$logFC) & tt_unadj$adj.P.Val < 0.001 & abs(tt_unadj$logFC) > 1
write.csv(tt_unadj, file.path(out_dir, "GSE6099_PIN_vs_PCA_sensitivity_unadjusted_limma_all_genes.csv"),
          row.names = FALSE)
write.csv(tt_unadj[tt_unadj$DEG, ],
          file.path(out_dir, "GSE6099_PIN_vs_PCA_sensitivity_unadjusted_DEG_adjP0.001_logFC1.csv"),
          row.names = FALSE)

primary_status <- "stopped_no_primary_batch_adjusted_model"
tt_primary <- NULL
if (print_run_estimable) {
  design <- model.matrix(~ group + print_run, data = case_info)
  fit <- eBayes(lmFit(gene_expr, design))
  tt_primary <- topTable(fit, coef = "groupPCA", number = Inf, adjust.method = "BH", sort.by = "P")
  tt_primary$gene_symbol <- rownames(tt_primary)
  tt_primary <- tt_primary[, c("gene_symbol", setdiff(names(tt_primary), "gene_symbol"))]
  tt_primary$DEG <- !is.na(tt_primary$adj.P.Val) & !is.na(tt_primary$logFC) & tt_primary$adj.P.Val < 0.001 & abs(tt_primary$logFC) > 1
  write.csv(tt_primary, file.path(out_dir, "GSE6099_PIN_vs_PCA_primary_print_run_adjusted_limma_all_genes.csv"),
            row.names = FALSE)
  write.csv(tt_primary[tt_primary$DEG, ],
            file.path(out_dir, "GSE6099_PIN_vs_PCA_primary_print_run_adjusted_DEG_adjP0.001_logFC1.csv"),
            row.names = FALSE)
  primary_status <- "completed_print_run_adjusted"
}

pdf(file.path(out_dir, "GSE6099_PIN_vs_PCA_QC_plots.pdf"), width = 10, height = 8)
boxplot(gene_expr, las = 2, main = "GSE6099 PIN/PCA gene-level expression", ylab = "log2 processed ratio")
legend("topleft", legend = levels(case_info$group),
       fill = c("white", "gray80"), bty = "n")
pca <- prcomp(t(gene_expr[complete.cases(gene_expr), ]), center = TRUE, scale. = TRUE)
plot(pca$x[, 1], pca$x[, 2], pch = 19, col = ifelse(case_info$group == "PCA", "firebrick", "steelblue"),
     xlab = "PC1", ylab = "PC2", main = "PCA")
text(pca$x[, 1], pca$x[, 2], labels = case_info$case_id, pos = 3, cex = 0.6)
cors <- cor(gene_expr, use = "pairwise.complete.obs", method = "pearson")
heatmap(cors, symm = TRUE, margins = c(7, 7), main = "Sample correlation")
dev.off()

mean_cor <- rowMeans(cors, na.rm = TRUE)
outlier_table <- data.frame(
  case_id = names(mean_cor),
  group = as.character(case_info$group[match(names(mean_cor), case_info$case_id)]),
  mean_sample_correlation = as.numeric(mean_cor),
  stringsAsFactors = FALSE
)
outlier_table <- outlier_table[order(outlier_table$mean_sample_correlation), ]
write.csv(outlier_table, file.path(out_dir, "GSE6099_PIN_vs_PCA_sample_correlation_outlier_audit.csv"),
          row.names = FALSE)

deg_source <- if (!is.null(tt_primary)) tt_primary else tt_unadj
sig <- deg_source$DEG %in% TRUE
up <- sig & deg_source$logFC > 1
down <- sig & deg_source$logFC < -1

manifest <- c(
  "dataset: GSE6099",
  "platform: GPL2013",
  paste0("input_series_matrix: ", series_file),
  "analysis: standardized PIN vs primary prostate cancer DEA",
  "comparison: PCA - PIN",
  "processed_raw_status: processed GEO series matrix expression values",
  "geo_value_type: log2 normalized Median of Ratios / log2 ratio",
  "extra_log2_transform: none",
  "normalization_performed_here: none; no RMA, GC-RMA, quantile normalization, normalizeBetweenArrays",
  "replicate_handling: PCA_11a+PCA_11b and PCA_30a+PCA_30b averaged probe-wise on processed log2 scale",
  "annotation: official GPL2013 annotation via GEO",
  paste0("annotation_source: ", annot_res$source),
  paste0("annotation_source_type: ", annot_res$source_type),
  "multi_symbol_rule: split common delimiters and keep first non-empty symbol; remove empty symbols",
  "multi_probe_gene_rule: mean aggregation",
  "limma: lmFit + eBayes + topTable",
  "p_adjustment: Benjamini-Hochberg",
  "frozen_deg_criterion: adj.P.Val < 0.001 and abs(logFC) > 1",
  paste0("primary_status: ", primary_status),
  paste0("primary_covariates: ", if (print_run_estimable) "disease_group + print_run" else "not run; print_run missing/unestimable"),
  "sensitivity_model: disease_group only",
  paste0("original_PIN_hybridizations: ", raw_hybridization_counts[["PIN"]]),
  paste0("original_PCA_hybridizations: ", raw_hybridization_counts[["PCA"]]),
  paste0("independent_PIN_cases: ", sum(case_info$group == "PIN")),
  paste0("independent_PCA_cases: ", sum(case_info$group == "PCA")),
  paste0("total_independent_cases: ", nrow(case_info)),
  paste0("probe_level_matrix_dimension_after_replicate_handling: ", paste(probe_dim, collapse = " x ")),
  paste0("annotated_probes_used: ", length(common_ids)),
  paste0("gene_level_matrix_dimension: ", paste(dim(gene_expr), collapse = " x ")),
  paste0("expression_range_target_hybridizations: ", paste(signif(expr_range, 5), collapse = " to ")),
  paste0("print_run_distribution: ", paste(capture.output(print(print_tab)), collapse = " | ")),
  paste0("significant_DEG_count_reported_model: ", sum(sig, na.rm = TRUE)),
  paste0("PCA_up_count_reported_model: ", sum(up, na.rm = TRUE)),
  paste0("PCA_down_count_reported_model: ", sum(down, na.rm = TRUE)),
  paste0("lowest_mean_sample_correlations: ",
         paste(head(paste(outlier_table$case_id, signif(outlier_table$mean_sample_correlation, 4), sep = "="), 8),
               collapse = "; ")),
  paste0("string_v12_score700_candidate_ppi: ",
         if (sum(sig, na.rm = TRUE) >= 50 && sum(sig, na.rm = TRUE) <= 3000) "reasonable_by_DEG_count" else "caution_by_DEG_count"),
  "note: series matrix does not contain per-hybridization print-run fields; batch-adjusted primary DEA is stopped unless print_run is recoverable."
)
writeLines(manifest, file.path(out_dir, "GSE6099_PIN_vs_PCA_DEA_manifest.txt"))

summary_df <- data.frame(
  metric = c("primary_status", "original_PIN_hybridizations", "original_PCA_hybridizations",
             "independent_PIN_cases", "independent_PCA_cases", "probe_level_rows",
             "probe_level_cols", "annotated_probes_used", "gene_level_rows",
             "gene_level_cols", "expr_min", "expr_max", "DEG_count_reported_model",
             "PCA_up_reported_model", "PCA_down_reported_model"),
  value = c(primary_status, raw_hybridization_counts[["PIN"]], raw_hybridization_counts[["PCA"]],
            sum(case_info$group == "PIN"), sum(case_info$group == "PCA"), probe_dim[1],
            probe_dim[2], length(common_ids), dim(gene_expr)[1], dim(gene_expr)[2],
            expr_range[1], expr_range[2], sum(sig, na.rm = TRUE),
            sum(up, na.rm = TRUE), sum(down, na.rm = TRUE))
)
write.csv(summary_df, file.path(out_dir, "GSE6099_PIN_vs_PCA_DEA_summary.csv"), row.names = FALSE)

cat(paste(manifest, collapse = "\n"), "\n")
