## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# GSE59246 standardized DEA: breast-cancer IBC versus DCIS
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(dplyr)
  library(ggplot2)
  library(readr)
})

base_dir <- file.path(PROJECT_ROOT, "multi-disease/breast-cancer"
gse_file <- file.path(base_dir, "GSE59246_series_matrix.txt.gz")
annot_file <- file.path(base_dir, "GPL13607_annotation.tsv")
outdir <- file.path(base_dir, "result")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
p_cutoff <- 0.001
logFC_cutoff <- 1.0

parse_geo_values <- function(line) {
  gsub('^"|"$', "", strsplit(line, "\t", fixed = TRUE)[[1]][-1])
}
read_geo_field <- function(lines, field, occurrence = 1) {
  hit <- grep(paste0("^", field, "\t"), lines, value = TRUE)
  if (length(hit) < occurrence) stop("Missing GEO field: ", field)
  parse_geo_values(hit[[occurrence]])
}
read_table_block <- function(file, begin_pat, end_pat) {
  lines <- readLines(gzfile(file), warn = FALSE)
  begin <- grep(begin_pat, lines); end <- grep(end_pat, lines)
  if (length(begin) != 1 || length(end) != 1 || end <= begin + 1) stop("Cannot locate table block: ", file)
  fread(text = paste(lines[(begin + 1):(end - 1)], collapse = "\n"), sep = "\t",
        header = TRUE, quote = "\"", na.strings = c("", "NA", "null", "NULL"),
        data.table = FALSE, check.names = FALSE)
}

series_lines <- readLines(gzfile(gse_file), warn = FALSE)
all_ids <- read_geo_field(series_lines, "!Sample_geo_accession")
titles <- read_geo_field(series_lines, "!Sample_title")
characteristics <- read_geo_field(series_lines, "!Sample_characteristics_ch1", 1)
sample_info <- data.frame(sample_id = all_ids, title = titles,
                          characteristics = characteristics, stringsAsFactors = FALSE)
sample_info$group <- case_when(
  grepl("^DCIS-", sample_info$title, ignore.case = TRUE) ~ "DCIS",
  grepl("^IBC-", sample_info$title, ignore.case = TRUE) ~ "IBC",
  TRUE ~ NA_character_
)
sample_info$excluded <- is.na(sample_info$group)
total_excluded <- sum(sample_info$excluded)
sample_info <- sample_info %>% filter(!is.na(group)) %>%
  mutate(group = factor(group, levels = c("DCIS", "IBC")))
counts <- table(sample_info$group)
if (!all(counts[c("DCIS", "IBC")] == c(46, 56))) stop("Unexpected group counts")
write_csv(sample_info, file.path(outdir, "GSE59246_dcis_vs_ibc_sample_info.csv"))

expr_df <- read_table_block(gse_file, "^!series_matrix_table_begin", "^!series_matrix_table_end")
probe_id_col <- colnames(expr_df)[1]
rownames(expr_df) <- expr_df[[probe_id_col]]; expr_df[[probe_id_col]] <- NULL
expr_mat_all <- as.matrix(expr_df); storage.mode(expr_mat_all) <- "numeric"
expr_mat <- expr_mat_all[, sample_info$sample_id, drop = FALSE]
na_probe_count <- sum(rowSums(is.na(expr_mat)) > 0)
expr_mat <- expr_mat[rowSums(is.na(expr_mat)) == 0, , drop = FALSE]
value_min <- min(expr_mat); value_max <- max(expr_mat)
additional_log2 <- FALSE
if (value_max > 100) { expr_mat <- log2(expr_mat + 1); additional_log2 <- TRUE }

platform <- fread(annot_file, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE, quote = "")
symbol_col <- intersect(c("Gene symbol", "Gene Symbol", "GeneName", "GENE_SYMBOL", "Symbol", "gene_assignment"), colnames(platform))[1]
if (is.na(symbol_col)) stop("No GPL13607 gene symbol column")
annot_raw <- as.character(platform[[symbol_col]])
annot <- data.frame(probe_id = as.character(platform$ID), gene_symbol_raw = annot_raw, stringsAsFactors = FALSE) %>%
  mutate(gene_symbol = trimws(sub(" ///.*$", "", gene_symbol_raw))) %>%
  filter(!is.na(gene_symbol), gene_symbol != "", gene_symbol != "---")
expr_annot <- as.data.frame(expr_mat) %>% mutate(probe_id = rownames(expr_mat)) %>% inner_join(annot, by = "probe_id")
gene_expr <- expr_annot %>% select(-probe_id, -gene_symbol_raw) %>% group_by(gene_symbol) %>% summarise_all(mean) %>% ungroup()
gene_expr_mat <- as.matrix(as.data.frame(gene_expr)[, -1, drop = FALSE])
rownames(gene_expr_mat) <- gene_expr$gene_symbol
gene_expr_mat <- gene_expr_mat[, sample_info$sample_id, drop = FALSE]

sample_distribution <- data.frame(sample_id = colnames(gene_expr_mat), group = as.character(sample_info$group), median = apply(gene_expr_mat, 2, median), mean = colMeans(gene_expr_mat), sd = apply(gene_expr_mat, 2, sd), IQR = apply(gene_expr_mat, 2, IQR), stringsAsFactors = FALSE)
median_center <- median(sample_distribution$median)
median_mad <- mad(sample_distribution$median, constant = 1)
sample_distribution$median_outlier_3MAD <- if (median_mad > 0) abs(sample_distribution$median - median_center) > 3 * median_mad else FALSE
write_tsv(sample_distribution, file.path(outdir, "GSE59246_sample_expression_distribution.tsv"))

design <- model.matrix(~ 0 + sample_info$group); colnames(design) <- c("DCIS", "IBC")
fit <- eBayes(contrasts.fit(lmFit(gene_expr_mat, design), makeContrasts(IBC - DCIS, levels = design)))
deg <- topTable(fit, number = Inf, adjust.method = "BH"); deg$gene_symbol <- rownames(deg)
deg <- deg[, c("gene_symbol", setdiff(colnames(deg), "gene_symbol"))]
sig <- deg %>% filter(adj.P.Val < p_cutoff, abs(logFC) > logFC_cutoff)
up <- sig %>% filter(logFC > 0); down <- sig %>% filter(logFC < 0)
write_csv(deg, file.path(outdir, "GSE59246_ibc_vs_dcis_gene_level_all.csv"))
write_csv(sig, file.path(outdir, "GSE59246_ibc_vs_dcis_gene_level_sig.csv"))
write_csv(up, file.path(outdir, "GSE59246_ibc_vs_dcis_gene_level_up.csv"))
write_csv(down, file.path(outdir, "GSE59246_ibc_vs_dcis_gene_level_down.csv"))

deg$Significance <- ifelse(deg$adj.P.Val < p_cutoff & abs(deg$logFC) > logFC_cutoff, ifelse(deg$logFC > 0, "Up", "Down"), "Not Sig")
p <- ggplot(deg, aes(logFC, -log10(adj.P.Val), color = Significance)) + geom_point(alpha = .6, size = 1) +
  scale_color_manual(values = c(Up = "red", Down = "blue", `Not Sig` = "grey70")) +
  labs(title = "GSE59246 IBC vs DCIS (Gene-level)", x = "log2 Fold Change (IBC - DCIS)", y = "-log10(adj.P.Val)") +
  theme_minimal() + theme(legend.position = "top")
ggsave(file.path(outdir, "GSE59246_ibc_vs_dcis_gene_level_volcano.pdf"), p, width = 7, height = 6)

audit <- data.frame(metric = c("total GEO samples", "selected samples", "DCIS samples", "IBC samples", "excluded samples", "probe rows raw", "probe rows after NA filter", "annotated probe rows", "gene-level genes", "expression min", "expression max", "NA-containing probes", "additional_log2_applied", "sample median min", "sample median max", "sample SD min", "sample SD max", "obvious sample median outliers", "DEG total", "IBC-up", "IBC-down", "threshold"), value = c(length(all_ids), nrow(sample_info), sum(sample_info$group == "DCIS"), sum(sample_info$group == "IBC"), total_excluded, nrow(expr_mat_all), nrow(expr_mat), nrow(expr_annot), nrow(gene_expr_mat), value_min, value_max, na_probe_count, additional_log2, min(sample_distribution$median), max(sample_distribution$median), min(sample_distribution$sd), max(sample_distribution$sd), sum(sample_distribution$median_outlier_3MAD), nrow(sig), nrow(up), nrow(down), "adj.P.Val < 0.001 & abs(logFC) > 1"))
write_tsv(audit, file.path(outdir, "GSE59246_dea_audit.tsv"))
manifest <- list(dataset = "GSE59246", platform = "GPL13607", contrast = "IBC - DCIS", selected_samples = c(DCIS = 46, IBC = 56), excluded_groups = c("Normal breast tissue", "other non-DCIS/IBC samples"), input = gse_file, annotation = annot_file, preprocessing = list(source = "GEO Series Matrix processed expression", additional_log2_applied = additional_log2, expression_range = c(value_min, value_max), note = "No additional RMA/GC-RMA/quantile normalization"), probe_to_gene = "first symbol before ///; trim; mean aggregation", method = "limma lmFit -> contrasts.fit -> eBayes -> topTable; BH", threshold = "adj.P.Val < 0.001 & abs(logFC) > 1", outputs = outdir)
jsonlite::write_json(manifest, file.path(outdir, "GSE59246_dea_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("GSE59246 complete: DCIS=%d IBC=%d genes=%d DEG=%d up=%d down=%d range=[%.4f, %.4f]\n", nrow(sample_info[sample_info$group == "DCIS", ]), nrow(sample_info[sample_info$group == "IBC", ]), nrow(gene_expr_mat), nrow(sig), nrow(up), nrow(down), value_min, value_max))
