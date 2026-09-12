## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# GSE20916 differential expression analysis: adenocarcinoma vs adenoma
# Data: ${KMAD_PROJECT_ROOT}/multi-disease/colorectal-adenoma
# Contrast: Adenocarcinoma - Adenoma
# Keep only macro adenoma (n = 45) and adenocarcinoma (n = 36) samples.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(dplyr)
  library(ggplot2)
  library(readr)
})

base_dir <- file.path(PROJECT_ROOT, "multi-disease/colorectal-adenoma"
gse_file <- file.path(base_dir, "GSE20916_series_matrix.txt.gz")
annot_file <- file.path(base_dir, "GPL570.annot.gz")
outdir <- file.path(base_dir, "result")
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

p_cutoff <- 0.001
logFC_cutoff <- 1.0

parse_geo_values <- function(line) {
  values <- strsplit(line, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", values)
}

read_geo_field <- function(lines, field, occurrence = 1) {
  hits <- grep(paste0("^", field, "\t"), lines, value = TRUE)
  if (length(hits) < occurrence) {
    stop("Cannot find GEO field: ", field, " occurrence ", occurrence)
  }
  parse_geo_values(hits[[occurrence]])
}

read_table_block <- function(file, begin_pat, end_pat) {
  lines <- readLines(gzfile(file), warn = FALSE)
  begin <- grep(begin_pat, lines)
  end <- grep(end_pat, lines)
  if (length(begin) != 1 || length(end) != 1 || end <= begin + 1) {
    stop("Cannot locate table block in: ", file)
  }
  fread(
    text = paste(lines[(begin + 1):(end - 1)], collapse = "\n"),
    sep = "\t",
    header = TRUE,
    quote = "\"",
    na.strings = c("", "NA", "null", "NULL"),
    data.table = FALSE,
    check.names = FALSE
  )
}

cat("\nReading GSE20916 series matrix ...\n")
series_lines <- readLines(gzfile(gse_file), warn = FALSE)
sample_info <- data.frame(
  sample_id = read_geo_field(series_lines, "!Sample_geo_accession"),
  title = read_geo_field(series_lines, "!Sample_title"),
  tissue = sub("^tissue: ", "", read_geo_field(series_lines, "!Sample_characteristics_ch1", 1)),
  stringsAsFactors = FALSE
)

sample_info$group <- case_when(
  grepl("^adenoma_", sample_info$title, ignore.case = TRUE) ~ "Adenoma",
  grepl("^adenocarcinoma_", sample_info$title, ignore.case = TRUE) ~ "Adenocarcinoma",
  TRUE ~ NA_character_
)

sample_info <- sample_info %>%
  filter(!grepl("\\(micro\\)", title, ignore.case = TRUE), group %in% c("Adenoma", "Adenocarcinoma")) %>%
  mutate(group = factor(group, levels = c("Adenoma", "Adenocarcinoma")))

cat("Sample group counts:\n")
print(table(sample_info$group))

expected_counts <- c(Adenoma = 45, Adenocarcinoma = 36)
observed_counts <- table(sample_info$group)
if (!all(observed_counts[names(expected_counts)] == expected_counts)) {
  stop(
    "Unexpected sample counts. Expected Adenoma=45 and Adenocarcinoma=36, got: ",
    paste(names(observed_counts), observed_counts, sep = "=", collapse = ", ")
  )
}

write_csv(sample_info, file.path(outdir, "GSE20916_adenoma_vs_adenocarcinoma_sample_info.csv"))

expr_df <- read_table_block(gse_file, "^!series_matrix_table_begin", "^!series_matrix_table_end")
probe_id_col <- colnames(expr_df)[1]
rownames(expr_df) <- expr_df[[probe_id_col]]
expr_df[[probe_id_col]] <- NULL

expr_mat <- as.matrix(expr_df)
storage.mode(expr_mat) <- "numeric"
expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]
expr_mat <- expr_mat[rowSums(is.na(expr_mat)) == 0, , drop = FALSE]

if (max(expr_mat, na.rm = TRUE) > 100) {
  expr_mat <- log2(expr_mat + 1)
}

cat("Probe-level expression matrix after filtering:", paste(dim(expr_mat), collapse = " x "), "\n")

if (!file.exists(annot_file)) {
  stop(
    "Missing GPL570 annotation file: ", annot_file, "\n",
    "Download it from https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
  )
}

cat("Reading GPL570 annotation ...\n")
platform <- read_table_block(annot_file, "^!platform_table_begin", "^!platform_table_end")
symbol_col <- intersect(
  c("Gene Symbol", "Gene symbol", "GENE_SYMBOL", "Symbol", "gene_assignment"),
  colnames(platform)
)[1]
if (is.na(symbol_col)) {
  stop("Cannot find a gene symbol column in GPL570 annotation. Columns: ", paste(colnames(platform), collapse = ", "))
}

annot <- platform %>%
  transmute(
    probe_id = as.character(ID),
    gene_symbol = as.character(.data[[symbol_col]])
  ) %>%
  filter(!is.na(gene_symbol), gene_symbol != "", gene_symbol != "---") %>%
  mutate(gene_symbol = trimws(sub(" ///.*$", "", gene_symbol))) %>%
  filter(gene_symbol != "", gene_symbol != "---")

expr_annot <- as.data.frame(expr_mat) %>%
  mutate(probe_id = rownames(expr_mat)) %>%
  inner_join(annot, by = "probe_id")

cat("Annotated probes:", nrow(expr_annot), "\n")

gene_expr <- expr_annot %>%
  select(-probe_id) %>%
  group_by(gene_symbol) %>%
  summarise_all(mean) %>%
  ungroup()

gene_expr_mat <- as.data.frame(gene_expr)
rownames(gene_expr_mat) <- gene_expr_mat$gene_symbol
gene_expr_mat$gene_symbol <- NULL
gene_expr_mat <- as.matrix(gene_expr_mat)
gene_expr_mat <- gene_expr_mat[, sample_info$sample_id, drop = FALSE]

cat("Gene-level expression matrix:", paste(dim(gene_expr_mat), collapse = " x "), "\n")

design <- model.matrix(~ 0 + sample_info$group)
colnames(design) <- levels(sample_info$group)

fit <- lmFit(gene_expr_mat, design)
contrast_matrix <- makeContrasts(Adenocarcinoma - Adenoma, levels = design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

deg_gene <- topTable(fit2, number = Inf, adjust.method = "BH")
deg_gene$gene_symbol <- rownames(deg_gene)
deg_gene <- deg_gene[, c("gene_symbol", setdiff(colnames(deg_gene), "gene_symbol"))]

deg_gene_sig <- deg_gene %>% filter(adj.P.Val < p_cutoff, abs(logFC) > logFC_cutoff)
deg_gene_up <- deg_gene_sig %>% filter(logFC > 0)
deg_gene_down <- deg_gene_sig %>% filter(logFC < 0)

write_csv(deg_gene, file.path(outdir, "GSE20916_adenocarcinoma_vs_adenoma_gene_level_all.csv"))
write_csv(deg_gene_sig, file.path(outdir, "GSE20916_adenocarcinoma_vs_adenoma_gene_level_sig.csv"))
write_csv(deg_gene_up, file.path(outdir, "GSE20916_adenocarcinoma_vs_adenoma_gene_level_up.csv"))
write_csv(deg_gene_down, file.path(outdir, "GSE20916_adenocarcinoma_vs_adenoma_gene_level_down.csv"))

cat("\n========== GSE20916 results ==========\n")
cat("Significant DEGs:", nrow(deg_gene_sig), "\n")
cat("Up in adenocarcinoma:", nrow(deg_gene_up), "\n")
cat("Down in adenocarcinoma:", nrow(deg_gene_down), "\n")

deg_gene$Significance <- ifelse(
  deg_gene$adj.P.Val < p_cutoff & abs(deg_gene$logFC) > logFC_cutoff,
  ifelse(deg_gene$logFC > 0, "Up", "Down"),
  "Not Sig"
)

volcano <- ggplot(deg_gene, aes(x = logFC, y = -log10(adj.P.Val), color = Significance)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Sig" = "grey70")) +
  labs(
    title = "GSE20916 Adenocarcinoma vs Adenoma (Gene-level)",
    x = "log2 Fold Change (Adenocarcinoma - Adenoma)",
    y = "-log10(adj.P.Val)"
  ) +
  theme_minimal() +
  theme(legend.position = "top")

ggsave(
  file.path(outdir, "GSE20916_adenocarcinoma_vs_adenoma_gene_level_volcano.pdf"),
  volcano,
  width = 7,
  height = 6
)

cat("Done. Results written to: ", outdir, "\n", sep = "")
