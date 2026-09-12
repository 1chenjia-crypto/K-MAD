## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# =========================================================
# 0. 路径配置
# =========================================================

BASE_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module"

# CoreMitosis 可以直接用 core19 目录下的基因文件；
# 如果你的文件名不同，下面自动尝试多个候选文件。
COREMITOSIS_CANDIDATE_FILES <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/Core19_gene_list.txt"

# K-MAD Module_11
MODULE11_GENE_FILE <- file.path(BASE_DIR, "KMAD_Module_11.txt")

EXPR_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_gene_level_expr_mat.rds"
SAMPLE_INFO_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_sample_info.rds"

OUT_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/module_score_coremitosis_module11"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PDF_OUT <- file.path(OUT_DIR, "Figure4d_CoreMitosis_Module11_module_score_boxplot.pdf")
PNG_OUT <- file.path(OUT_DIR, "Figure4d_CoreMitosis_Module11_module_score_boxplot.png")
SCORE_CSV_OUT <- file.path(OUT_DIR, "CoreMitosis_Module11_module_score_per_sample_long.csv")
SCORE_WIDE_CSV_OUT <- file.path(OUT_DIR, "CoreMitosis_Module11_module_score_per_sample_wide.csv")
STATS_OUT <- file.path(OUT_DIR, "CoreMitosis_Module11_module_score_stats.csv")
GENE_USED_OUT <- file.path(OUT_DIR, "CoreMitosis_Module11_genes_used.csv")

# =========================================================
# 1. 工具函数
# =========================================================

normalize_gene <- function(g) {
  if (is.na(g)) return("")
  g <- gsub("\ufeff", "", as.character(g))
  g <- trimws(g)
  g <- toupper(g)
  return(g)
}

load_gene_list <- function(gene_file) {
  if (!file.exists(gene_file)) {
    stop("Gene file not found: ", gene_file)
  }

  x <- readLines(gene_file, warn = FALSE)
  x <- paste(x, collapse = "\n")
  x <- gsub("[,;\\t ]+", "\n", x)

  genes <- unlist(strsplit(x, "\n"))
  genes <- vapply(genes, normalize_gene, character(1))
  genes <- unique(genes[genes != ""])

  return(genes)
}

find_existing_file <- function(candidate_files) {
  existing <- candidate_files[file.exists(candidate_files)]
  if (length(existing) == 0) {
    return(NA_character_)
  }
  return(existing[1])
}

calc_module_score <- function(expr_mat, genes, module_name) {
  genes_present <- intersect(genes, rownames(expr_mat))
  genes_missing <- setdiff(genes, rownames(expr_mat))

  cat("\n[", module_name, "] input genes: ", length(genes), "\n", sep = "")
  cat("[", module_name, "] genes present: ", length(genes_present), "\n", sep = "")
  cat("[", module_name, "] genes missing: ", length(genes_missing), "\n", sep = "")

  if (length(genes_missing) > 0) {
    cat("[", module_name, "] missing genes:\n", sep = "")
    print(genes_missing)
  }

  if (length(genes_present) < 2) {
    stop("[", module_name, "] too few genes present for module score.")
  }

  sub_expr <- expr_mat[genes_present, , drop = FALSE]

  # 按基因进行 z-score
  zscore_mat <- t(scale(t(sub_expr)))

  # 去除 sd=0 导致的 NA 行
  na_rows <- apply(zscore_mat, 1, function(x) any(is.na(x)))
  if (any(na_rows)) {
    cat("[", module_name, "] remove genes with NA z-score: ", sum(na_rows), "\n", sep = "")
    zscore_mat <- zscore_mat[!na_rows, , drop = FALSE]
  }

  if (nrow(zscore_mat) < 2) {
    stop("[", module_name, "] too few genes after removing NA rows.")
  }

  score <- colMeans(zscore_mat)

  list(
    score = score,
    genes_present = rownames(zscore_mat),
    genes_missing = genes_missing
  )
}

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-300) return("<1e-300")
  formatC(p, format = "e", digits = 3)
}

# =========================================================
# 2. 读取基因集
# =========================================================

cat("读取基因集...\n")

coremitosis_file <- find_existing_file(COREMITOSIS_CANDIDATE_FILES)

if (is.na(coremitosis_file)) {
  cat("[WARN] 未找到 CoreMitosis 基因文件，将使用脚本内置 CoreMitosis 19 基因。\n")

  coremitosis_genes <- c(
    "ASPM", "AURKA", "BUB1", "CCNA2", "CCNB1", "CCNB2", "CDK1",
    "CDKN3", "CENPF", "HMMR", "KIF20A", "NDC80", "NUSAP1",
    "RRM2", "TOP2A", "TPX2", "TTK", "UBE2C", "ZWINT"
  )
} else {
  cat("CoreMitosis gene file: ", coremitosis_file, "\n")
  coremitosis_genes <- load_gene_list(coremitosis_file)
}

module11_genes <- load_gene_list(MODULE11_GENE_FILE)

cat("\nCoreMitosis genes: ", length(coremitosis_genes), "\n")
print(coremitosis_genes)

cat("\nModule_11 checkpoint-brake genes: ", length(module11_genes), "\n")
print(module11_genes)

# =========================================================
# 3. 读取表达矩阵与样本信息
# =========================================================

cat("\n读取 gene-level 表达矩阵和样本信息...\n")

expr_mat <- readRDS(EXPR_RDS)
sample_info <- readRDS(SAMPLE_INFO_RDS)

expr_mat <- as.matrix(expr_mat)
rownames(expr_mat) <- toupper(rownames(expr_mat))

cat("表达矩阵维度：", dim(expr_mat), "\n")
cat("样本信息维度：", dim(sample_info), "\n")

if (!"sample_id" %in% colnames(sample_info)) {
  sample_info$sample_id <- rownames(sample_info)
}

if (!"group" %in% colnames(sample_info)) {
  stop("sample_info 中未找到 group 列，请检查 GSE63898_sample_info.rds")
}

sample_info <- sample_info %>%
  dplyr::filter(sample_id %in% colnames(expr_mat))

expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]

sample_info$group <- factor(sample_info$group, levels = c("cirrhosis", "HCC"))
sample_info$group_label <- factor(
  ifelse(sample_info$group == "cirrhosis", "Cirrhosis", "HCC"),
  levels = c("Cirrhosis", "HCC")
)

cat("\n样本分组统计：\n")
print(table(sample_info$group_label))

# =========================================================
# 4. 计算 module score
# =========================================================

cat("\n计算 module score...\n")

core_res <- calc_module_score(
  expr_mat = expr_mat,
  genes = coremitosis_genes,
  module_name = "CoreMitosis"
)

brake_res <- calc_module_score(
  expr_mat = expr_mat,
  genes = module11_genes,
  module_name = "Checkpoint_brake"
)

# 保存实际使用基因
make_gene_status_df <- function(module_name, genes, status) {
  if (length(genes) == 0) {
    return(data.frame(
      Module = character(0),
      Gene = character(0),
      Status = character(0),
      stringsAsFactors = FALSE
    ))
  }

  data.frame(
    Module = rep(module_name, length(genes)),
    Gene = genes,
    Status = rep(status, length(genes)),
    stringsAsFactors = FALSE
  )
}

genes_used_df <- bind_rows(
  make_gene_status_df("CoreMitosis", core_res$genes_present, "used"),
  make_gene_status_df("Checkpoint-brake", brake_res$genes_present, "used"),
  make_gene_status_df("CoreMitosis", core_res$genes_missing, "missing"),
  make_gene_status_df("Checkpoint-brake", brake_res$genes_missing, "missing")
)

write_csv(genes_used_df, GENE_USED_OUT)

# 宽表
score_wide <- data.frame(
  sample_id = names(core_res$score),
  CoreMitosis = as.numeric(core_res$score),
  Checkpoint_brake = as.numeric(brake_res$score),
  stringsAsFactors = FALSE
) %>%
  left_join(sample_info, by = "sample_id")

write_csv(score_wide, SCORE_WIDE_CSV_OUT)

# 长表，用于 ggplot
plot_df <- bind_rows(
  score_wide %>%
    transmute(
      sample_id,
      group_label,
      Module = "CoreMitosis",
      module_score = CoreMitosis
    ),
  score_wide %>%
    transmute(
      sample_id,
      group_label,
      Module = "Checkpoint-brake",
      module_score = Checkpoint_brake
    )
)

plot_df$Module <- factor(
  plot_df$Module,
  levels = c("CoreMitosis", "Checkpoint-brake")
)

plot_df$group_label <- factor(
  plot_df$group_label,
  levels = c("Cirrhosis", "HCC")
)

write_csv(plot_df, SCORE_CSV_OUT)

# =========================================================
# 5. 统计检验
# =========================================================

cat("\n进行 Wilcoxon 检验...\n")

stats_df <- plot_df %>%
  group_by(Module) %>%
  summarise(
    n_cirrhosis = sum(group_label == "Cirrhosis"),
    n_HCC = sum(group_label == "HCC"),
    mean_cirrhosis = mean(module_score[group_label == "Cirrhosis"], na.rm = TRUE),
    mean_HCC = mean(module_score[group_label == "HCC"], na.rm = TRUE),
    median_cirrhosis = median(module_score[group_label == "Cirrhosis"], na.rm = TRUE),
    median_HCC = median(module_score[group_label == "HCC"], na.rm = TRUE),
    p_value = wilcox.test(module_score ~ group_label)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_label = paste0("P = ", vapply(p_value, format_p, character(1))),
    direction = case_when(
      median_HCC > median_cirrhosis ~ "HCC higher",
      median_HCC < median_cirrhosis ~ "Cirrhosis higher",
      TRUE ~ "No median difference"
    )
  )

write_csv(stats_df, STATS_OUT)

cat("\n统计结果：\n")
print(stats_df)

# =========================================================
# 6. 绘图：grouped boxplot
# =========================================================

cat("\n绘制 CoreMitosis vs checkpoint-brake module score boxplot...\n")

group_colors <- c(
  "Cirrhosis" = "#66C2E0",
  "HCC" = "#F26B5B"
)

# 每个模块对应一个 p 值注释
p_anno <- plot_df %>%
  group_by(Module) %>%
  summarise(
    y = max(module_score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(stats_df %>% select(Module, p_label), by = "Module")

y_range <- max(plot_df$module_score, na.rm = TRUE) - min(plot_df$module_score, na.rm = TRUE)
if (y_range == 0) y_range <- 1

p_anno <- p_anno %>%
  mutate(y = y + 0.10 * y_range)

p <- ggplot(plot_df, aes(x = Module, y = module_score, fill = group_label)) +
  geom_boxplot(
    width = 0.58,
    outlier.shape = NA,
    alpha = 0.86,
    color = "black",
    linewidth = 0.65,
    position = position_dodge(width = 0.72)
  ) +
  geom_jitter(
    aes(color = group_label),
    position = position_jitterdodge(
      jitter.width = 0.16,
      dodge.width = 0.72
    ),
    size = 1.8,
    alpha = 0.45
  ) +
  scale_fill_manual(values = group_colors, name = NULL) +
  scale_color_manual(values = group_colors, name = NULL) +
  geom_text(
    data = p_anno,
    aes(x = Module, y = y, label = p_label),
    inherit.aes = FALSE,
    size = 4.5,
    fontface = "bold"
  ) +
  labs(
    title = "Module scores of mitotic execution and checkpoint-brake programs",
    x = NULL,
    y = "Module score"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.title.y = element_text(face = "bold", size = 16),
    axis.text.x = element_text(face = "bold", size = 14),
    axis.text.y = element_text(size = 13),
    legend.position = "top",
    legend.text = element_text(size = 13),
    plot.margin = margin(8, 12, 8, 8)
  )

# PDF
pdf(PDF_OUT, width = 7.6, height = 5.8, useDingbats = FALSE)
print(p)
dev.off()

# PNG
png(
  filename = PNG_OUT,
  width = 7.6,
  height = 5.8,
  units = "in",
  res = 300,
  type = "cairo"
)
print(p)
dev.off()

cat("\n完成！\n")
cat("PDF: ", PDF_OUT, "\n")
cat("PNG: ", PNG_OUT, "\n")
cat("Long CSV: ", SCORE_CSV_OUT, "\n")
cat("Wide CSV: ", SCORE_WIDE_CSV_OUT, "\n")
cat("Stats: ", STATS_OUT, "\n")
cat("Genes used: ", GENE_USED_OUT, "\n")