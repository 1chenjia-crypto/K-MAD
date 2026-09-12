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

CORE_GENE_FILE <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/main_module/venn_output/CoreChemo_genes.txt"

EXPR_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_gene_level_expr_mat.rds"
SAMPLE_INFO_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_sample_info.rds"

OUT_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/main_module/coreChemo/module_score"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PDF_OUT <- file.path(OUT_DIR, "CoreChemo_module_score_boxplot.pdf")
PNG_OUT <- file.path(OUT_DIR, "CoreChemo_module_score_boxplot.png")
CSV_OUT <- file.path(OUT_DIR, "CoreChemo_module_score_per_sample.csv")
GENE_USED_OUT <- file.path(OUT_DIR, "CoreChemo_genes_used.txt")
STATS_OUT <- file.path(OUT_DIR, "CoreChemo_module_score_stats.csv")

# =========================================================
# 1. 读取 CoreChemo 基因集
# =========================================================

cat("读取 CoreChemo 基因集...\n")

core_genes <- readLines(CORE_GENE_FILE, warn = FALSE)
core_genes <- trimws(core_genes)
core_genes <- toupper(core_genes)
core_genes <- unique(core_genes[core_genes != ""])

cat("CoreChemo 基因数：", length(core_genes), "\n")
print(core_genes)

# =========================================================
# 2. 读取表达矩阵与样本信息
# =========================================================

cat("\n读取 gene-level 表达矩阵...\n")
expr_mat <- readRDS(EXPR_RDS)
sample_info <- readRDS(SAMPLE_INFO_RDS)

expr_mat <- as.matrix(expr_mat)
rownames(expr_mat) <- toupper(rownames(expr_mat))

cat("表达矩阵维度：", dim(expr_mat), "\n")
cat("样本信息维度：", dim(sample_info), "\n")

# =========================================================
# 3. 对齐样本信息
# =========================================================

if (!"sample_id" %in% colnames(sample_info)) {
  sample_info$sample_id <- rownames(sample_info)
}

if (!"group" %in% colnames(sample_info)) {
  stop("sample_info 中未找到 group 列，请检查 GSE63898_sample_info.rds")
}

sample_info <- sample_info %>%
  dplyr::filter(sample_id %in% colnames(expr_mat))

expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]

# 分组顺序
sample_info$group <- factor(sample_info$group, levels = c("cirrhosis", "HCC"))

cat("\n样本分组统计：\n")
print(table(sample_info$group))

# =========================================================
# 4. 提取 CoreChemo 基因表达矩阵
# =========================================================

genes_present <- intersect(core_genes, rownames(expr_mat))
genes_missing <- setdiff(core_genes, rownames(expr_mat))

cat("\n表达矩阵中可用 CoreChemo 基因数：", length(genes_present), "\n")
cat("缺失基因数：", length(genes_missing), "\n")

if (length(genes_missing) > 0) {
  cat("缺失基因：\n")
  print(genes_missing)
}

if (length(genes_present) < 3) {
  stop("可用于 module score 的 CoreChemo 基因太少，无法继续。")
}

writeLines(genes_present, GENE_USED_OUT)

core_expr <- expr_mat[genes_present, , drop = FALSE]

# =========================================================
# 5. 按基因计算 z-score
# =========================================================

cat("\n计算基因级 z-score...\n")

zscore_mat <- t(scale(t(core_expr)))

# 去除可能出现 NA 的基因，例如表达无变化导致 sd=0
na_rows <- apply(zscore_mat, 1, function(x) any(is.na(x)))
if (any(na_rows)) {
  cat("移除含 NA 的基因：", sum(na_rows), "\n")
  zscore_mat <- zscore_mat[!na_rows, , drop = FALSE]
}

cat("用于 module score 的最终基因数：", nrow(zscore_mat), "\n")

# =========================================================
# 6. 计算每个样本的 CoreChemo module score
# =========================================================

cat("\n计算每个样本的 CoreChemo module score...\n")

module_score <- colMeans(zscore_mat)

plot_df <- data.frame(
  sample_id = names(module_score),
  module_score = as.numeric(module_score),
  stringsAsFactors = FALSE
) %>%
  left_join(sample_info, by = "sample_id")

plot_df$group <- factor(plot_df$group, levels = c("cirrhosis", "HCC"))
plot_df$group_label <- factor(
  ifelse(plot_df$group == "cirrhosis", "Cirrhosis", "HCC"),
  levels = c("Cirrhosis", "HCC")
)

write_csv(plot_df, CSV_OUT)

# =========================================================
# 7. 统计检验
# =========================================================

cat("\n进行 Wilcoxon 检验...\n")

wilcox_res <- wilcox.test(module_score ~ group_label, data = plot_df)
p_val <- wilcox_res$p.value
p_label <- paste0(
  "Wilcoxon P = ",
  formatC(p_value, format = "e", digits = 3)
)

cat("Wilcoxon P-value:", p_val, "\n")

summary_stats <- plot_df %>%
  group_by(group_label) %>%
  summarise(
    n = n(),
    mean_score = mean(module_score, na.rm = TRUE),
    median_score = median(module_score, na.rm = TRUE),
    sd_score = sd(module_score, na.rm = TRUE),
    .groups = "drop"
  )

summary_stats$p_value <- p_val
write_csv(summary_stats, STATS_OUT)

cat("\n分组统计：\n")
print(summary_stats)

# =========================================================
# 8. 绘图
# =========================================================

cat("\n绘制 CoreChemo module score boxplot...\n")

y_max <- max(plot_df$module_score, na.rm = TRUE)
y_min <- min(plot_df$module_score, na.rm = TRUE)
y_range <- y_max - y_min
y_pos <- y_max + 0.12 * y_range

p <- ggplot(plot_df, aes(x = group_label, y = module_score, fill = group_label)) +
  geom_boxplot(
    width = 0.45,
    outlier.shape = NA,
    alpha = 0.85,
    color = "black",
    linewidth = 0.8
  ) +
  geom_jitter(
    aes(color = group_label),
    width = 0.18,
    size = 2.2,
    alpha = 0.45
  ) +
  scale_fill_manual(values = c("Cirrhosis" = "#66C2E0", "HCC" = "#F26B5B")) +
  scale_color_manual(values = c("Cirrhosis" = "#66C2E0", "HCC" = "#F26B5B")) +
  annotate(
    "text",
    x = 1.5,
    y = y_pos,
    label = p_label,
    size = 6
  ) +
  labs(
    title = "CoreChemo module score",
    x = NULL,
    y = "CoreChemo module score"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
    axis.title.y = element_text(face = "bold", size = 20),
    axis.text.x = element_text(face = "bold", size = 18),
    axis.text.y = element_text(size = 16),
    legend.position = "none"
  )

# PDF
pdf(PDF_OUT, width = 7.2, height = 6.6, useDingbats = FALSE)
print(p)
dev.off()

# PNG，服务器无图形界面时用 cairo
png(
  filename = PNG_OUT,
  width = 7.2,
  height = 6.6,
  units = "in",
  res = 300,
  type = "cairo"
)
print(p)
dev.off()

cat("\n完成！\n")
cat("PDF: ", PDF_OUT, "\n")
cat("PNG: ", PNG_OUT, "\n")
cat("CSV: ", CSV_OUT, "\n")
cat("Stats: ", STATS_OUT, "\n")
cat("Genes used: ", GENE_USED_OUT, "\n")