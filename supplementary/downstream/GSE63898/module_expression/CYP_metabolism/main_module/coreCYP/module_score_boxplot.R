## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# =========================================================
# 0. 路径配置
# =========================================================
CORE_GENE_FILE <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/CYP_metabolism/main_module/venn_output/CoreCYP_genes.txt"

EXPR_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_gene_level_expr_mat.rds"
SAMPLE_INFO_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_sample_info.rds"

OUT_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/CYP_metabolism/main_module/coreCYP/module_score"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PDF_OUT <- file.path(OUT_DIR, "CoreCYP_module_score_boxplot.pdf")
PNG_OUT <- file.path(OUT_DIR, "CoreCYP_module_score_boxplot.png")
CSV_OUT <- file.path(OUT_DIR, "CoreCYP_module_score_per_sample.csv")
GENE_USED_OUT <- file.path(OUT_DIR, "CoreCYP_genes_used.txt")

# =========================================================
# 1. 读取 CoreCYP 基因集
# =========================================================
cat("读取 CoreCYP 基因集...\n")

core_genes <- readLines(CORE_GENE_FILE, warn = FALSE)
core_genes <- trimws(core_genes)
core_genes <- toupper(core_genes)
core_genes <- unique(core_genes[core_genes != ""])

cat("CoreCYP 基因数：", length(core_genes), "\n")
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

# 确保样本顺序一致
sample_info <- sample_info %>%
  dplyr::filter(sample_id %in% colnames(expr_mat))

expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]

# =========================================================
# 3. 取 CoreCYP 在表达矩阵中的基因
# =========================================================
genes_present <- intersect(core_genes, rownames(expr_mat))
genes_missing <- setdiff(core_genes, rownames(expr_mat))

cat("\n表达矩阵中可用 CoreCYP 基因数：", length(genes_present), "\n")
cat("缺失基因数：", length(genes_missing), "\n")

if (length(genes_missing) > 0) {
  cat("缺失基因：\n")
  print(genes_missing)
}

if (length(genes_present) < 3) {
  stop("可用于 module score 的 CoreCYP 基因太少，无法继续。")
}

writeLines(genes_present, GENE_USED_OUT)

core_expr <- expr_mat[genes_present, , drop = FALSE]

# =========================================================
# 4. 按基因做 z-score
# =========================================================
cat("\n计算基因级 z-score...\n")

zscore_mat <- t(scale(t(core_expr)))

# 去掉可能产生 NA 的行（例如标准差为0）
na_rows <- apply(zscore_mat, 1, function(x) any(is.na(x)))
if (any(na_rows)) {
  cat("移除含 NA 的基因：", sum(na_rows), "\n")
  zscore_mat <- zscore_mat[!na_rows, , drop = FALSE]
}

cat("用于 module score 的最终基因数：", nrow(zscore_mat), "\n")

# =========================================================
# 5. 计算每个样本的 module score
# =========================================================
cat("\n计算每个样本的 CoreCYP module score...\n")

module_score <- colMeans(zscore_mat)

plot_df <- data.frame(
  sample_id = names(module_score),
  module_score = as.numeric(module_score),
  stringsAsFactors = FALSE
) %>%
  left_join(sample_info, by = "sample_id")

# 整理分组顺序和命名
plot_df$group <- factor(plot_df$group, levels = c("cirrhosis", "HCC"))
plot_df$group_label <- factor(
  ifelse(plot_df$group == "cirrhosis", "Cirrhosis", "HCC"),
  levels = c("Cirrhosis", "HCC")
)

write_csv(plot_df, CSV_OUT)

# =========================================================
# 6. 统计检验
# =========================================================
cat("\n进行 Wilcoxon 检验...\n")

wilcox_res <- wilcox.test(module_score ~ group_label, data = plot_df)
p_value <- wilcox_res$p.value

p_label <- paste0(
  "Wilcoxon P = ",
  formatC(p_value, format = "e", digits = 3)
)

cat("Wilcoxon P-value:", p_val, "\n")

# =========================================================
# 7. 绘图
# =========================================================
cat("\n绘制 CoreCYP module score boxplot...\n")

y_max <- max(plot_df$module_score, na.rm = TRUE)
y_min <- min(plot_df$module_score, na.rm = TRUE)
y_pos <- y_max + 0.12 * (y_max - y_min)

p <- ggplot(plot_df, aes(x = group_label, y = module_score, fill = group_label)) +
  geom_boxplot(width = 0.45, outlier.shape = NA, alpha = 0.85, color = "black", linewidth = 0.8) +
  geom_jitter(aes(color = group_label), width = 0.18, size = 2.2, alpha = 0.45) +
  scale_fill_manual(values = c("Cirrhosis" = "#66C2E0", "HCC" = "#F26B5B")) +
  scale_color_manual(values = c("Cirrhosis" = "#66C2E0", "HCC" = "#F26B5B")) +
  annotate("text", x = 1.5, y = y_pos, label = p_label, size = 6) +
  labs(
    title = "CoreCYP module score",
    x = NULL,
    y = "CoreCYP module score"
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 24),
    axis.title.y = element_text(face = "bold", size = 20),
    axis.text.x = element_text(face = "bold", size = 18),
    axis.text.y = element_text(size = 16),
    legend.position = "none"
  )

ggsave(PDF_OUT, p, width = 7.2, height = 6.6)

ggsave(
  filename = PNG_OUT,
  plot = p,
  width = 7.2,
  height = 6.6,
  dpi = 300,
  device = "png",
  type = "cairo"
)

cat("\n完成！\n")
cat("PDF: ", PDF_OUT, "\n")
cat("PNG: ", PNG_OUT, "\n")
cat("CSV: ", CSV_OUT, "\n")
cat("Genes used: ", GENE_USED_OUT, "\n")