## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# Core19 module score boxplot
# GSE63898: Cirrhosis vs HCC
# ============================================================

library(dplyr)
library(ggplot2)
library(readr)

# ================== 路径设置 ==================

outdir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/core19_score"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

gene_expr_rds <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_gene_level_expr_mat.rds"
sample_info_rds <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_sample_info.rds"

# ================== Core19 基因 ==================

core19_genes <- c(
  "ASPM", "AURKA", "BUB1", "CCNA2", "CCNB1", "CCNB2", "CDK1",
  "CDKN3", "CENPF", "HMMR", "KIF20A", "NDC80", "NUSAP1",
  "RRM2", "TOP2A", "TPX2", "TTK", "UBE2C", "ZWINT"
)

# ================== 读取表达矩阵和样本信息 ==================

gene_expr_mat <- readRDS(gene_expr_rds)
sample_info <- readRDS(sample_info_rds)

sample_info <- sample_info %>%
  mutate(
    group = factor(group, levels = c("cirrhosis", "HCC"))
  )

# ================== 检查基因匹配 ==================

core19_found <- intersect(core19_genes, rownames(gene_expr_mat))
core19_missing <- setdiff(core19_genes, rownames(gene_expr_mat))

cat("Core19 genes found:", length(core19_found), "\n")
cat("Missing genes:", paste(core19_missing, collapse = "; "), "\n")

if (length(core19_found) < 10) {
  stop("Too few Core19 genes found in expression matrix. Please check gene symbols.")
}

# ================== 计算 module score ==================
# 每个基因在所有样本中 z-score，然后对 Core19 基因取平均

expr_core <- gene_expr_mat[core19_found, sample_info$sample_id, drop = FALSE]

expr_core_z <- t(scale(t(expr_core)))
expr_core_z[is.na(expr_core_z)] <- 0

core19_score <- colMeans(expr_core_z)

score_df <- data.frame(
  sample_id = names(core19_score),
  Core19_score = as.numeric(core19_score),
  stringsAsFactors = FALSE
) %>%
  left_join(sample_info, by = "sample_id") %>%
  filter(!is.na(group))

# 保存 score 结果
write_csv(score_df, file.path(outdir, "Core19_module_score_by_sample.csv"))

# ================== 统计检验 ==================

wilcox_res <- wilcox.test(Core19_score ~ group, data = score_df)

p_value <- wilcox_res$p.value


p_label <- paste0(
  "Wilcoxon P = ",
  formatC(p_value, format = "e", digits = 3)
)

cat("Wilcoxon P-value:", p_value, "\n")

# ================== 绘图 ==================

p <- ggplot(score_df, aes(x = group, y = Core19_score, fill = group)) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.85,
    linewidth = 0.4
  ) +
  geom_jitter(
    aes(color = group),
    width = 0.18,
    size = 1.1,
    alpha = 0.45,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c("cirrhosis" = "#4DBBD5", "HCC" = "#E64B35"),
    labels = c("Cirrhosis", "HCC")
  ) +
  scale_color_manual(
    values = c("cirrhosis" = "#4DBBD5", "HCC" = "#E64B35")
  ) +
  labs(
    x = NULL,
    y = "Core19 module score",
    title = "Core19 module score"
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(score_df$Core19_score, na.rm = TRUE) * 1.08,
    label = p_label,
    size = 4
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 13, face = "bold"),
    legend.position = "none"
  ) +
  coord_cartesian(
    ylim = c(
      min(score_df$Core19_score, na.rm = TRUE) * 1.08,
      max(score_df$Core19_score, na.rm = TRUE) * 1.18
    )
  )

pdf_out <- file.path(outdir, "Figure_Core19_module_score_boxplot.pdf")
png_out <- file.path(outdir, "Figure_Core19_module_score_boxplot.png")

ggsave(pdf_out, p, width = 4.8, height = 4.6)
ggsave(png_out, p, width = 4.8, height = 4.6, dpi = 400, type = "cairo")

cat("Saved PDF:", pdf_out, "\n")
cat("Saved PNG:", png_out, "\n")