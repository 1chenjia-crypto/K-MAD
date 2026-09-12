## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# Top50 DEG heatmap for GSE63898 - 优化美化版
# ============================================================

library(GEOquery)
library(dplyr)
library(readr)
library(pheatmap)
library(RColorBrewer)

# ================== 路径设置 ==================
outdir <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result"
gse_file <- file.path(PROJECT_ROOT, "LIHC/data/geo/dataset/GSE63898_series_matrix.txt"
up_file <- file.path(outdir, "GSE63898_gene_level_up.csv")
down_file <- file.path(outdir, "GSE63898_gene_level_down.csv")

# 优化后的输出文件
heatmap_pdf_v2 <- file.path(outdir, "Figure3-1C_Top50_DEG_heatmap_v2.pdf")
heatmap_png_v2 <- file.path(outdir, "Figure3-1C_Top50_DEG_heatmap_v2.png")

gene_expr_rds <- file.path(outdir, "GSE63898_gene_level_expr_mat.rds")
sample_info_rds <- file.path(outdir, "GSE63898_sample_info.rds")

# ================== 1. 读取数据 ==================
cat("\n读取已完成的 DEG 结果...\n")

deg_up <- read_csv(up_file)
deg_down <- read_csv(down_file)

top_n_each <- 25

top_up <- deg_up %>%
  arrange(adj.P.Val) %>%
  slice_head(n = top_n_each) %>%
  mutate(Direction = "Upregulated")  # 改成完整单词更正式

top_down <- deg_down %>%
  arrange(adj.P.Val) %>%
  slice_head(n = top_n_each) %>%
  mutate(Direction = "Downregulated")

top50_deg <- bind_rows(top_up, top_down)

# ================== 2. 读取表达矩阵 ==================
if (file.exists(gene_expr_rds) && file.exists(sample_info_rds)) {
  gene_expr_mat <- readRDS(gene_expr_rds)
  sample_info <- readRDS(sample_info_rds)
} else {
  # ... 你原来的代码 ...
}

# ================== 3. 提取 Top50 表达矩阵 ==================
top50_genes <- intersect(top50_deg$gene_symbol, rownames(gene_expr_mat))
heat_expr <- gene_expr_mat[top50_genes, sample_info$sample_id, drop = FALSE]

# ================== 4. Z-score 标准化（改进版）==================
heat_expr_z <- t(scale(t(heat_expr)))
heat_expr_z[is.na(heat_expr_z)] <- 0

# 更合理的极值处理：使用百分位数而非固定阈值
quantiles <- quantile(heat_expr_z, probs = c(0.01, 0.99), na.rm = TRUE)
heat_expr_z[heat_expr_z > quantiles[2]] <- quantiles[2]
heat_expr_z[heat_expr_z < quantiles[1]] <- quantiles[1]

# ================== 5. 样本排序：Cirrhosis 在左，HCC 在右 ==================

sample_info_sorted <- sample_info %>%
  mutate(
    group = factor(group, levels = c("cirrhosis", "HCC"))
  ) %>%
  arrange(group)

heat_expr_z <- heat_expr_z[, sample_info_sorted$sample_id, drop = FALSE]

# ================== 6. 基因排序：Down 在上，Up 在下 ==================
# 这样图会呈现：
# 上半部分：Cirrhosis 高、HCC 低
# 下半部分：Cirrhosis 低、HCC 高

gene_order <- c(
  top_down %>% arrange(adj.P.Val) %>% pull(gene_symbol),
  top_up %>% arrange(adj.P.Val) %>% pull(gene_symbol)
)

gene_order <- intersect(gene_order, rownames(heat_expr_z))
heat_expr_z <- heat_expr_z[gene_order, , drop = FALSE]

# ================== 7. 样本注释：只保留 Group ==================

annotation_col <- data.frame(
  Group = sample_info_sorted$group,
  row.names = sample_info_sorted$sample_id
)

annotation_col$Group <- factor(
  annotation_col$Group,
  levels = c("cirrhosis", "HCC"),
  labels = c("Cirrhosis", "HCC")
)

ann_colors <- list(
  Group = c(
    "Cirrhosis" = "#4DBBD5",
    "HCC" = "#E64B35"
  )
)

# 柔和一点的蓝白红
heat_colors <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)

# 固定色标范围到 -2 到 2，更直观
heat_expr_z[heat_expr_z > 2] <- 2
heat_expr_z[heat_expr_z < -2] <- -2

# 分界线位置
n_cirrhosis <- sum(sample_info_sorted$group == "cirrhosis")
n_down <- nrow(top_down)

# ================== 8. 输出文件 ==================

heatmap_pdf_v3 <- file.path(outdir, "Figure3-1C_Top50_DEG_heatmap_v3_clean.pdf")
heatmap_png_v3 <- file.path(outdir, "Figure3-1C_Top50_DEG_heatmap_v3_clean.png")

# ================== 9. 绘制 PDF ==================

pdf(heatmap_pdf_v3, width = 9.5, height = 8)

pheatmap(
  heat_expr_z,
  color = heat_colors,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  
  gaps_col = n_cirrhosis,
  gaps_row = n_down,
  
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  scale = "none",
  border_color = NA,
  main = "",
  
  legend = TRUE,
  legend_breaks = c(-2, -1, 0, 1, 2),
  legend_labels = c("-2", "-1", "0", "1", "2"),
  
  fontsize = 9
)

dev.off()

# ================== 10. 绘制 PNG ==================

png(
  filename = heatmap_png_v3,
  width = 3000,
  height = 2500,
  res = 300,
  type = "cairo"
)

pheatmap(
  heat_expr_z,
  color = heat_colors,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  
  gaps_col = n_cirrhosis,
  gaps_row = n_down,
  
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  scale = "none",
  border_color = NA,
  main = "",
  
  legend = TRUE,
  legend_breaks = c(-2, -1, 0, 1, 2),
  legend_labels = c("-2", "-1", "0", "1", "2"),
  
  fontsize = 9
)

dev.off()

cat("\nClean Top50 DEG heatmap 完成！\n")
cat("PDF:", heatmap_pdf_v3, "\n")
cat("PNG:", heatmap_png_v3, "\n")