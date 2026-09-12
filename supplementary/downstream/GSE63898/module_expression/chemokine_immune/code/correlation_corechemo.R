## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

suppressPackageStartupMessages({
  library(pheatmap)
  library(RColorBrewer)
})

# =========================================================
# 0. 路径配置
# =========================================================
CORE_GENE_FILE <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/main_module/venn_output/CoreChemo_genes.txt"

EXPR_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_gene_level_expr_mat.rds"

OUT_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/main_module/coreChemo/correlation_heatmap_1"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PDF_OUT <- file.path(OUT_DIR, "CoreChemo_correlation_heatmap.pdf")
PNG_OUT <- file.path(OUT_DIR, "CoreChemo_correlation_heatmap.png")
COR_CSV_OUT <- file.path(OUT_DIR, "CoreChemo_spearman_correlation_matrix.csv")
GENE_USED_OUT <- file.path(OUT_DIR, "CoreChemo_genes_used.txt")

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
# 2. 读取表达矩阵
# =========================================================
cat("\n读取 gene-level 表达矩阵...\n")
expr_mat <- readRDS(EXPR_RDS)
expr_mat <- as.matrix(expr_mat)
rownames(expr_mat) <- toupper(rownames(expr_mat))

cat("表达矩阵维度：", dim(expr_mat), "\n")

# =========================================================
# 3. 取 CoreChemo 基因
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
  stop("可用于相关性热图的 CoreChemo 基因太少，无法继续。")
}

writeLines(genes_present, GENE_USED_OUT)

core_expr <- expr_mat[genes_present, , drop = FALSE]

# =========================================================
# 4. 计算 Spearman 相关矩阵
# =========================================================
cat("\n计算 CoreChemo 基因间 Spearman 相关矩阵...\n")

cor_mat <- cor(
  t(core_expr),
  method = "spearman",
  use = "pairwise.complete.obs"
)

# 保证对称矩阵，避免数值精度问题
cor_mat <- (cor_mat + t(cor_mat)) / 2
diag(cor_mat) <- 1

# 保存相关矩阵
write.csv(cor_mat, COR_CSV_OUT, quote = FALSE)

cat("相关矩阵维度：", dim(cor_mat), "\n")
cat("相关矩阵已保存：", COR_CSV_OUT, "\n")

# =========================================================
# 5. 颜色设置
# =========================================================
# 蓝-白-红配色，适合相关系数
heat_colors <- colorRampPalette(c(
  "#5B8CC0",
  "#BFD3E6",
  "#F4F4F4",
  "#E7B39A",
  "#D96B57",
  "#C41632"
))(100)

breaks <- seq(0.15, 1, length.out = 101)


# =========================================================
# 6. 绘图函数
# =========================================================
plot_heatmap <- function(filename = NULL, device_type = c("pdf", "png")) {
  device_type <- match.arg(device_type)

  if (device_type == "pdf") {
    pdf(filename, width = 8.2, height = 7.2)
  } else if (device_type == "png") {
    png(filename, width = 2400, height = 2100, res = 300, type = "cairo")
  }

  pheatmap(
    mat = cor_mat,
    color = heat_colors,
    breaks = breaks,
    border_color = "white",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    display_numbers = FALSE,
    fontsize = 10,
    fontsize_col = 10,
    angle_col = 45,
    main = "Co-expression coherence of CoreChemo in GSE63898",
    legend = TRUE,
    treeheight_row = 40,
    treeheight_col = 40,
    show_rownames = FALSE,  # 不显示右侧基因名
    show_colnames = TRUE    # 保留底部基因名
  )
  dev.off()
}

# =========================================================
# 7. 保存图形
# =========================================================
cat("\n绘制 CoreChemo 相关性热图...\n")

plot_heatmap(PDF_OUT, "pdf")
plot_heatmap(PNG_OUT, "png")

cat("\n完成！\n")
cat("PDF: ", PDF_OUT, "\n")
cat("PNG: ", PNG_OUT, "\n")
cat("Correlation CSV: ", COR_CSV_OUT, "\n")
cat("Genes used: ", GENE_USED_OUT, "\n")