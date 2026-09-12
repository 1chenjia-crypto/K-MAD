## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(pheatmap)
  library(RColorBrewer)
})

# =========================================================
# 0. 路径配置
# =========================================================

cor_file <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/Core19_spearman_correlation_matrix.csv"

out_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/correlation_3"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_pdf <- file.path(out_dir, "Core19_coexpression_heatmap_leftlabels.pdf")
out_png <- file.path(out_dir, "Core19_coexpression_heatmap_leftlabels.png")

# =========================================================
# 1. 读取相关矩阵
# =========================================================

cat("读取 Core19 Spearman correlation matrix...\n")

cor_mat <- read.csv(
  cor_file,
  row.names = 1,
  check.names = FALSE,
  encoding = "utf-8"
)

cor_mat <- as.matrix(cor_mat)
mode(cor_mat) <- "numeric"

# 保证矩阵对称、对角线为 1
cor_mat <- (cor_mat + t(cor_mat)) / 2
diag(cor_mat) <- 1

cat("相关矩阵维度：", dim(cor_mat), "\n")

# =========================================================
# 2. 颜色设置：保持和原第二个代码一致
# =========================================================

# 保持原代码的相关系数显示范围
zlim <- c(0.75, 1.00)

# 保持原代码的颜色映射
heat_colors <- colorRampPalette(c(
  "#5B8CC0",  # blue
  "#BFD3E6",  # light blue
  "#F4F4F4",  # near white
  "#E7B39A",  # light warm
  "#D96B57",  # orange-red
  "#C41632"   # red
))(100)

# pheatmap 需要 breaks 长度 = 颜色数 + 1
breaks <- seq(zlim[1], zlim[2], length.out = length(heat_colors) + 1)

# 保持原代码图例刻度
legend_ticks <- c(0.75, 0.80, 0.85, 0.90, 0.95, 1.00)
legend_labels <- sprintf("%.2f", legend_ticks)

# =========================================================
# 3. 绘图函数：style 对齐第一个代码，但数值范围/颜色保持原第二个代码
# =========================================================

plot_heatmap <- function(filename = NULL, device_type = c("pdf", "png")) {
  device_type <- match.arg(device_type)

  if (device_type == "pdf") {
    pdf(filename, width = 8.2, height = 7.2, useDingbats = FALSE)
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
    fontsize_row = 10,
    fontsize_col = 10,
    angle_col = 45,
    main = "Co-expression coherence of Core19 in GSE63898",
    legend = TRUE,
    legend_breaks = legend_ticks,
    legend_labels = legend_labels,
    treeheight_row = 40,
    treeheight_col = 40,
    show_rownames = FALSE
  )

  dev.off()
}

# =========================================================
# 4. 输出图形
# =========================================================

cat("\n绘制 Core19 相关性热图...\n")

plot_heatmap(out_pdf, "pdf")
plot_heatmap(out_png, "png")

cat("\n完成！\n")
cat("PDF: ", out_pdf, "\n")
cat("PNG: ", out_png, "\n")