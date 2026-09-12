## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

options(bitmapType = "cairo")

# =========================
# 1. 文件路径
# =========================
cor_file <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/Core19_spearman_correlation_matrix.csv"

out_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/correlation_heatmap_with_dendrogram"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_pdf <- file.path(out_dir, "Core19_coexpression_heatmap_with_dendrogram.pdf")
out_png <- file.path(out_dir, "Core19_coexpression_heatmap_with_dendrogram.png")

# =========================
# 2. 读取矩阵
# =========================
cor_mat <- read.csv(cor_file, row.names = 1, check.names = FALSE)
cor_mat <- as.matrix(cor_mat)
mode(cor_mat) <- "numeric"

# 保证矩阵对称，并将对角线设为 1
cor_mat <- (cor_mat + t(cor_mat)) / 2
diag(cor_mat) <- 1

# =========================
# 3. 层次聚类并重排矩阵
# =========================
# 对相关矩阵做聚类，距离定义为 1 - correlation
# 因为 Core19 相关性都比较高，所以该距离可以反映共表达相似性

# dist_mat <- as.dist(1 - cor_mat)
# hc <- hclust(dist_mat, method = "average")

# gene_order <- hc$labels[hc$order]

dist_mat <- as.dist(1 - cor_mat)
hc <- hclust(dist_mat, method = "average")

# =========================
# 压缩聚类树高度（让枝干更短）
# scale_factor 越小，树越矮
# 建议先试 0.45 ~ 0.60
# =========================
hc$height <- hc$height / max(hc$height) * 0.5

gene_order <- hc$labels[hc$order]

cor_mat <- cor_mat[gene_order, gene_order, drop = FALSE]

genes <- rownames(cor_mat)
n <- nrow(cor_mat)

# image() 默认左下角为原点，所以把矩阵上下翻转
mat_plot <- cor_mat[n:1, ]

# 顶部树和左侧树
dend_top <- as.dendrogram(hc)
dend_left <- as.dendrogram(hc)

# 左侧树需要与热图 y 轴方向一致，因此后面绘图时使用 rev(dend_left)

# =========================
# 4. 颜色和刻度
# =========================
zlim <- c(0.75, 1.00)

cols <- colorRampPalette(c(
  "#5B8CC0",  # blue
  "#BFD3E6",  # light blue
  "#F4F4F4",  # near white
  "#E7B39A",  # light warm
  "#D96B57",  # orange-red
  "#C41632"   # red
))(100)

legend_ticks <- c(0.75, 0.80, 0.85, 0.90, 0.95, 1.00)

# =========================
# 5. 绘图函数
# =========================
draw_heatmap <- function(file, type = c("pdf", "png")) {
  type <- match.arg(type)

  if (type == "pdf") {
    pdf(file, width = 15, height = 13, useDingbats = FALSE)
  } else {
    png(file, width = 3300, height = 2900, res = 220, type = "cairo")
  }

  # 布局：
  # [空白] [顶部树] [图例上方空白]
  # [左树] [热图]   [图例]
  #
  # 1: 左上空白
  # 2: top dendrogram
  # 3: 右上空白
  # 4: left dendrogram
  # 5: heatmap
  # 6: legend
  layout(
    matrix(c(
      1, 2, 3,
      4, 5, 6
    ), nrow = 2, byrow = TRUE),
    widths = c(0.6, 11, 1.5),
    heights = c(0.8, 11)
  )

  # -------------------------
  # 1. 左上空白
  # -------------------------
  par(mar = c(0, 0, 0, 0))
  plot.new()

  # -------------------------
  # 2. 顶部 dendrogram
  # -------------------------
  par(mar = c(0, 8, 3, 4))
  plot(
  dend_top,
  axes = FALSE,
  xlab = "",
  ylab = "",
  leaflab = "none",
  main = "Co-expression coherence of Core19 in GSE63898",
  cex.main = 2.2,
  font.main = 2
)

  # -------------------------
  # 3. 右上空白
  # -------------------------
  par(mar = c(0, 0, 0, 0))
  plot.new()

  # -------------------------
  # 4. 左侧 dendrogram
  # -------------------------
  par(mar = c(8, 0, 0, 0))
  plot(
    rev(dend_left),
    horiz = TRUE,
    axes = FALSE,
    xlab = "",
    ylab = "",
    leaflab = "none"
  )

  # -------------------------
  # 5. 主热图
  # -------------------------
  par(mar = c(8, 2, 0, 4))

  image(
    x = 1:n,
    y = 1:n,
    z = t(mat_plot),
    col = cols,
    zlim = zlim,
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = ""
  )

  # 网格线
  abline(h = seq(0.5, n + 0.5, by = 1), col = "#F2F2F2", lwd = 1)
  abline(v = seq(0.5, n + 0.5, by = 1), col = "#F2F2F2", lwd = 1)

  # x轴基因名（下方）
  axis(
    1,
    at = 1:n,
    labels = genes,
    las = 2,
    cex.axis = 1.15,
    tick = FALSE
  )

#   # y轴基因名（左侧）
  axis(
    2,
    at = 1:n,
    labels = FALSE,
    las = 2,
    cex.axis = 1.15,
    tick = FALSE
  )

  box()

  # -------------------------
  # 6. 图例
  # -------------------------
  par(mar = c(8, 1, 0, 6))

  legend_y <- seq(zlim[1], zlim[2], length.out = 100)
  legend_z <- matrix(legend_y, nrow = 1, ncol = length(legend_y))

  image(
    x = c(0, 1),
    y = legend_y,
    z = legend_z,
    col = cols,
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = ""
  )

  axis(
    4,
    at = legend_ticks,
    labels = sprintf("%.2f", legend_ticks),
    las = 2,
    cex.axis = 1.15,
    tick = FALSE
  )

  box()
  mtext("Spearman correlation", side = 4, line = 4, cex = 1.15)

  dev.off()
}

# =========================
# 6. 输出
# =========================
draw_heatmap(out_pdf, "pdf")
draw_heatmap(out_png, "png")

cat("Done!\n")
cat("PDF:", out_pdf, "\n")
cat("PNG:", out_png, "\n")
cat("Gene order:\n")
cat(paste(genes, collapse = "; "), "\n")