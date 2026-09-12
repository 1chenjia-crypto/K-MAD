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

out_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/final_heatmap_leftlabels_1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_pdf <- file.path(out_dir, "Core19_coexpression_heatmap_leftlabels.pdf")
out_png <- file.path(out_dir, "Core19_coexpression_heatmap_leftlabels.png")

# =========================
# 2. 读取矩阵
# =========================
cor_mat <- read.csv(cor_file, row.names = 1, check.names = FALSE)
cor_mat <- as.matrix(cor_mat)
mode(cor_mat) <- "numeric"

cor_mat <- (cor_mat + t(cor_mat)) / 2
diag(cor_mat) <- 1

genes <- rownames(cor_mat)
n <- nrow(cor_mat)

# image() 默认左下角为原点，所以把矩阵上下翻转
mat_plot <- cor_mat[n:1, ]

# =========================
# 3. 颜色和刻度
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
# 4. 绘图函数
# =========================
draw_heatmap <- function(file, type = c("pdf", "png")) {
  type <- match.arg(type)

  if (type == "pdf") {
    pdf(file, width = 14, height = 12, useDingbats = FALSE)
  } else {
    png(file, width = 3000, height = 2600, res = 220, type = "cairo")
  }

  # layout 宽度比例：热图区域占 11，图例占 1.5
  layout(matrix(c(1,2), nrow = 1), widths = c(11, 1.5))
  
  # 边距：下 8，左 8，上 3，右 2
  par(mar = c(8, 8, 3, 4))

  # 主热图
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
    main = "Co-expression coherence of Core19 in GSE63898"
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
    cex.axis = 1.2,
    tick = FALSE
  )

  # y轴基因名（左侧）
  axis(
    2,
    at = 1:n,
    labels = rev(genes),
    las = 2,
    cex.axis = 1.2,
    tick = FALSE
  )

  box()

  # 图例
  par(mar = c(8, 1, 3, 6))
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
    cex.axis = 1.2,
    tick = FALSE
  )
  box()
  mtext("Spearman correlation", side = 4, line = 4, cex = 1.2)
  
  dev.off()
}

# =========================
# 5. 输出
# =========================
draw_heatmap(out_pdf, "pdf")
draw_heatmap(out_png, "png")

cat("Done!\n")
cat("PDF:", out_pdf, "\n")
cat("PNG:", out_png, "\n")