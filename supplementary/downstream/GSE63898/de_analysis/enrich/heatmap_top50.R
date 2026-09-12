## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# Top50 DEG heatmap for GSE63898
# 直接读取已完成差异分析结果：
#   - GSE63898_gene_level_up.csv
#   - GSE63898_gene_level_down.csv
#
# 不重新运行差异分析，只用于绘制 Top50 DEG 表达热图
# ============================================================

library(GEOquery)
library(dplyr)
library(readr)
library(pheatmap)

# ================== 路径设置 ==================

outdir <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result"

gse_file <- file.path(PROJECT_ROOT, "LIHC/data/geo/dataset/GSE63898_series_matrix.txt"

up_file <- file.path(outdir, "GSE63898_gene_level_up.csv")
down_file <- file.path(outdir, "GSE63898_gene_level_down.csv")

heatmap_pdf <- file.path(outdir, "Figure2D_Top50_DEG_heatmap.pdf")
heatmap_png <- file.path(outdir, "Figure2D_Top50_DEG_heatmap.png")
top50_out <- file.path(outdir, "GSE63898_Top50_DEG_for_heatmap.csv")

# 可选缓存文件：第一次生成后保存，之后就不用再从 GEO 重建 gene-level 表达矩阵
gene_expr_rds <- file.path(outdir, "GSE63898_gene_level_expr_mat.rds")
sample_info_rds <- file.path(outdir, "GSE63898_sample_info.rds")

# ================== 1. 读取差异分析结果 ==================

cat("\n读取已完成的 DEG 结果...\n")

deg_up <- read_csv(up_file)
deg_down <- read_csv(down_file)

top_n_each <- 25

top_up <- deg_up %>%
  arrange(adj.P.Val) %>%
  slice_head(n = top_n_each) %>%
  mutate(Direction = "Up")

top_down <- deg_down %>%
  arrange(adj.P.Val) %>%
  slice_head(n = top_n_each) %>%
  mutate(Direction = "Down")

top50_deg <- bind_rows(top_up, top_down)

cat("Top up genes:", nrow(top_up), "\n")
cat("Top down genes:", nrow(top_down), "\n")

# ================== 2. 读取或构建 gene-level 表达矩阵 ==================
# 注意：这里不会重新做差异分析，只是为了拿到热图需要的表达矩阵

if (file.exists(gene_expr_rds) && file.exists(sample_info_rds)) {
  
  cat("\n检测到缓存表达矩阵，直接读取 RDS...\n")
  gene_expr_mat <- readRDS(gene_expr_rds)
  sample_info <- readRDS(sample_info_rds)
  
} else {
  
  cat("\n未检测到缓存表达矩阵，从 GSE 文件重建 gene-level 表达矩阵...\n")
  cat("注意：这里只重建表达矩阵，不重新运行 limma 差异分析。\n")
  
  gse <- getGEO(filename = gse_file)
  expr_mat <- exprs(gse)
  pdata <- pData(gse)
  fdata <- fData(gse)
  
  # ---------- 样本分组 ----------
  sample_info <- data.frame(
    sample_id = colnames(expr_mat),
    source_name = as.character(pdata$source_name_ch1),
    title = as.character(pdata$title),
    stringsAsFactors = FALSE
  )
  
  sample_info$group <- case_when(
    grepl("cirrhosis", sample_info$source_name, ignore.case = TRUE) ~ "cirrhosis",
    grepl("hepatocellular carcinoma", sample_info$source_name, ignore.case = TRUE) ~ "HCC",
    TRUE ~ NA_character_
  )
  
  sample_info <- sample_info %>%
    filter(!is.na(group))
  
  expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]
  
  cat("样本分组统计：\n")
  print(table(sample_info$group))
  
  # ---------- probe 注释 ----------
  if (!"Gene Symbol" %in% colnames(fdata)) {
    stop("平台注释中未找到 'Gene Symbol' 列，请检查 fData(gse) 的列名")
  }
  
  annot <- data.frame(
    probe_id = rownames(fdata),
    gene_symbol = as.character(fdata[["Gene Symbol"]]),
    stringsAsFactors = FALSE
  )
  
  annot <- annot %>%
    filter(!is.na(gene_symbol), gene_symbol != "") %>%
    mutate(gene_symbol = trimws(sub("///.*", "", gene_symbol))) %>%
    filter(gene_symbol != "")
  
  # ---------- probe-to-gene 汇总 ----------
  expr_df <- as.data.frame(expr_mat)
  expr_df$probe_id <- rownames(expr_df)
  
  expr_annot <- expr_df %>%
    inner_join(annot, by = "probe_id")
  
  gene_expr <- expr_annot %>%
    select(-probe_id) %>%
    group_by(gene_symbol) %>%
    summarise(across(everything(), mean), .groups = "drop")
  
  gene_expr_mat <- as.data.frame(gene_expr)
  rownames(gene_expr_mat) <- gene_expr_mat$gene_symbol
  gene_expr_mat$gene_symbol <- NULL
  gene_expr_mat <- as.matrix(gene_expr_mat)
  
  gene_expr_mat <- gene_expr_mat[, sample_info$sample_id, drop = FALSE]
  
  cat("gene-level 表达矩阵维度：", dim(gene_expr_mat), "\n")
  
  saveRDS(gene_expr_mat, gene_expr_rds)
  saveRDS(sample_info, sample_info_rds)
  
  cat("已保存缓存表达矩阵：", gene_expr_rds, "\n")
  cat("已保存样本信息：", sample_info_rds, "\n")
}

# ================== 3. 提取 Top50 DEG 表达矩阵 ==================

top50_genes <- intersect(top50_deg$gene_symbol, rownames(gene_expr_mat))

cat("\n可用于热图的 Top DEG 数量：", length(top50_genes), "\n")

if (length(top50_genes) < 40) {
  warning("可用于热图的 Top DEG 少于 40 个，请检查 gene_symbol 是否与表达矩阵行名一致。")
}

# 按样本分组排序：cirrhosis 在前，HCC 在后
sample_order <- sample_info %>%
  mutate(group = factor(group, levels = c("cirrhosis", "HCC"))) %>%
  arrange(group) %>%
  pull(sample_id)

heat_expr <- gene_expr_mat[top50_genes, sample_order, drop = FALSE]

# ================== 4. gene-wise z-score 标准化 ==================

heat_expr_z <- t(scale(t(heat_expr)))
heat_expr_z[is.na(heat_expr_z)] <- 0

# 限制极端值
heat_expr_z[heat_expr_z > 2] <- 2
heat_expr_z[heat_expr_z < -2] <- -2

# ================== 5. 基因按方向排序 ==================

gene_direction <- top50_deg %>%
  select(gene_symbol, Direction) %>%
  distinct()

direction_vec <- gene_direction$Direction[
  match(rownames(heat_expr_z), gene_direction$gene_symbol)
]

# 先 Down 后 Up，便于和图中表达模式对应
gene_order <- order(factor(direction_vec, levels = c("Down", "Up")))

heat_expr_z <- heat_expr_z[gene_order, , drop = FALSE]
direction_vec <- direction_vec[gene_order]

# ================== 6. 样本注释 ==================

annotation_col <- data.frame(
  Group = sample_info$group[match(sample_order, sample_info$sample_id)]
)

rownames(annotation_col) <- sample_order

annotation_col$Group <- factor(
  annotation_col$Group,
  levels = c("cirrhosis", "HCC")
)

# ================== 7. 注释颜色 ==================

ann_colors <- list(
  Group = c(
    "cirrhosis" = "#4DBBD5",
    "HCC" = "#E64B35"
  )
)

heat_colors <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)

# ================== 8. 输出文件 ==================

heatmap_pdf <- file.path(outdir, "Figure2D_Top50_DEG_heatmap_ordered.pdf")
heatmap_png <- file.path(outdir, "Figure2D_Top50_DEG_heatmap_ordered.png")

# ================== 9. 绘制 PDF ==================

pdf(heatmap_pdf, width = 9, height = 8)

pheatmap(
  heat_expr_z,
  color = heat_colors,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  border_color = NA,
  main = "Top 50 DEGs",
  gaps_row = 25,
  gaps_col = sum(annotation_col$Group == "cirrhosis")
)

dev.off()

# ================== 10. 绘制 PNG ==================

png(
  filename = heatmap_png,
  width = 3000,
  height = 2600,
  res = 300,
  type = "cairo"
)

pheatmap(
  heat_expr_z,
  color = heat_colors,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 7,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "none",
  border_color = NA,
  main = "Top 50 DEGs",
  gaps_row = 25,
  gaps_col = sum(annotation_col$Group == "cirrhosis")
)

dev.off()

cat("\n文章版 Top50 DEG heatmap 完成！\n")
cat("PDF:", heatmap_pdf, "\n")
cat("PNG:", heatmap_png, "\n")