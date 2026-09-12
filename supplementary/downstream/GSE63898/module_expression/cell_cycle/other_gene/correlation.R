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
# 0. 路径设置
# =========================================================

IN_CSV <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/module_score_coremitosis_module11/CoreMitosis_Module11_module_score_per_sample_wide.csv"

OUT_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/module_score_coremitosis_module11/correlation_big"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PDF_OUT <- file.path(OUT_DIR, "Figure4e_CoreMitosis_vs_CheckpointBrake_correlation.pdf")
PNG_OUT <- file.path(OUT_DIR, "Figure4e_CoreMitosis_vs_CheckpointBrake_correlation.png")
STATS_OUT <- file.path(OUT_DIR, "Figure4e_CoreMitosis_vs_CheckpointBrake_correlation_stats.csv")

PDF_FACET_OUT <- file.path(OUT_DIR, "Figure4e_CoreMitosis_vs_CheckpointBrake_correlation_facet.pdf")
PNG_FACET_OUT <- file.path(OUT_DIR, "Figure4e_CoreMitosis_vs_CheckpointBrake_correlation_facet.png")

# =========================================================
# 1. 工具函数
# =========================================================

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-300) return("<1e-300")
  x <- formatC(p, format = "e", digits = 3)
  x <- gsub("e\\+0", "e", x)
  x <- gsub("e\\+", "e", x)
  x <- gsub("e-0", "e-", x)
  return(x)
}

safe_spearman <- function(df, xcol, ycol) {
  if (nrow(df) < 3) {
    return(list(rho = NA, p = NA))
  }

  test_res <- suppressWarnings(
    cor.test(df[[xcol]], df[[ycol]], method = "spearman", exact = FALSE)
  )

  list(
    rho = unname(test_res$estimate),
    p = test_res$p.value
  )
}

# =========================================================
# 2. 读取数据
# =========================================================

cat("读取 module score 宽表...\n")
df <- read_csv(IN_CSV)

cat("数据维度：", dim(df), "\n")
print(colnames(df))

if (!"group_label" %in% colnames(df)) {
  if ("group" %in% colnames(df)) {
    df$group_label <- ifelse(df$group == "cirrhosis", "Cirrhosis", "HCC")
  } else {
    stop("输入文件中未找到 group_label 或 group 列。")
  }
}

df$group_label <- factor(df$group_label, levels = c("Cirrhosis", "HCC"))

required_cols <- c("CoreMitosis", "Checkpoint_brake", "group_label")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("缺少必要列：", paste(missing_cols, collapse = ", "))
}

plot_df <- df %>%
  filter(!is.na(CoreMitosis), !is.na(Checkpoint_brake), !is.na(group_label))

cat("用于作图的数据维度：", dim(plot_df), "\n")
cat("分组统计：\n")
print(table(plot_df$group_label))

# =========================================================
# 3. 计算相关性
# =========================================================

cat("\n计算 Spearman 相关性...\n")

all_res <- safe_spearman(plot_df, "CoreMitosis", "Checkpoint_brake")
cir_res <- safe_spearman(filter(plot_df, group_label == "Cirrhosis"), "CoreMitosis", "Checkpoint_brake")
hcc_res <- safe_spearman(filter(plot_df, group_label == "HCC"), "CoreMitosis", "Checkpoint_brake")

stats_df <- bind_rows(
  data.frame(
    Group = "All",
    N = nrow(plot_df),
    Spearman_rho = all_res$rho,
    P_value = all_res$p,
    P_label = format_p(all_res$p),
    stringsAsFactors = FALSE
  ),
  data.frame(
    Group = "Cirrhosis",
    N = sum(plot_df$group_label == "Cirrhosis"),
    Spearman_rho = cir_res$rho,
    P_value = cir_res$p,
    P_label = format_p(cir_res$p),
    stringsAsFactors = FALSE
  ),
  data.frame(
    Group = "HCC",
    N = sum(plot_df$group_label == "HCC"),
    Spearman_rho = hcc_res$rho,
    P_value = hcc_res$p,
    P_label = format_p(hcc_res$p),
    stringsAsFactors = FALSE
  )
)

write_csv(stats_df, STATS_OUT)

cat("\n相关性结果：\n")
print(stats_df)

# =========================================================
# 4. 主图：全部样本散点图
# =========================================================

group_colors <- c(
  "Cirrhosis" = "#66C2E0",
  "HCC" = "#F26B5B"
)

x_min <- min(plot_df$CoreMitosis, na.rm = TRUE)
x_max <- max(plot_df$CoreMitosis, na.rm = TRUE)
y_min <- min(plot_df$Checkpoint_brake, na.rm = TRUE)
y_max <- max(plot_df$Checkpoint_brake, na.rm = TRUE)

x_range <- x_max - x_min
y_range <- y_max - y_min
if (x_range == 0) x_range <- 1
if (y_range == 0) y_range <- 1

anno_x <- x_min + 0.05 * x_range
anno_y <- y_max - 0.05 * y_range

anno_text <- paste0(
  "Overall Spearman \u03c1 = ", sprintf("%.3f", all_res$rho),
  "\nP = ", format_p(all_res$p)
)

p_main <- ggplot(plot_df, aes(x = CoreMitosis, y = Checkpoint_brake, color = group_label)) +
  geom_point(size = 2.4, alpha = 0.58) +
  geom_smooth(
    aes(group = 1),
    method = "lm",
    se = FALSE,
    color = "black",
    linewidth = 0.9
  ) +
  # annotate(
  #   "text",
  #   x = anno_x,
  #   y = anno_y,
  #   label = anno_text,
  #   hjust = 0,
  #   vjust = 1,
  #   size = 8,
  #   fontface = "bold"
  # ) +
  scale_color_manual(values = group_colors, name = NULL) +
  labs(
    title = "Correlation between CoreMitosis and checkpoint-brake module scores",
    x = "CoreMitosis module score",
    y = "Checkpoint-brake module score"
  ) +
  theme_classic(base_size = 16) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.title = element_text(face = "bold", size = 16),
    axis.text = element_text(size = 13),
    legend.position = "top",
    legend.text = element_text(size = 13),
    plot.margin = margin(8, 12, 8, 8)
  )

pdf(PDF_OUT, width = 7.2, height = 6.0, useDingbats = FALSE)
print(p_main)
dev.off()

png(
  filename = PNG_OUT,
  width = 7.2,
  height = 6.0,
  units = "in",
  res = 300,
  type = "cairo"
)
print(p_main)
dev.off()

# =========================================================
# 5. 可选补充图：分组分面散点图
# =========================================================

facet_stats <- stats_df %>%
  filter(Group %in% c("Cirrhosis", "HCC")) %>%
  mutate(
    group_label = factor(Group, levels = c("Cirrhosis", "HCC")),
    label = paste0("Spearman \u03c1 = ", sprintf("%.3f", Spearman_rho), "\nP = ", P_label)
  )

facet_anno <- plot_df %>%
  group_by(group_label) %>%
  summarise(
    x = min(CoreMitosis, na.rm = TRUE) + 0.05 * (max(CoreMitosis, na.rm = TRUE) - min(CoreMitosis, na.rm = TRUE)),
    y = max(Checkpoint_brake, na.rm = TRUE) - 0.05 * (max(Checkpoint_brake, na.rm = TRUE) - min(Checkpoint_brake, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  left_join(facet_stats %>% select(group_label, label), by = "group_label")

p_facet <- ggplot(plot_df, aes(x = CoreMitosis, y = Checkpoint_brake, color = group_label)) +
  geom_point(size = 2.2, alpha = 0.60) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.85) +
  facet_wrap(~ group_label, nrow = 1) +
  geom_text(
    data = facet_anno,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 4.6,
    fontface = "bold"
  ) +
  scale_color_manual(values = group_colors, guide = "none") +
  labs(
    title = "Within-group correlation between CoreMitosis and checkpoint-brake module scores",
    x = "CoreMitosis module score",
    y = "Checkpoint-brake module score"
  ) +
  theme_classic(base_size = 15) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 17),
    axis.title = element_text(face = "bold", size = 15),
    axis.text = element_text(size = 12),
    strip.text = element_text(face = "bold", size = 14)
  )

pdf(PDF_FACET_OUT, width = 10.0, height = 5.2, useDingbats = FALSE)
print(p_facet)
dev.off()

png(
  filename = PNG_FACET_OUT,
  width = 10.0,
  height = 5.2,
  units = "in",
  res = 300,
  type = "cairo"
)
print(p_facet)
dev.off()

cat("\n完成！\n")
cat("主图 PDF: ", PDF_OUT, "\n")
cat("主图 PNG: ", PNG_OUT, "\n")
cat("分面图 PDF: ", PDF_FACET_OUT, "\n")
cat("分面图 PNG: ", PNG_FACET_OUT, "\n")
cat("统计结果: ", STATS_OUT, "\n")