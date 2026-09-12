## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript

# 解决无图形界面下的绘图问题
options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(stringr)
  library(forcats)
  library(patchwork)
})

# =========================================================
# 1. Input / Output paths
# =========================================================
input_file <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/heatmap/heat_cell_cycle_clean.csv"
out_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/heatmap/barplots_by_method"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 每个方法、每个数据库最多取多少个term
top_n_per_category <- 10

# 数据库显示顺序
category_order <- c("GO", "KEGG", "Reactome", "Hallmark")

# =========================================================
# 2. Read data
# =========================================================
df <- suppressMessages(read_csv(input_file))

# =========================================================
# 3. Preprocessing
# =========================================================
required_cols <- c("Method", "Category", "Term", "adjP")
missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop("Input file is missing required columns: ",
       paste(missing_cols, collapse = ", "))
}

df <- df %>%
  mutate(
    Method = as.character(Method),
    Category = as.character(Category),
    Term = as.character(Term),
    adjP = as.numeric(adjP)
  ) %>%
  filter(!is.na(adjP), adjP > 0)

df$Method <- factor(df$Method, levels = c("K-MAD", "topology-Leiden", "MCODE"))
df$Category <- factor(df$Category, levels = category_order)

df <- df %>%
  mutate(neglog10_adjP = -log10(adjP))

# =========================================================
# 4. 每个方法、每个数据库分别取前N个term
# =========================================================
topn_df <- df %>%
  group_by(Method, Category) %>%
  arrange(adjP, .by_group = TRUE) %>%
  slice_head(n = top_n_per_category) %>%
  ungroup()

write_csv(topn_df, file.path(out_dir, "cell_cycle_top_terms_per_method_per_category.csv"))

# =========================================================
# 5. 颜色
# =========================================================
cat_colors <- c(
  "GO" = "#66c2a5",
  "KEGG" = "#8da0cb",
  "Reactome" = "#fc8d62",
  "Hallmark" = "#e78ac3"
)

# =========================================================
# 6. 术语简单美化（可按需继续补充）
# =========================================================
beautify_term <- function(x) {
  x <- gsub("Cellcycle", "Cell cycle", x)
  x <- gsub("CheckpointSignaling", "Checkpoint Signaling", x)
  x <- gsub("SpindleAssembly", "Spindle Assembly", x)
  x <- gsub("MitoticCellCycle", "Mitotic Cell Cycle", x)
  x <- gsub("MitoticSpindle", "Mitotic Spindle", x)
  x <- gsub("MitoticNuclearDivision", "Mitotic Nuclear Division", x)
  x <- gsub("CellCycle", "Cell Cycle", x)
  x <- gsub("E2FTargets", "E2F Targets", x)
  x <- gsub("G2-MCheckpoint", "G2-M Checkpoint", x)
  x <- gsub("mTORC1Signaling", "mTORC1 Signaling", x)
  x <- gsub("EstrogenResponseLate", "Estrogen Response Late", x)
  x <- gsub("IL-2/STAT5Signaling", "IL-2/STAT5 Signaling", x)
  x <- gsub("Humanimmunodeficiencyvirus1infection", "Human immunodeficiency virus 1 infection", x)
  x <- gsub("Pyrimidinemetabolism", "Pyrimidine metabolism", x)
  x <- gsub("Drugmetabolism", "Drug metabolism", x)
  x <- gsub("FoxOsignalingpathway", "FoxO signaling pathway", x)
  x <- gsub("p53signalingpathway", "p53 signaling pathway", x)
  x <- gsub("Oocytemeiosis", "Oocyte meiosis", x)
  x <- gsub("Progesterone-mediatedoocytematuration", "Progesterone-mediated oocyte maturation", x)
  x <- gsub("Spermatogenesis", "Spermatogenesis", x)
  x <- gsub("Glycolysis", "Glycolysis", x)
  x
}

# =========================================================
# 7. 绘图函数：按数据库分块显示
# =========================================================
plot_one_method <- function(data_sub, method_name) {

  data_sub <- data_sub %>%
    mutate(
      Term = beautify_term(Term),
      Category = factor(Category, levels = category_order)
    ) %>%
    group_by(Category) %>%
    arrange(adjP, .by_group = TRUE) %>%
    ungroup() %>%
    arrange(Category, adjP) %>%
    mutate(
      Term_wrapped = Term,
      Term_wrapped = factor(Term_wrapped, levels = rev(unique(Term_wrapped)))
    )

  p <- ggplot(data_sub, aes(x = neglog10_adjP, y = Term_wrapped, fill = Category)) +
    geom_col(width = 0.75, color = "black", linewidth = 0.25) +
    scale_fill_manual(values = cat_colors, drop = FALSE) +
    labs(
      title = method_name,
      x = expression(-log[10](adjP)),
      y = NULL,
      fill = NULL
    ) +
    theme_bw(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      axis.text.y = element_text(size = 5.8),
      axis.text.x = element_text(size = 11),
      axis.title.x = element_text(size = 13, face = "bold"),
      legend.position = "right",
      legend.text = element_text(size = 11),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 40)
    )

  return(p)
}

# =========================================================
# 8. 分别保存三张图
# =========================================================
methods <- levels(df$Method)
plot_list <- list()

for (m in methods) {
  sub_df <- topn_df %>% filter(Method == m)
  if (nrow(sub_df) == 0) next

  p <- plot_one_method(sub_df, m)
  plot_list[[m]] <- p

  m_safe <- gsub("[^A-Za-z0-9]+", "_", m)

  ggsave(
    filename = file.path(out_dir, paste0(m_safe, "_enrichment_barplot_grouped.png")),
    plot = p, width = 12, height = 8, dpi = 400,
    type = "cairo"
  )

  ggsave(
    filename = file.path(out_dir, paste0(m_safe, "_enrichment_barplot_grouped.pdf")),
    plot = p, width = 10, height = 8,
    device = cairo_pdf
  )
}

# =========================================================
# 9. 拼图保存
# =========================================================
if (length(plot_list) == 3) {
  combined_plot <- (plot_list[["K-MAD"]] / plot_list[["topology-Leiden"]] / plot_list[["MCODE"]]) +
    plot_annotation(
      title = "Enrichment profiles of cell-cycle modules across three methods",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 18)
      )
    )

  ggsave(
    filename = file.path(out_dir, "combined_enrichment_barplots_grouped.png"),
    plot = combined_plot, width = 12, height = 18, dpi = 400,
    type = "cairo"
  )

  ggsave(
    filename = file.path(out_dir, "combined_enrichment_barplots_grouped.pdf"),
    plot = combined_plot, width = 12, height = 18,
    device = cairo_pdf
  )
}

# =========================================================
# 10. 完成提示
# =========================================================
cat("Done!\n")
cat("Input file: ", input_file, "\n")
cat("Output directory: ", out_dir, "\n")
cat("top_n_per_category = ", top_n_per_category, "\n")
cat("Bars are now grouped by Category order: ",
    paste(category_order, collapse = " -> "), "\n")