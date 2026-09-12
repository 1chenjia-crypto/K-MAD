## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
})

# ============================================================
# 0. 路径设置
# ============================================================

enrich_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/module11_checkpoint_brake_enrichment"
outdir <- file.path(enrich_dir, "plot_checkpoint_brake_kong_final_big")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

input_csv <- file.path(enrich_dir, "KMAD_Module11_enrichment_selected_for_plot.csv")

png_out <- file.path(outdir, "Checkpoint_brake_enrichment_barplot.png")
pdf_out <- file.path(outdir, "Checkpoint_brake_enrichment_barplot.pdf")
csv_out <- file.path(outdir, "Checkpoint_brake_representative_terms_used.csv")

# ============================================================
# 1. 数据库顺序
# ============================================================

db_order <- c("Hallmark", "Reactome", "GO BP", "KEGG")

# ============================================================
# 2. checkpoint-brake 代表性 terms
# ============================================================

selected_df <- data.frame(
  Database = c(
    "Hallmark", "Hallmark", "Hallmark",
    "Reactome", "Reactome", "Reactome",
    "GO BP", "GO BP", "GO BP",
    "KEGG", "KEGG"
  ),
  Description = c(
    "Apoptosis",
    "TNF-alpha Signaling via NF-kB",
    "TGF-beta Signaling",

    "Cyclin D Associated Events In G1",
    "Mitotic G1 Phase And G1/S Transition",
    "Cell Cycle",

    "Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Negative Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Regulation Of Cell Cycle",

    "Cell cycle",
    "p53 signaling pathway"
  ),
  stringsAsFactors = FALSE
)

# ============================================================
# 3. 配色：和 CoreChemo / CoreMitosis 保持一致
# ============================================================

db_colors <- c(
  "Hallmark" = "#EABFBB",
  "Reactome" = "#F5D18B",
  "GO BP"    = "#91AD5A",
  "KEGG"     = "#93BED9"
)

# ============================================================
# 4. 数据库名称标准化
# ============================================================

normalize_db <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)

  x[x %in% c("GO", "GO_BP", "GO BP", "GO Biological Process")] <- "GO BP"
  x[x %in% c("KEGG")] <- "KEGG"
  x[x %in% c("Reactome")] <- "Reactome"
  x[x %in% c("Hallmark", "HALLMARK", "MSigDB_Hallmark")] <- "Hallmark"

  return(x)
}

# ============================================================
# 5. term 清洗函数
# ============================================================

clean_term <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)

  # 去掉 GO ID，例如 "(GO:0000079)"
  x <- gsub("\\s*\\(GO:[0-9]+\\)", "", x)

  # 去掉 Reactome ID，例如 "R-HSA-453279"
  x <- gsub("\\s*R-HSA-[0-9]+", "", x)

  # 去掉 Hallmark 前缀
  x <- gsub("^HALLMARK_", "", x)

  # 下划线换空格
  x <- gsub("_", " ", x)

  # 常见格式统一
  x <- gsub("Tnfa", "TNF-alpha", x, ignore.case = TRUE)
  x <- gsub("Nfkb", "NF-kB", x, ignore.case = TRUE)
  x <- gsub("Tgfb", "TGF-beta", x, ignore.case = TRUE)
  x <- gsub("P53", "p53", x, ignore.case = TRUE)
  x <- gsub("p53 Signaling Pathway", "p53 signaling pathway", x, ignore.case = FALSE)
  x <- gsub("G1 S", "G1/S", x, ignore.case = TRUE)
  x <- gsub("Dna", "DNA", x, ignore.case = TRUE)
  x <- gsub("Rna", "RNA", x, ignore.case = TRUE)
  x <- gsub("Cdk", "CDK", x, ignore.case = TRUE)
  x <- gsub("Sasp", "SASP", x, ignore.case = TRUE)

  x <- gsub("\\s+", " ", x)
  x <- str_trim(x)

  return(x)
}

# ============================================================
# 6. 读取并筛选 enrichment 结果
# ============================================================

if (!file.exists(input_csv)) {
  stop("Input file not found: ", input_csv)
}

df <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE)

# ----------------------------
# 兼容列名
# ----------------------------

if ("Term" %in% colnames(df)) {
  df$Description <- df$Term
} else if (!"Description" %in% colnames(df)) {
  stop("No Term/Description column found.")
}

if ("Adjusted_P_value" %in% colnames(df)) {
  df$p.adjust <- df$Adjusted_P_value
} else if ("Adjusted P-value" %in% colnames(df)) {
  df$p.adjust <- df[["Adjusted P-value"]]
} else if ("p.adjust" %in% colnames(df)) {
  df$p.adjust <- df$p.adjust
} else {
  stop("No adjusted p-value column found.")
}

if ("Category" %in% colnames(df)) {
  df$Database <- df$Category
} else if ("Database" %in% colnames(df)) {
  df$Database <- df$Database
} else if ("Gene_Set_DB" %in% colnames(df)) {
  df$Database <- df$Gene_Set_DB
} else {
  stop("No Category/Database column found.")
}

# ----------------------------
# 清洗
# ----------------------------

df <- df %>%
  mutate(
    Database = normalize_db(Database),
    Description = clean_term(Description),
    p.adjust = as.numeric(p.adjust),
    p.adjust = ifelse(is.na(p.adjust), NA, p.adjust),
    p.adjust = ifelse(p.adjust <= 0, 1e-300, p.adjust),
    log_padj = -log10(p.adjust)
  ) %>%
  filter(!is.na(p.adjust)) %>%
  filter(p.adjust < 0.05) %>%
  filter(Database %in% db_order)

# ============================================================
# 7. 只保留 checkpoint-brake 代表性 terms
# ============================================================

plot_df <- df %>%
  inner_join(selected_df, by = c("Database", "Description")) %>%
  group_by(Database, Description) %>%
  slice_min(order_by = p.adjust, n = 1, with_ties = FALSE) %>%
  ungroup()

# 检查有没有没匹配到的 term
expected_keys <- paste0(selected_df$Database, "::", selected_df$Description)
found_keys <- paste0(plot_df$Database, "::", plot_df$Description)
missing_keys <- setdiff(expected_keys, found_keys)

if (length(missing_keys) > 0) {
  cat("\n[Warning] These representative terms were not found after cleaning/filtering:\n")
  print(missing_keys)
}

if (nrow(plot_df) == 0) {
  stop("No selected representative terms found. Please check input CSV or selected_df.")
}

# ============================================================
# 8. 关键排序逻辑
#    先数据库顺序：Hallmark -> Reactome -> GO BP -> KEGG
#    每个数据库内部：按显著性从大到小，即 log_padj 从大到小
# ============================================================

plot_df <- plot_df %>%
  mutate(Database = factor(Database, levels = db_order)) %>%
  arrange(Database, desc(log_padj)) %>%
  mutate(
    row_id = row_number(),
    plot_id = paste0("ID_", row_id)
  )

# ============================================================
# 9. term 换行
# ============================================================

plot_df <- plot_df %>%
  mutate(
    Description_wrapped = str_wrap(Description, width = 80),

    # Description_wrapped = ifelse(
    #   Description == "TNF-alpha Signaling via NF-kB",
    #   str_wrap(Description, width = 14),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   Description == "TGF-beta Signaling",
    #   str_wrap(Description, width = 14),
    #   Description_wrapped
    # ),


    # Description_wrapped = ifelse(
    #   Description == "Regulation Of Cyclin-Dependent Protein Kinase Activity",
    #   str_wrap(Description, width = 24),
    #   Description_wrapped
    # ),

    Description_wrapped = ifelse(
      Description == "Negative Regulation Of Cyclin-Dependent Protein Kinase Activity",
      str_wrap(Description, width = 30),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      Description == "Regulation Of Cell Cycle",
      str_wrap(Description, width = 24),
      Description_wrapped
    )
  )

# ============================================================
# 10. 最关键：coord_flip 后要反转 factor levels
#     这样图上从上到下才是：
#     Hallmark -> Reactome -> GO BP -> KEGG
# ============================================================

plot_df$plot_id <- factor(
  plot_df$plot_id,
  levels = rev(plot_df$plot_id)
)

# ============================================================
# 11. 长 term 字体缩小
# ============================================================



# ============================================================
# 12. 作图：保持 CoreChemo 风格
# ============================================================

x_max <- max(plot_df$log_padj) * 1.28

p <- ggplot(plot_df, aes(x = plot_id, y = log_padj, fill = Database)) +
  geom_col(width = 0.72, alpha = 0.82, show.legend = TRUE) +

# 统一的 term 标签
  geom_text(
    aes(
      x = plot_id,
      y = pmax(log_padj * 0.43, 0.35),
      label = Description_wrapped
    ),
    size = 3.5,
    color = "black",
    fontface = "italic",
    lineheight = 0.90
  ) +

  # 右侧 p 值标签
  geom_text(
    aes(
      y = log_padj + max(plot_df$log_padj) * 0.04,
      label = sprintf("p=%.3e", p.adjust)
    ),
    size = 9,
    color = "#B22222",
    fontface = "italic",
    hjust = 0
  ) +

  scale_fill_manual(
    values = db_colors,
    breaks = db_order,
    drop = FALSE
  ) +

  scale_y_continuous(
    limits = c(0, x_max),
    expand = expansion(mult = c(0, 0))
  ) +

  coord_flip(clip = "off") +

  labs(
    title = "Functional enrichment significance",
    subtitle = "Checkpoint-brake module",
    x = NULL,
    y = "-log10(p.adjust)",
    fill = NULL
  ) +

  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(
      size = 22,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 8)
    ),

    plot.subtitle = element_text(
      size = 16,
      color = "grey45",
      hjust = 0.5,
      margin = margin(b = 16)
    ),

    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 30, color = "grey25"),

    panel.grid.major.x = element_line(color = "grey80", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    legend.position = "none",          # 关键修改：隐藏图例

    # legend.position = c(1.0, 0.10),
    # legend.justification = c(1, 0),
    # legend.text = element_text(size = 13),
    # legend.background = element_blank(),
    # legend.key = element_blank(),

    plot.margin = margin(20, 40, 20, 20)
  ) +

  guides(
    fill = guide_legend(
      override.aes = list(alpha = 0.82),
      reverse = FALSE
    )
  )

# ============================================================
# 13. 输出
# ============================================================

write.csv(plot_df, csv_out, row.names = FALSE, quote = FALSE)

ggsave(png_out, plot = p, width = 11.5, height = 8.6, dpi = 300, bg = "white")
ggsave(pdf_out, plot = p, width = 11.5, height = 8.6, bg = "white")

cat("Done!\n")
cat("Output directory:\n", outdir, "\n")
cat("PNG:\n", png_out, "\n")
cat("PDF:\n", pdf_out, "\n")
cat("CSV:\n", csv_out, "\n")