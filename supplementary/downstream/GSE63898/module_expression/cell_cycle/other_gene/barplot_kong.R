## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript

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
outdir <- file.path(enrich_dir, "plot_checkpoint_brake_kong")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 如果你现在已经有这个总表，就直接读它
input_csv <- file.path(enrich_dir, "KMAD_Module11_enrichment_selected_for_plot.csv")

# 输出文件
png_out <- file.path(outdir, "Checkpoint_brake_enrichment_barplot.png")
pdf_out <- file.path(outdir, "Checkpoint_brake_enrichment_barplot.pdf")
csv_out <- file.path(outdir, "Checkpoint_brake_fourDB_top5_combined.csv")

# ============================================================
# 1. 数据库显示顺序
# ============================================================

db_order <- c("Hallmark", "Reactome", "GO BP", "KEGG")

# ============================================================
# 2. 配色（与今天统一风格保持一致）
# ============================================================

db_colors <- c(
  "Hallmark" = "#EABFBB",
  "Reactome" = "#F5D18B",
  "GO BP"    = "#91AD5A",
  "KEGG"     = "#93BED9"
)

# ============================================================
# 3. term 清洗函数
# ============================================================

clean_term <- function(x) {
  x <- str_trim(as.character(x))

  # 去掉 GO ID，例如 "(GO:0000079)"
  x <- gsub("\\s*\\(GO:[0-9]+\\)", "", x)

  # 去掉 Reactome ID，例如 "R-HSA-453279"
  x <- gsub("\\s*R-HSA-[0-9]+", "", x)

  # 去掉 Hallmark 前缀
  x <- gsub("^HALLMARK_", "", x)

  # 下划线换空格
  x <- gsub("_", " ", x)

  # 常见格式美化
  x <- gsub("Tnfa", "TNF-alpha", x, ignore.case = TRUE)
  x <- gsub("Nfkb", "NF-kB", x, ignore.case = TRUE)
  x <- gsub("Tgfb", "TGF-beta", x, ignore.case = TRUE)
  x <- gsub("P53", "p53", x, ignore.case = TRUE)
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
# 4. 数据库名称标准化
# ============================================================

normalize_db <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)

  x[x %in% c("GO", "GO_BP", "GO BP", "GO Biological Process")] <- "GO BP"
  x[x %in% c("KEGG")] <- "KEGG"
  x[x %in% c("Reactome")] <- "Reactome"
  x[x %in% c("Hallmark", "MSigDB_Hallmark", "HALLMARK")] <- "Hallmark"

  return(x)
}

# ============================================================
# 5. 读取总表，并按数据库取 top5
# ============================================================

read_checkpoint_enrich <- function(infile, top_n = 5) {
  if (!file.exists(infile)) {
    stop("File not found: ", infile)
  }

  df <- read.csv(infile, check.names = FALSE)

  # ----------------------------
  # 兼容列名
  # ----------------------------
  if ("Term" %in% colnames(df)) {
    df$Description <- df$Term
  } else if ("Description" %in% colnames(df)) {
    df$Description <- df$Description
  } else {
    stop("No Term/Description column found in: ", infile)
  }

  if ("Adjusted_P_value" %in% colnames(df)) {
    df$p.adjust <- df$Adjusted_P_value
  } else if ("Adjusted P-value" %in% colnames(df)) {
    df$p.adjust <- df[["Adjusted P-value"]]
  } else if ("p.adjust" %in% colnames(df)) {
    df$p.adjust <- df$p.adjust
  } else {
    stop("No adjusted p-value column found in: ", infile)
  }

  if ("Category" %in% colnames(df)) {
    df$Database <- df$Category
  } else if ("Database" %in% colnames(df)) {
    df$Database <- df$Database
  } else if ("Gene_Set_DB" %in% colnames(df)) {
    df$Database <- df$Gene_Set_DB
  } else {
    stop("No Category/Database column found in: ", infile)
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

  # ----------------------------
  # 每个数据库取 top5
  # ----------------------------
  df <- df %>%
    group_by(Database) %>%
    arrange(desc(log_padj), .by_group = TRUE) %>%
    slice_head(n = top_n) %>%
    ungroup()

  df$Database <- factor(df$Database, levels = db_order)

  df <- df %>%
    arrange(Database, desc(log_padj)) %>%
    mutate(
      # 全局尽量不换行，保持和你现在统一风格
      Description_wrapped = str_wrap(Description, width = 80),

      # 针对特别长的几个 term 单独控制换行
      Description_wrapped = ifelse(
        grepl("^Negative Regulation Of Cyclin-Dependent Protein Kinase Activity$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 26),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("^Regulation Of Cyclin-Dependent Protein Kinase Activity$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 28),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("^Senescence-Associated Secretory Phenotype \\(SASP\\)$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 28),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("^Aberrant Regulation Of Mitotic G1/S Transition In Cancer Due To RB1 Defects$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 26),
        Description_wrapped
        ),

      Description_wrapped = ifelse(
        grepl("^Aberrant Regulation Of Mitotic Cell Cycle Due To RB1 Defects$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 26),
        Description_wrapped
        ),

      Description_wrapped = ifelse(
        grepl("^TNF-alpha Signaling via NF-kB$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 16),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("^TGF-beta Signaling$", Description, ignore.case = TRUE),
        str_wrap(Description, width = 14),
        Description_wrapped
      ),

      row_id = row_number(),
      plot_id = paste0("ID_", row_id)
    )

  # 为了 coord_flip 后按当前顺序从上到下展示
  df$plot_id <- factor(df$plot_id, levels = rev(df$plot_id))

  return(df)
}

# ============================================================
# 6. 绘图函数
# ============================================================

plot_combined_bar <- function(df, title_text, subtitle_text, png_file, pdf_file) {

  y_max <- max(df$log_padj) * 1.28

  # 这些 term 单独缩小字体
    small_font_terms <- c(
    "Negative Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Regulation Of Cyclin-Dependent Protein Kinase Activity",
    "Senescence-Associated Secretory Phenotype (SASP)",
    "Aberrant Regulation Of Mitotic G1/S Transition In Cancer Due To RB1 Defects",
    "Aberrant Regulation Of Mitotic Cell Cycle Due To RB1 Defects",
    "TNF-alpha Signaling via NF-kB",
    "TGF-beta Signaling"
    )

  p <- ggplot(df, aes(x = plot_id, y = log_padj, fill = Database)) +
    geom_col(width = 0.72, alpha = 0.82, show.legend = TRUE) +

    # 普通 term
    geom_text(
      data = df %>% filter(!(Description %in% small_font_terms)),
      aes(
        x = plot_id,
        y = pmax(log_padj * 0.43, 0.35),
        label = Description_wrapped
      ),
      size = 3.0,
      color = "black",
      fontface = "italic",
      lineheight = 0.90
    ) +

    # 特殊长 term：单独缩小字体
    geom_text(
      data = df %>% filter(Description %in% small_font_terms),
      aes(
        x = plot_id,
        y = pmax(log_padj * 0.46, 0.38),
        label = Description_wrapped
      ),
      size = 2.4,
      color = "black",
      fontface = "italic",
      lineheight = 0.82
    ) +

    # 右侧 p 值标签
    geom_text(
      aes(
        y = log_padj + max(df$log_padj) * 0.04,
        label = sprintf("p=%.3e", p.adjust)
      ),
      size = 3.0,
      color = "#B22222",
      fontface = "italic",
      hjust = 0
    ) +

    scale_fill_manual(values = db_colors, drop = FALSE) +
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0))
    ) +
    coord_flip(clip = "off") +

    labs(
      title = title_text,
      subtitle = subtitle_text,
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
    axis.text.x = element_text(size = 12, color = "grey25"),

    legend.position = c(1.0, 0.10),
    legend.justification = c(1, 0),
    legend.text = element_text(size = 13),
    legend.background = element_blank(),
    legend.key = element_blank(),

    panel.grid.major.x = element_line(color = "grey80", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(20, 40, 20, 20)
    ) +

    guides(
      fill = guide_legend(
        override.aes = list(alpha = 0.82),
        reverse = FALSE
      )
    )

  ggsave(png_file, plot = p, width = 11.5, height = 8.6, dpi = 300, bg = "white")
  ggsave(pdf_file, plot = p, width = 11.5, height = 8.6, bg = "white")

  return(p)
}

# ============================================================
# 7. 主流程
# ============================================================

checkpoint_df <- read_checkpoint_enrich(input_csv, top_n = 5)

write.csv(checkpoint_df, csv_out, row.names = FALSE)

plot_combined_bar(
  checkpoint_df,
  title_text = "Functional enrichment significance",
  subtitle_text = "Checkpoint-brake module",
  png_file = png_out,
  pdf_file = pdf_out
)

cat("Done!\n")
cat("Output directory:\n", outdir, "\n")
cat("PNG:\n", png_out, "\n")
cat("PDF:\n", pdf_out, "\n")
cat("CSV:\n", csv_out, "\n")