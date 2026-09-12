## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript

options(bitmapType = "cairo")

library(ggplot2)
library(dplyr)
library(stringr)

# ============================================================
# 0. 路径设置
# ============================================================

# 这里改成你的 PPI-Leiden ECM 富集结果目录
ppi_leiden_enrich_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/ECM/enrichment_top10_per_database_barplot/PPI_Leiden_ECM"

outdir <- file.path(ppi_leiden_enrich_dir, "plot_Figure6c_PPI_Leiden_ECM_big")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. 自动寻找四个数据库的 raw enrichment 文件
#    兼容不同命名方式：
#    PPI_Leiden_ECM_GO_raw.csv
#    PPI-Leiden_ECM_GO_raw.csv
#    *_GO_raw.csv
#    *_KEGG_raw.csv
# ============================================================

find_file <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, full.names = TRUE, ignore.case = TRUE)
  if (length(files) == 0) {
    stop("No file matched pattern: ", pattern, "\nIn directory: ", dir)
  }
  return(files[1])
}

files <- list(
  "GO BP"    = find_file(ppi_leiden_enrich_dir, "GO.*raw\\.csv$|GO_BP.*\\.csv$"),
  "KEGG"     = find_file(ppi_leiden_enrich_dir, "KEGG.*raw\\.csv$|KEGG.*\\.csv$"),
  "Reactome" = find_file(ppi_leiden_enrich_dir, "Reactome.*raw\\.csv$|Reactome.*\\.csv$"),
  "Hallmark" = find_file(ppi_leiden_enrich_dir, "Hallmark.*raw\\.csv$|Hallmark.*\\.csv$")
)

cat("Detected enrichment files:\n")
print(files)

# ============================================================
# 2. 数据库显示顺序
# ============================================================

db_order <- c("Hallmark", "Reactome", "GO BP", "KEGG")

# ============================================================
# 3. 配色：保持和 Figure 6b / Core19 风格一致
# ============================================================

db_colors <- c(
  "Hallmark" = "#EABFBB",
  "Reactome" = "#F5D18B",
  "GO BP"    = "#91AD5A",
  "KEGG"     = "#93BED9"
)

# ============================================================
# 4. 清洗 term 名称
# ============================================================

clean_term <- function(x) {
  x <- str_trim(as.character(x))

  # 去掉 GO ID，例如 "(GO:0043062)"
  x <- gsub("\\s*\\(GO:[0-9]+\\)", "", x)

  # 去掉 Reactome ID，例如 "R-HSA-1474244"
  x <- gsub("\\s*R-HSA-[0-9]+", "", x)

  # 去掉 KEGG ID 或 Reactome 前缀中可能残留的编号
  x <- gsub("^HSA[0-9]+\\s*", "", x, ignore.case = TRUE)

  # 常规格式优化
  x <- gsub("_", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- str_trim(x)

  return(x)
}

# ============================================================
# 5. 读取单个富集文件，并取每个数据库 top_n
# ============================================================

read_one_enrich <- function(infile, db_name, top_n = 5) {

  df <- read.csv(infile, check.names = FALSE)

  # 兼容 term 列名
  if ("Term" %in% colnames(df)) {
    df$Description <- df$Term
  } else if ("Description" %in% colnames(df)) {
    df$Description <- df$Description
  } else if ("Pathway" %in% colnames(df)) {
    df$Description <- df$Pathway
  } else {
    stop("No Term/Description/Pathway column in: ", infile)
  }

  # 兼容 adjusted p value 列名
  if ("Adjusted_P_value" %in% colnames(df)) {
    df$p.adjust <- df$Adjusted_P_value
  } else if ("Adjusted P-value" %in% colnames(df)) {
    df$p.adjust <- df[["Adjusted P-value"]]
  } else if ("Adjusted.P.value" %in% colnames(df)) {
    df$p.adjust <- df$Adjusted.P.value
  } else if ("p.adjust" %in% colnames(df)) {
    df$p.adjust <- df$p.adjust
  } else if ("adj.P.Val" %in% colnames(df)) {
    df$p.adjust <- df$adj.P.Val
  } else {
    stop("No adjusted p-value column in: ", infile)
  }

  df <- df %>%
    mutate(
      Description = clean_term(Description),
      Database = db_name,
      p.adjust = as.numeric(p.adjust)
    ) %>%
    filter(!is.na(p.adjust)) %>%
    filter(p.adjust < 0.05) %>%
    mutate(
      p.adjust = ifelse(p.adjust <= 0, 1e-300, p.adjust),
      log_padj = -log10(p.adjust)
    ) %>%
    arrange(desc(log_padj)) %>%
    slice_head(n = top_n)

  return(df)
}

# ============================================================
# 6. 合并四个数据库，并按指定顺序排序
# ============================================================

prepare_combined_top5 <- function(file_list, top_n = 5) {

  all_df <- lapply(names(file_list), function(db) {
    read_one_enrich(file_list[[db]], db_name = db, top_n = top_n)
  })

  combined <- bind_rows(all_df)

  combined$Database <- factor(combined$Database, levels = db_order)

  combined <- combined %>%
    arrange(Database, desc(log_padj)) %>%
    mutate(
      Description_wrapped = str_wrap(Description, width = 60),

      # 只对你列出来的 term 使用更短的换行宽度
      # 注意：不要把 width 设太小，否则会拆成太多行造成重叠

      Description_wrapped = ifelse(
        grepl("IL-2/STAT5 Signaling", Description, ignore.case = TRUE),
        str_wrap(Description, width = 16),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("Assembly Of Collagen Fibrils And Other Multimeric Structures", Description, ignore.case = TRUE),
        str_wrap(Description, width = 36),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("Extracellular Matrix Organization", Description, ignore.case = TRUE),
        str_wrap(Description, width = 26),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("Elastic Fiber Assembly", Description, ignore.case = TRUE),
        str_wrap(Description, width = 24),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("Collagen Fibril Organization", Description, ignore.case = TRUE),
        str_wrap(Description, width = 26),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("Supramolecular Fiber Organization", Description, ignore.case = TRUE),
        str_wrap(Description, width = 28),
        Description_wrapped
      ),

      Description_wrapped = ifelse(
        grepl("Regulation Of Extrinsic Apoptotic Signaling Pathway", Description, ignore.case = TRUE),
        str_wrap(Description, width = 32),
        Description_wrapped
      ),

      # 只对你列出来的 term 改字号，其它 term 仍然保持 3.0
      term_text_size = 3.0,

      term_text_size = ifelse(
        grepl("IL-2/STAT5 Signaling", Description, ignore.case = TRUE),
        2.75,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Assembly Of Collagen Fibrils And Other Multimeric Structures", Description, ignore.case = TRUE),
        2.55,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Extracellular Matrix Organization", Description, ignore.case = TRUE),
        2.5,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Elastic Fiber Assembly", Description, ignore.case = TRUE),
        2.10,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Collagen Fibril Organization", Description, ignore.case = TRUE),
        2.65,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Supramolecular Fiber Organization", Description, ignore.case = TRUE),
        1.9,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Regulation Of Extrinsic Apoptotic Signaling Pathway", Description, ignore.case = TRUE),
        1.4,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("Human papillomavirus infection", Description, ignore.case = TRUE),
        2.50,
        term_text_size
      ),

      term_text_size = ifelse(
        grepl("PI3K-Akt signaling pathway", Description, ignore.case = TRUE),
        2.80,
        term_text_size
      ),

      row_id = row_number(),
      plot_id = paste0("ID_", row_id)
    )

  # coord_flip 后按 Hallmark → Reactome → GO BP → KEGG 从上到下显示
  combined$plot_id <- factor(combined$plot_id, levels = rev(combined$plot_id))

  return(combined)
}

# ============================================================
# 7. 绘图函数：单 panel，四数据库合并
# ============================================================

plot_combined_bar <- function(df, title_text, subtitle_text, outfile_prefix) {

  y_max <- max(df$log_padj) * 1.28

  p <- ggplot(df, aes(x = plot_id, y = log_padj, fill = Database)) +
    geom_col(width = 0.72, alpha = 0.82, show.legend = TRUE) +

    # term 名称放在柱子内部
    # 这里必须用 aes(size = term_text_size)，否则上面的字号设置不会生效
    geom_text(
      aes(
        y = pmax(log_padj * 0.43, 0.35),
        label = Description_wrapped,
        size = term_text_size
      ),
      color = "black",
      fontface = "italic",
      lineheight = 0.90
    ) +

    # 使用真实字号，并且不生成额外 size 图例
    scale_size_identity() +

    # p.adjust 放在柱子右侧
    geom_text(
      aes(
        y = log_padj + max(df$log_padj) * 0.03,
        label = sprintf("p=%.3e", p.adjust)
      ),
      size = 6.5,
      color = "darkred",
      fontface = "italic",
      hjust = 0
    ) +

    scale_fill_manual(values = db_colors, breaks = db_order) +
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0.02)),
      name = "-log10(p.adjust)"
    ) +
    scale_x_discrete(labels = NULL) +
    coord_flip() +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = NULL
    ) +
    theme_minimal() +
    theme(
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = 20, color = "gray30"),
      axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
      plot.title = element_text(hjust = 0.5, size = 18, face = "bold", margin = margin(b = 10)),
      plot.subtitle = element_text(hjust = 0.5, size = 13, color = "gray50", margin = margin(b = 15)),
      panel.grid.major.x = element_line(color = "gray80"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = 10),
      legend.position = c(0.90, 0.13),
      plot.margin = margin(20, 35, 20, 20)
    )

  print(p)

  ggsave(
    file.path(outdir, paste0(outfile_prefix, ".png")),
    plot = p,
    width = 9.2,
    height = 7.4,
    dpi = 400,
    bg = "white"
  )

  ggsave(
    file.path(outdir, paste0(outfile_prefix, ".pdf")),
    plot = p,
    width = 9.2,
    height = 7.4,
    bg = "white"
  )
}

# ============================================================
# 8. 主流程
# ============================================================

ppi_leiden_ecm_df <- prepare_combined_top5(files, top_n = 5)

write.csv(
  ppi_leiden_ecm_df,
  file.path(outdir, "PPI_Leiden_ECM_fourDB_top5_combined.csv"),
  row.names = FALSE
)

plot_combined_bar(
  ppi_leiden_ecm_df,
  title_text = "Functional enrichment significance",
  subtitle_text = "PPI-Leiden ECM module",
  outfile_prefix = "Figure6c_PPI_Leiden_ECM_enrichment"
)

cat("Done!\n")
cat("Output directory:\n", outdir, "\n")