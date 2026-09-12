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

enrich_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/CYP_metabolism/main_module/coreCYP/corecyp_enrichment_barplot"
outdir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/CYP_metabolism/main_module/coreCYP/plot_CoreCYP_kong_big"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list(
  "GO BP"    = file.path(enrich_dir, "CoreCYP_GO_selected.csv"),
  "KEGG"     = file.path(enrich_dir, "CoreCYP_KEGG_selected.csv"),
  "Reactome" = file.path(enrich_dir, "CoreCYP_Reactome_selected.csv"),
  "Hallmark" = file.path(enrich_dir, "CoreCYP_Hallmark_selected.csv")
)

# ============================================================
# 1. 数据库显示顺序
# ============================================================

db_order <- c("Hallmark", "Reactome", "GO BP", "KEGG")

# ============================================================
# 2. 配色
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

  # 去掉 GO ID，例如 "(GO:0006935)"
  x <- gsub("\\s*\\(GO:[0-9]+\\)", "", x)

  # 去掉 Reactome ID，例如 "R-HSA-380108"
  x <- gsub("\\s*R-HSA-[0-9]+", "", x)

  # 去掉 Hallmark 前缀
  x <- gsub("^HALLMARK_", "", x)

  # 下划线替换为空格
  x <- gsub("_", " ", x)

  # 常见格式美化
  x <- gsub("Tnfa", "TNF-alpha", x, ignore.case = TRUE)
  x <- gsub("Nfkb", "NF-kB", x, ignore.case = TRUE)
  x <- gsub("Jak", "JAK", x, ignore.case = TRUE)
  x <- gsub("Stat", "STAT", x, ignore.case = TRUE)
  x <- gsub("Dna", "DNA", x, ignore.case = TRUE)

  x <- gsub("\\s+", " ", x)
  x <- str_trim(x)

  return(x)
}

# ============================================================
# 4. 读取单个富集文件，并取每个数据库 top5
# ============================================================

read_one_enrich <- function(infile, db_name, top_n = 5) {
  if (!file.exists(infile)) {
    stop("File not found: ", infile)
  }

  df <- read.csv(infile, check.names = FALSE)

  # 兼容列名
  if ("Term" %in% colnames(df)) {
    df$Description <- df$Term
  }

  if ("Adjusted_P_value" %in% colnames(df)) {
    df$p.adjust <- df$Adjusted_P_value
  } else if ("Adjusted P-value" %in% colnames(df)) {
    df$p.adjust <- df[["Adjusted P-value"]]
  }

  if (!"Description" %in% colnames(df)) {
    stop("No Description/Term column in: ", infile)
  }
  if (!"p.adjust" %in% colnames(df)) {
    stop("No adjusted p-value column in: ", infile)
  }

  df <- df %>%
    mutate(
      Description = clean_term(Description),
      Database = db_name,
      p.adjust = as.numeric(p.adjust),
      p.adjust = ifelse(p.adjust <= 0, 1e-300, p.adjust),
      log_padj = -log10(p.adjust)
    ) %>%
    filter(p.adjust < 0.05) %>%
    arrange(desc(log_padj)) %>%
    slice_head(n = top_n)

  return(df)
}

# ============================================================
# 5. 合并四个数据库，并按指定顺序排序
# ============================================================
prepare_combined_top5 <- function(file_list, top_n = 5) {
  all_df <- lapply(names(file_list), function(db) {
    read_one_enrich(file_list[[db]], db_name = db, top_n = top_n)
  })
  combined <- bind_rows(all_df)
  if (nrow(combined) == 0) stop("No significant terms found in any database.")
  
  combined$Database <- factor(combined$Database, levels = db_order)
  
  combined <- combined %>%
    arrange(Database, desc(log_padj)) %>%
    mutate(
      Description_wrapped = str_wrap(Description, width = 50),
      # 特殊换行调整（保留你的逻辑）
      Description_wrapped = ifelse(
        Database == "Hallmark" &
          grepl("Xenobiotic Metabolism", Description, ignore.case = TRUE),
        str_wrap(Description, width = 10),
        Description_wrapped
      ),
      Description_wrapped = ifelse(
        Database == "Hallmark" &
          grepl("Fatty Acid Metabolism", Description, ignore.case = TRUE),
        str_wrap(Description, width = 8),
        Description_wrapped
      ),
      row_id = row_number(),
      plot_id = paste0("ID_", row_id)
    )
  
  combined$plot_id <- factor(combined$plot_id, levels = rev(combined$plot_id))
  return(combined)
}



# ============================================================
# 6. 绘图函数
# ============================================================

plot_combined_bar <- function(df, title_text, subtitle_text, outfile_prefix) {

  y_max <- max(df$log_padj) * 1.28

  special_hallmark_terms <- c(
    "TNF-alpha Signaling via NF-kB",
    "Interferon Gamma Response",
    "Interferon Alpha Response"
  )
  
  # 定义需要单独处理的小字体 term（Fatty Acid Metabolism）
  small_font_term <- "Fatty Acid Metabolism"

  p <- ggplot(df, aes(x = plot_id, y = log_padj, fill = Database)) +
    geom_col(width = 0.72, alpha = 0.82, show.legend = TRUE) +

    # 普通 term（排除 special_hallmark_terms 和 small_font_term）
    geom_text(
      data = df %>%
        filter(
          !(Database == "Hallmark" & Description %in% special_hallmark_terms),
          !(Database == "Hallmark" & Description == small_font_term)
        ),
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

    # Hallmark 三个短 bar term：单独缩小字体 (size = 2.3)
    geom_text(
      data = df %>%
        filter(Database == "Hallmark" & Description %in% special_hallmark_terms),
      aes(
        x = plot_id,
        y = pmax(log_padj * 0.50, 0.50),
        label = Description_wrapped
      ),
      size = 2.3,
      color = "black",
      fontface = "italic",
      lineheight = 0.82
    ) +
    
    # Fatty Acid Metabolism 单独更小字体 (size = 2.0，你可以进一步调小)
    geom_text(
      data = df %>%
        filter(Database == "Hallmark" & Description == small_font_term),
      aes(
        x = plot_id,
        y = pmax(log_padj * 0.43, 0.35),   # 位置和普通 term 保持一致
        label = Description_wrapped
      ),
      size = 2.0,                         # 调小
      color = "black",
      fontface = "italic",
      lineheight = 0.90
    ) +

    # p.adjust 放在柱子右侧（保持不变）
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

    # 其余主题、坐标轴等部分完全不变...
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
      axis.text.x = element_text(size = 25, color = "gray30"),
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
# 7. 主流程
# ============================================================

corecyp_df <- prepare_combined_top5(files, top_n = 5)

write.csv(
  corecyp_df,
  file.path(outdir, "coreCYP_fourDB_top5_combined.csv"),
  row.names = FALSE
)

plot_combined_bar(
  corecyp_df,
  title_text = "Functional enrichment significance",
  subtitle_text = "coreCYP",
  outfile_prefix = "Figure3C_coreCYP_enrichment"
)

cat("Done!\n")
cat("Output directory:\n", outdir, "\n")