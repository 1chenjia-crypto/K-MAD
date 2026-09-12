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

# Stress-responsive transcription 模块自己的富集结果目录
enrich_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/other_module/enrichment/Stress_responsive_transcription"

# 四个数据库原始富集结果
hallmark_file <- file.path(enrich_dir, "Stress_responsive_transcription_Hallmark_raw.csv")
reactome_file <- file.path(enrich_dir, "Stress_responsive_transcription_Reactome_raw.csv")
go_file       <- file.path(enrich_dir, "Stress_responsive_transcription_GO_raw.csv")
kegg_file     <- file.path(enrich_dir, "Stress_responsive_transcription_KEGG_raw.csv")

outdir <- file.path(enrich_dir, "replot_Figure7b_stress_responsive_final_top5_per_database_big")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

png_out <- file.path(
  outdir,
  "Figure7b_KMAD_stress_responsive_transcription_final_top5_barplot.png"
)

pdf_out <- file.path(
  outdir,
  "Figure7b_KMAD_stress_responsive_transcription_final_top5_barplot.pdf"
)

selected_csv_out <- file.path(
  outdir,
  "Figure7b_stress_responsive_final_top5_selected_terms.csv"
)

merged_csv_out <- file.path(
  outdir,
  "Stress_responsive_transcription_merged_significant_terms.csv"
)

# ============================================================
# 1. 数据库顺序与配色
# ============================================================

db_order <- c("Hallmark", "Reactome", "GO BP", "KEGG")

db_colors <- c(
  "Hallmark" = "#EABFBB",
  "Reactome" = "#F5D18B",
  "GO BP"    = "#91AD5A",
  "KEGG"     = "#93BED9"
)

target_module <- "Stress-responsive transcription"

# ============================================================
# 2. term 名称清洗
# ============================================================

clean_term <- function(x) {
  x <- str_trim(as.character(x))

  # 去掉 GO ID，例如 "(GO:0070098)"
  x <- gsub("\\s*\\(GO:[0-9]+\\)", "", x, ignore.case = TRUE)

  # 去掉 Reactome ID，例如 "R-HSA-380108"
  x <- gsub("\\s*R-HSA-[0-9]+", "", x, ignore.case = TRUE)

  # 去掉 KEGG hsa 编号
  x <- gsub("^HSA[0-9]+\\s*", "", x, ignore.case = TRUE)
  x <- gsub("^hsa[0-9]+\\s*", "", x, ignore.case = TRUE)

  # 去掉 Hallmark 前缀
  x <- gsub("^HALLMARK_", "", x, ignore.case = TRUE)

  # 常规格式优化
  x <- gsub("_", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- str_trim(x)

  return(x)
}

# ============================================================
# 3. 读取单个 raw enrichment 文件
# ============================================================

read_enrich_raw <- function(file, database_name) {
  if (!file.exists(file)) {
    warning("File not found: ", file)
    return(NULL)
  }

  tmp <- read.csv(file, check.names = FALSE)

  # -------- Term / Description 列兼容 --------
  if ("Term" %in% colnames(tmp)) {
    tmp$Description <- tmp$Term
  } else if ("Description" %in% colnames(tmp)) {
    tmp$Description <- tmp$Description
  } else if ("Term_clean" %in% colnames(tmp)) {
    tmp$Description <- tmp$Term_clean
  } else {
    stop("No Term/Description/Term_clean column found in: ", file)
  }

  # -------- adjusted p-value 列兼容 --------
  if ("Adjusted_P_value" %in% colnames(tmp)) {
    tmp$p.adjust <- tmp$Adjusted_P_value
  } else if ("Adjusted P-value" %in% colnames(tmp)) {
    tmp$p.adjust <- tmp[["Adjusted P-value"]]
  } else if ("Adjusted.P.value" %in% colnames(tmp)) {
    tmp$p.adjust <- tmp$Adjusted.P.value
  } else if ("p.adjust" %in% colnames(tmp)) {
    tmp$p.adjust <- tmp$p.adjust
  } else if ("adj.P.Val" %in% colnames(tmp)) {
    tmp$p.adjust <- tmp$adj.P.Val
  } else {
    stop("No adjusted p-value column found in: ", file)
  }

  # -------- -log10 adjusted p-value 兼容 --------
  if ("neglog10_adjP" %in% colnames(tmp)) {
    tmp$log_padj <- tmp$neglog10_adjP
  } else if ("log_padj" %in% colnames(tmp)) {
    tmp$log_padj <- tmp$log_padj
  } else {
    tmp$p.adjust <- as.numeric(tmp$p.adjust)
    tmp$p.adjust <- ifelse(tmp$p.adjust <= 0, 1e-300, tmp$p.adjust)
    tmp$log_padj <- -log10(tmp$p.adjust)
  }

  tmp <- tmp %>%
    mutate(
      Module = target_module,
      Database = database_name,
      Description = clean_term(Description),
      p.adjust = as.numeric(p.adjust),
      log_padj = as.numeric(log_padj)
    ) %>%
    filter(
      !is.na(Description),
      !is.na(p.adjust),
      !is.na(log_padj),
      p.adjust < 0.05
    )

  return(tmp)
}

# ============================================================
# 4. 合并四个数据库 raw 结果
# ============================================================

df <- bind_rows(
  read_enrich_raw(hallmark_file, "Hallmark"),
  read_enrich_raw(reactome_file, "Reactome"),
  read_enrich_raw(go_file, "GO BP"),
  read_enrich_raw(kegg_file, "KEGG")
)

if (nrow(df) == 0) {
  stop("No significant enrichment terms were found from raw files.")
}

df <- df %>%
  mutate(
    Database = factor(Database, levels = db_order)
  ) %>%
  filter(!is.na(Database))

write.csv(df, merged_csv_out, row.names = FALSE)

# ============================================================
# 5. 最终确定展示的 4 × 5 representative terms
# ============================================================
# Hallmark:
#   TNF/NF-kB, Hypoxia, p53, ROS, KRAS
#
# Reactome:
#   Stress, NFE2L2, KEAP1-NFE2L2, MAPK nuclear events, IL-17
#
# GO BP:
#   Transcriptional regulation, integrated stress response,
#   oxidative stress, ROS, MAPK cascade
#
# KEGG:
#   Fluid shear stress, MAPK, IL-17, TNF, HCC
# ============================================================

manual_terms <- data.frame(
  Database = c(
    rep("Hallmark", 5),
    rep("Reactome", 5),
    rep("GO BP", 5),
    rep("KEGG", 5)
  ),

  Pattern = c(
    # ---------------- Hallmark ----------------
    "TNF.*NF.?kB|TNF-alpha Signaling via NF-kB|TNFA.*NFKB",
    "Hypoxia",
    "p53 Pathway|P53",
    "Reactive Oxygen Species Pathway|ROS",
    "KRAS Signaling Up",

    # ---------------- Reactome ----------------
    "Cellular Responses To Stress",
    "Nuclear Events Mediated By NFE2L2",
    "KEAP1.*NFE2L2|KEAP1-NFE2L2",
    "MAPK Targets|Nuclear Events Mediated By MAP Kinases",
    "Interleukin.?17|IL.?17",

    # ---------------- GO BP ----------------
    "Positive Regulation Of Transcription By RNA Polymerase II",
    "Integrated Stress Response",
    "Cellular Response To Oxidative Stress",
    "Response To Reactive Oxygen Species",
    "MAPK Cascade",

    # ---------------- KEGG ----------------
    "Fluid shear stress and atherosclerosis",
    "MAPK signaling pathway",
    "IL.?17 signaling pathway|Interleukin.?17 signaling pathway",
    "TNF signaling pathway",
    "Hepatocellular carcinoma"
  ),

  Display_hint = c(
    # ---------------- Hallmark ----------------
    "TNF-alpha signaling via NF-kB",
    "Hypoxia",
    "p53 pathway",
    "Reactive oxygen species pathway",
    "KRAS signaling up",

    # ---------------- Reactome ----------------
    "Cellular responses to stress",
    "NFE2L2 nuclear events",
    "KEAP1-NFE2L2 pathway",
    "MAPK nuclear events",
    "Interleukin-17 signaling",

    # ---------------- GO BP ----------------
    "Transcriptional regulation",
    "Integrated stress response",
    "Cellular response to oxidative stress",
    "Response to reactive oxygen species",
    "MAPK cascade",

    # ---------------- KEGG ----------------
    "Fluid shear stress and atherosclerosis",
    "MAPK signaling pathway",
    "IL-17 signaling pathway",
    "TNF signaling pathway",
    "Hepatocellular carcinoma"
  ),

  stringsAsFactors = FALSE
)

manual_terms$Database <- factor(manual_terms$Database, levels = db_order)

# ============================================================
# 6. 从完整 raw 结果中提取最终展示 term
# ============================================================

pick_one_term <- function(database_name, pattern_text, display_hint, data) {
  tmp <- data %>%
    filter(
      as.character(Database) == as.character(database_name),
      grepl(pattern_text, Description, ignore.case = TRUE, perl = TRUE)
    ) %>%
    arrange(desc(log_padj))

  if (nrow(tmp) == 0) {
    warning("No matched term: ", database_name, " | ", pattern_text)
    return(NULL)
  }

  tmp <- tmp[1, ]
  tmp$Manual_pattern <- pattern_text
  tmp$Display_hint <- display_hint
  tmp$Selection_type <- "final_manual"
  return(tmp)
}

selected_list <- lapply(seq_len(nrow(manual_terms)), function(i) {
  pick_one_term(
    database_name = manual_terms$Database[i],
    pattern_text = manual_terms$Pattern[i],
    display_hint = manual_terms$Display_hint[i],
    data = df
  )
})

plot_df <- bind_rows(selected_list)

if (nrow(plot_df) == 0) {
  stop("No selected terms were found. Please check manual_terms patterns.")
}

plot_df$Database <- factor(as.character(plot_df$Database), levels = db_order)

# 去重，防止同一数据库同一 term 被多个 pattern 意外匹配
plot_df <- plot_df %>%
  distinct(Database, Description, .keep_all = TRUE)

# 检查每个数据库是否正好 5 个
term_count_check <- plot_df %>%
  count(Database, name = "n_terms")

cat("Term count per database:\n")
print(term_count_check)

if (any(term_count_check$n_terms != 5)) {
  warning("Some databases do not have exactly 5 selected terms. Please check the matching patterns.")
}

# ============================================================
# 7. 排序、换行、字号
# ============================================================

plot_df <- plot_df %>%
  arrange(Database, desc(log_padj)) %>%
  mutate(
    Description_wrapped = str_wrap(Description, width = 60),

    # ---------------- Hallmark 换行 ----------------
    Description_wrapped = ifelse(
      grepl("TNF-alpha Signaling via NF-kB", Description, ignore.case = TRUE),
      str_wrap(Description, width = 30),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Reactive Oxygen Species Pathway", Description, ignore.case = TRUE),
      str_wrap(Description, width = 20),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("KRAS Signaling Up", Description, ignore.case = TRUE),
      str_wrap(Description, width = 26),
      Description_wrapped
    ),

    # ---------------- Reactome 换行 ----------------
    Description_wrapped = ifelse(
      grepl("Cellular Responses To Stress", Description, ignore.case = TRUE),
      str_wrap(Description, width = 20),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Nuclear Events Mediated By NFE2L2", Description, ignore.case = TRUE),
      str_wrap(Description, width = 24),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("KEAP1-NFE2L2 Pathway", Description, ignore.case = TRUE),
      str_wrap(Description, width = 18),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("MAPK Targets|Nuclear Events Mediated By MAP Kinases", Description, ignore.case = TRUE),
      str_wrap(Description, width = 20),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Interleukin-17 Signaling", Description, ignore.case = TRUE),
      str_wrap(Description, width = 22),
      Description_wrapped
    ),

    # ---------------- GO BP 换行 ----------------
    Description_wrapped = ifelse(
      grepl("Positive Regulation Of Transcription By RNA Polymerase II", Description, ignore.case = TRUE),
      str_wrap(Description, width = 26),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Integrated Stress Response", Description, ignore.case = TRUE),
      str_wrap(Description, width = 30),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Cellular Response To Oxidative Stress", Description, ignore.case = TRUE),
      str_wrap(Description, width = 24),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Response To Reactive Oxygen Species", Description, ignore.case = TRUE),
      str_wrap(Description, width = 18),
      Description_wrapped
    ),

    # ---------------- KEGG 换行 ----------------
    Description_wrapped = ifelse(
      grepl("Fluid shear stress and atherosclerosis", Description, ignore.case = TRUE),
      str_wrap(Description, width = 30),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("IL-17 signaling pathway", Description, ignore.case = TRUE),
      str_wrap(Description, width = 18),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("MAPK signaling pathway", Description, ignore.case = TRUE),
      str_wrap(Description, width = 18),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("TNF signaling pathway", Description, ignore.case = TRUE),
      str_wrap(Description, width = 18),
      Description_wrapped
    ),

    Description_wrapped = ifelse(
      grepl("Hepatocellular carcinoma", Description, ignore.case = TRUE),
      str_wrap(Description, width = 18),
      Description_wrapped
    ),

    # ---------------- 字号设置 ----------------
    term_text_size = 3.0,

    term_text_size = ifelse(
      grepl("Reactive Oxygen Species Pathway", Description, ignore.case = TRUE),
      2.35,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("KRAS Signaling Up", Description, ignore.case = TRUE),
      2.10,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("Nuclear Events Mediated By NFE2L2", Description, ignore.case = TRUE),
      2.10,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("KEAP1-NFE2L2 Pathway", Description, ignore.case = TRUE),
      2.30,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("MAPK Targets|Nuclear Events Mediated By MAP Kinases", Description, ignore.case = TRUE),
      2.0,
      term_text_size
    ),


    term_text_size = ifelse(
      grepl("Cellular Responses To Stress", Description, ignore.case = TRUE),
      2.35,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("MAPK Targets|Nuclear Events Mediated By MAP Kinases", Description, ignore.case = TRUE),
      2.0,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("Interleukin-17 Signaling", Description, ignore.case = TRUE),
      2.5,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("Positive Regulation Of Transcription By RNA Polymerase II", Description, ignore.case = TRUE),
      2.5,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("Cellular Response To Oxidative Stress", Description, ignore.case = TRUE),
      2.5,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("Response To Reactive Oxygen Species", Description, ignore.case = TRUE),
      2.15,
      term_text_size
    ),



    term_text_size = ifelse(
      grepl("Integrated Stress Response Signaling", Description, ignore.case = TRUE),
      2.55,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("MAPK Cascade", Description, ignore.case = TRUE),
      2.0,
      term_text_size
    ),

    # term_text_size = ifelse(
    #   grepl("MAPK signaling pathway", Description, ignore.case = TRUE),
    #   2.50,
    #   term_text_size
    # ),

    # term_text_size = ifelse(
    #   grepl("IL-17 signaling pathway", Description, ignore.case = TRUE),
    #   2.50,
    #   term_text_size
    # ),

    term_text_size = ifelse(
      grepl("Hepatocellular carcinoma", Description, ignore.case = TRUE),
      1.90,
      term_text_size
    ),

    row_id = row_number(),
    plot_id = paste0("ID_", row_id)
  )

# coord_flip 后按 Hallmark → Reactome → GO BP → KEGG 从上到下显示
plot_df$plot_id <- factor(plot_df$plot_id, levels = rev(plot_df$plot_id))

# 输出最终选中的 term，方便检查
write.csv(plot_df, selected_csv_out, row.names = FALSE)

cat("Selected terms:\n")
print(plot_df[, c("Database", "Description", "p.adjust", "log_padj", "Manual_pattern")])

# ============================================================
# 8. 绘图
# ============================================================

y_max <- max(plot_df$log_padj, na.rm = TRUE) * 1.30

p <- ggplot(plot_df, aes(x = plot_id, y = log_padj, fill = Database)) +
  geom_col(width = 0.72, alpha = 0.82, show.legend = TRUE) +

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

  scale_size_identity() +

  geom_text(
    aes(
      y = log_padj + max(plot_df$log_padj, na.rm = TRUE) * 0.03,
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
    title = "Functional enrichment significance",
    subtitle = "Stress-responsive transcription",
    x = NULL
  ) +

  theme_minimal() +
  theme(
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 25, color = "gray30"),
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),

    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold",
      margin = margin(b = 10)
    ),

    plot.subtitle = element_text(
      hjust = 0.5,
      size = 13,
      color = "gray50",
      margin = margin(b = 15)
    ),

    panel.grid.major.x = element_line(color = "gray80"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),

    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.position = c(0.90, 0.13),

    plot.margin = margin(20, 40, 20, 20)
  )

print(p)

ggsave(
  png_out,
  plot = p,
  width = 9.4,
  height = 8.4,
  dpi = 400,
  bg = "white"
)

ggsave(
  pdf_out,
  plot = p,
  width = 9.4,
  height = 8.4,
  bg = "white"
)

cat("Done!\n")
cat("Input directory:\n", enrich_dir, "\n")
cat("Output directory:\n", outdir, "\n")
cat("Figure 7b PNG:\n", png_out, "\n")
cat("Figure 7b PDF:\n", pdf_out, "\n")
cat("Selected terms CSV:\n", selected_csv_out, "\n")
cat("Merged significant terms CSV:\n", merged_csv_out, "\n")