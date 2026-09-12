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

enrich_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/other_module/enrichment"

top_n <- 5

infile <- file.path(
  enrich_dir,
  paste0("Figure7_selected_top", top_n, "_per_database_terms.csv")
)

outdir <- file.path(enrich_dir, "replot_Figure7a_chemokine_recruitment_big")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

png_out <- file.path(
  outdir,
  paste0("Figure7a_KMAD_chemokine_recruitment_top", top_n, "_barplot.png")
)

pdf_out <- file.path(
  outdir,
  paste0("Figure7a_KMAD_chemokine_recruitment_top", top_n, "_barplot.pdf")
)

# ============================================================
# 1. 数据库顺序与配色：和 Figure 6 风格一致
# ============================================================

db_order <- c("Hallmark", "Reactome", "GO BP", "KEGG")

db_colors <- c(
  "Hallmark" = "#EABFBB",
  "Reactome" = "#F5D18B",
  "GO BP"    = "#91AD5A",
  "KEGG"     = "#93BED9"
)

target_module <- "Chemokine recruitment"

# ============================================================
# 2. term 名称清洗
# ============================================================

clean_term <- function(x) {
  x <- str_trim(as.character(x))

  # 去掉 GO ID，例如 "(GO:0070098)" / "(Go:0070098)"
  x <- gsub("\\s*\\(GO:[0-9]+\\)", "", x, ignore.case = TRUE)

  # 去掉 Reactome ID，例如 "R-HSA-380108" / "R-Hsa-380108"
  x <- gsub("\\s*R-HSA-[0-9]+", "", x, ignore.case = TRUE)

  # 去掉 KEGG hsa 编号，如果有
  x <- gsub("^HSA[0-9]+\\s*", "", x, ignore.case = TRUE)

  # 去掉 Hallmark 前缀
  x <- gsub("^HALLMARK_", "", x, ignore.case = TRUE)

  # 常规格式优化
  x <- gsub("_", " ", x)
  x <- gsub("\\s+", " ", x)
  x <- str_trim(x)

  return(x)
}

# ============================================================
# 3. 读取 selected top5 结果
# ============================================================

if (!file.exists(infile)) {
  stop("Input file not found: ", infile)
}

df <- read.csv(infile, check.names = FALSE)

# 优先使用原始 Term 列，避免 Term_clean 里的 Go/R-Hsa 大小写影响编号去除
if ("Term" %in% colnames(df)) {
  df$Description <- df$Term
} else if ("Description" %in% colnames(df)) {
  df$Description <- df$Description
} else if ("Term_clean" %in% colnames(df)) {
  df$Description <- df$Term_clean
} else {
  stop("No Term/Description/Term_clean column found in: ", infile)
}

if ("Adjusted_P_value" %in% colnames(df)) {
  df$p.adjust <- df$Adjusted_P_value
} else if ("Adjusted P-value" %in% colnames(df)) {
  df$p.adjust <- df[["Adjusted P-value"]]
} else if ("Adjusted.P.value" %in% colnames(df)) {
  df$p.adjust <- df$Adjusted.P.value
} else if ("p.adjust" %in% colnames(df)) {
  df$p.adjust <- df$p.adjust
} else {
  stop("No adjusted p-value column found in: ", infile)
}

if ("neglog10_adjP" %in% colnames(df)) {
  df$log_padj <- df$neglog10_adjP
} else if ("log_padj" %in% colnames(df)) {
  df$log_padj <- df$log_padj
} else {
  df$p.adjust <- as.numeric(df$p.adjust)
  df$p.adjust <- ifelse(df$p.adjust <= 0, 1e-300, df$p.adjust)
  df$log_padj <- -log10(df$p.adjust)
}

df <- df %>%
  mutate(
    Database = as.character(Database),
    Database = ifelse(Database == "GO", "GO BP", Database),
    Database = factor(Database, levels = db_order),
    Description = clean_term(Description),
    p.adjust = as.numeric(p.adjust),
    log_padj = as.numeric(log_padj)
  ) %>%
  filter(
    Module == target_module,
    !is.na(Database),
    !is.na(p.adjust),
    !is.na(log_padj)
  )

# ============================================================
# 4. 整理数据：排序、手动换行、手动字号
# ============================================================

df <- df %>%
  arrange(Database, desc(log_padj)) %>%
  mutate(
    Description_wrapped = str_wrap(Description, width = 80),

    # ======================================================
    # A. 手动指定 chemokine recruitment 里长 term 的换行宽度
    # ======================================================

    # Description_wrapped = ifelse(
    #   grepl("Chemokine-Mediated Signaling Pathway|Chemokine Mediated Signaling Pathway", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 30),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Cellular Response To Chemokine", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 28),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Neutrophil Chemotaxis", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 28),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Granulocyte Chemotaxis", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 28),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Neutrophil Migration", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 28),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Cytokine-Cytokine Receptor Interaction|Cytokine Cytokine Receptor Interaction", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 30),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Chemokine Signaling Pathway", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 28),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Chemokine Receptors Bind Chemokines", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 30),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Peptide Ligand-Binding Receptors", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 30),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("G Alpha I Signaling Events", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 28),
    #   Description_wrapped
    # ),

    # Description_wrapped = ifelse(
    #   grepl("Class A/1 Rhodopsin-Like Receptors", Description, ignore.case = TRUE),
    #   str_wrap(Description, width = 30),
    #   Description_wrapped
    # ),

    # ======================================================
    # B. 手动指定 chemokine recruitment 里长 term 的字体大小
    # ======================================================

    term_text_size = 3.0,

    term_text_size = ifelse(
      grepl("Complement", Description, ignore.case = TRUE),
      2.5,
      term_text_size
    ),

    term_text_size = ifelse(
      grepl("NF-kappa B signaling pathway", Description, ignore.case = TRUE),
      2.65,
      term_text_size
    ),

    # term_text_size = ifelse(
    #   grepl("Cellular Response To Chemokine", Description, ignore.case = TRUE),
    #   2.65,
    #   term_text_size
    # ),

    # term_text_size = ifelse(
    #   grepl("Cytokine-Cytokine Receptor Interaction|Cytokine Cytokine Receptor Interaction", Description, ignore.case = TRUE),
    #   2.60,
    #   term_text_size
    # ),

    # term_text_size = ifelse(
    #   grepl("Chemokine Receptors Bind Chemokines", Description, ignore.case = TRUE),
    #   2.60,
    #   term_text_size
    # ),

    # term_text_size = ifelse(
    #   grepl("Peptide Ligand-Binding Receptors", Description, ignore.case = TRUE),
    #   2.65,
    #   term_text_size
    # ),

    # term_text_size = ifelse(
    #   grepl("Class A/1 Rhodopsin-Like Receptors", Description, ignore.case = TRUE),
    #   2.55,
    #   term_text_size
    # ),

    row_id = row_number(),
    plot_id = paste0("ID_", row_id)
  )

df$plot_id <- factor(df$plot_id, levels = rev(df$plot_id))

# ============================================================
# 5. 绘图
# ============================================================

y_max <- max(df$log_padj) * 1.28

p <- ggplot(df, aes(x = plot_id, y = log_padj, fill = Database)) +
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
    title = "Functional enrichment significance",
    subtitle = "Chemokine recruitment",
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

    # legend.title = element_blank(),
    # legend.text = element_text(size = 10),
    # legend.position = c(0.90, 0.13),
    legend.position = "none",          # 关键修改：隐藏图例

    plot.margin = margin(20, 35, 20, 20)
  )

print(p)

ggsave(png_out, plot = p, width = 9.2, height = 7.4, dpi = 400, bg = "white")
ggsave(pdf_out, plot = p, width = 9.2, height = 7.4, bg = "white")

cat("Done!\n")
cat("Input file:\n", infile, "\n")
cat("Output directory:\n", outdir, "\n")
cat("Figure 7a PNG:\n", png_out, "\n")
cat("Figure 7a PDF:\n", pdf_out, "\n")