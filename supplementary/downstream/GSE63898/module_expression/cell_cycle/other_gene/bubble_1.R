## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------

# ================== Path settings ==================

# 输入文件：你整理好的富集结果表
# 需要至少包含 4 列：
# Method, Category, Term, adjP
input_csv <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/three_method_heatmap/heat_cell_cycle_clean.csv"

# 输出目录
outdir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/enrichment_bubble_final"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pdf_out <- file.path(outdir, "Figure4b_cell_cycle_enrichment_bubble_final.pdf")
png_out <- file.path(outdir, "Figure4b_cell_cycle_enrichment_bubble_final.png")
plot_csv_out <- file.path(outdir, "Figure4b_cell_cycle_enrichment_bubble_final_input.csv")

# ================== Read data ==================

df <- read_csv(input_csv)

# 期望列：
# Method, Category, Term, adjP

df <- df %>%
  mutate(
    Method = as.character(Method),
    Category = as.character(Category),
    Term = as.character(Term),
    adjP = as.numeric(adjP)
  )

# ================== Standardize method names ==================

df <- df %>%
  mutate(
    Method = case_when(
      Method %in% c("K-MAD", "KMAD", "KG", "KG_leiden(KMAD)_1") ~ "K-MAD",
      Method %in% c("topology-Leiden", "PPI-Leiden", "pure_leiden_1", "Leiden") ~ "PPI-Leiden",
      Method %in% c("MCODE", "Mcode_1") ~ "MCODE",
      TRUE ~ Method
    )
  )

# ================== Standardize category names ==================

df <- df %>%
  mutate(
    Category = case_when(
      Category %in% c("GO", "GO_BP", "GO Biological Process") ~ "GO",
      Category %in% c("KEGG") ~ "KEGG",
      Category %in% c("Reactome") ~ "Reactome",
      Category %in% c("Hallmark") ~ "Hallmark",
      TRUE ~ Category
    )
  )

# ================== Standardize term names ==================

clean_term <- function(x) {
  x <- as.character(x)

  # 去除 GO 和 Reactome ID
  x <- str_replace_all(x, "\\s*\\(GO:\\d+\\)", "")
  x <- str_replace_all(x, "\\s*R-HSA-\\d+", "")

  # 用于匹配的 key：去空格/特殊符号并小写
  key <- str_replace_all(x, "\\s+", "")
  key <- str_replace_all(key, "-", "")
  key <- str_replace_all(key, "/", "")
  key <- str_replace_all(key, ",", "")
  key <- str_to_lower(key)

  case_when(
    # GO
    key == "mitoticcellcyclephasetransition" ~ "Mitotic Cell Cycle Phase Transition",
    key == "spindleassemblycheckpointsignaling" ~ "Spindle Assembly Checkpoint Signaling",
    key == "mitoticnucleardivision" ~ "Mitotic Nuclear Division",
    key == "mitoticspindleorganization" ~ "Mitotic Spindle Organization",
    key == "g2mtransitionofmitoticcellcycle" ~ "G2/M Transition",

    # KEGG
    key == "cellcycle" ~ "Cell cycle",

    # Reactome
    key == "cellcyclemitotic" ~ "Cell Cycle, Mitotic",
    key == "g2mtransition" ~ "G2/M Transition",
    key == "cellcyclecheckpoints" ~ "Cell Cycle Checkpoints",

    # Hallmark
    key == "g2mcheckpoint" ~ "G2-M Checkpoint",
    key == "e2ftargets" ~ "E2F Targets",
    key == "mitoticspindle" ~ "Mitotic Spindle",

    TRUE ~ str_squish(x)
  )
}

df <- df %>%
  mutate(
    Term_clean = clean_term(Term),
    negLog10P = -log10(adjP)
  )

# ================== Select representative terms ==================
# 精简后的主文展示 term

selected_terms <- c(
  # GO
  "Mitotic Cell Cycle Phase Transition",
  "Spindle Assembly Checkpoint Signaling",
  "Mitotic Nuclear Division",
  "Mitotic Spindle Organization",

  # KEGG
  "Cell cycle",

  # Reactome
  "Cell Cycle, Mitotic",
  "G2/M Transition",
  "Cell Cycle Checkpoints",

  # Hallmark
  "G2-M Checkpoint",
  "E2F Targets",
  "Mitotic Spindle"
)

plot_df <- df %>%
  filter(Term_clean %in% selected_terms) %>%
  group_by(Method, Category, Term_clean) %>%
  summarise(
    adjP = min(adjP, na.rm = TRUE),
    negLog10P = -log10(adjP),
    .groups = "drop"
  )

# 检查是否有数据
if (nrow(plot_df) == 0) {
  stop("No terms matched after filtering. Please check the input file and term names.")
}

# ================== Order settings ==================

method_order <- c("MCODE", "PPI-Leiden", "K-MAD")

term_order <- c(
  # GO
  "Mitotic Cell Cycle Phase Transition",
  "Spindle Assembly Checkpoint Signaling",
  "Mitotic Nuclear Division",
  "Mitotic Spindle Organization",

  # KEGG
  "Cell cycle",

  # Reactome
  "Cell Cycle, Mitotic",
  "G2/M Transition",
  "Cell Cycle Checkpoints",

  # Hallmark
  "G2-M Checkpoint",
  "E2F Targets",
  "Mitotic Spindle"
)

plot_df <- plot_df %>%
  mutate(
    Method = factor(Method, levels = method_order),
    Category = factor(Category, levels = c("GO", "KEGG", "Reactome", "Hallmark")),
    Term_clean = factor(Term_clean, levels = rev(term_order))
  )

# 横轴标签换行，防止挤在一起
plot_df <- plot_df %>%
  mutate(
    Method_label = case_when(
      Method == "MCODE" ~ "MCODE",
      Method == "PPI-Leiden" ~ "PPI-\nLeiden",
      Method == "K-MAD" ~ "K-MAD",
      TRUE ~ as.character(Method)
    ),
    Method_label = factor(Method_label, levels = c("MCODE", "PPI-\nLeiden", "K-MAD"))
  )

# 保存作图输入表
write_csv(plot_df, plot_csv_out)

# ================== Plot ==================

p <- ggplot(plot_df, aes(x = Method_label, y = Term_clean)) +
  geom_point(
    aes(fill = negLog10P),
    shape = 21,
    size = 5.2,
    color = "grey20",
    stroke = 0.35,
    alpha = 0.95
  ) +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradientn(
    name = expression(-log[10]("adj. P")),
    colours = c("#DCEEF8", "#92C5DE", "#FEE08B", "#F46D43", "#B2182B")
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_blank(),
    strip.text.y = element_text(face = "bold", size = 10.5, angle = 90),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    axis.text.x = element_text(size = 10.5, face = "bold", angle = 0, vjust = 0.5),
    axis.text.y = element_text(size = 9.5),
    axis.title = element_blank(),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    plot.margin = margin(8, 12, 8, 8)
  )

# ================== Save plot ==================

ggsave(pdf_out, p, width = 8.6, height = 7.0, device = cairo_pdf)
ggsave(png_out, p, width = 8.6, height = 7.0, dpi = 300, type = "cairo", bg = "white")

cat("Saved plot:\n")
cat(" - ", pdf_out, "\n")
cat(" - ", png_out, "\n")
cat("Saved plotting table:\n")
cat(" - ", plot_csv_out, "\n") 

cat("Saved plot:\n")
cat(" - ", pdf_out, "\n")
cat(" - ", png_out, "\n")
cat("Saved plotting table:\n")
cat(" - ", plot_csv_out, "\n")