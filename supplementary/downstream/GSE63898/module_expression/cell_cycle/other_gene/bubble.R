## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# Figure 4b
# Bubble plot for enrichment comparison of cell-cycle modules
# K-MAD vs topology-Leiden vs MCODE
# ============================================================

library(readr)
library(dplyr)
library(stringr)
library(ggplot2)

# ================== Path settings ==================

input_csv <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/three_method_heatmap/heat_cell_cycle_clean.csv"

outdir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/enrichment_bubble"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pdf_out <- file.path(outdir, "Figure4b_cell_cycle_enrichment_bubble.pdf")
png_out <- file.path(outdir, "Figure4b_cell_cycle_enrichment_bubble.png")
plot_csv_out <- file.path(outdir, "Figure4b_cell_cycle_enrichment_bubble_input.csv")

# ================== Read data ==================

df <- read_csv(input_csv)

# Expected columns:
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
      Method %in% c("topology-Leiden", "PPI-Leiden", "pure_leiden_1") ~ "PPI-Leiden",
      Method %in% c("MCODE", "Mcode_1") ~ "MCODE",
      TRUE ~ Method
    )
  )

# ================== Standardize term names ==================
# Remove database IDs first, then remove extra spaces.
# Also map no-space terms to readable terms.

clean_term <- function(x) {
  x <- as.character(x)
  
  # Remove GO and Reactome IDs
  x <- str_replace_all(x, "\\s*\\(GO:\\d+\\)", "")
  x <- str_replace_all(x, "\\s*R-HSA-\\d+", "")
  
  # Remove spaces for matching
  key <- str_replace_all(x, "\\s+", "")
  key <- str_replace_all(key, "-", "")
  key <- str_replace_all(key, "/", "")
  key <- str_to_lower(key)
  
  case_when(
    key == "mitoticcellcyclephasetransition" ~ "Mitotic Cell Cycle Phase Transition",
    key == "spindleassemblycheckpointsignaling" ~ "Spindle Assembly Checkpoint Signaling",
    key == "mitoticspindleassemblycheckpointsignaling" ~ "Mitotic Spindle Assembly Checkpoint Signaling",
    key == "mitoticspindlecheckpointsignaling" ~ "Mitotic Spindle Checkpoint Signaling",
    key == "negativeregulationofmitoticmetaphaseanaphasetransition" ~ "Negative Regulation of Mitotic Metaphase/Anaphase Transition",
    key == "mitoticnucleardivision" ~ "Mitotic Nuclear Division",
    key == "regulationofcyclindependentproteinkinaseactivity" ~ "Regulation of Cyclin-Dependent Protein Kinase Activity",
    key == "microtubulecytoskeletonorganizationinvolvedinmitosis" ~ "Microtubule Cytoskeleton Organization Involved in Mitosis",
    key == "mitoticspindleorganization" ~ "Mitotic Spindle Organization",
    key == "sisterchromatidsegregation" ~ "Sister Chromatid Segregation",
    key == "g2mtransitionofmitoticcellcycle" ~ "G2/M Transition",
    key == "cellcycleg2mphasetransition" ~ "G2/M Transition",
    
    key == "cellcycle" ~ "Cell cycle",
    key == "p53signalingpathway" ~ "p53 signaling pathway",
    key == "cellularsenescence" ~ "Cellular senescence",
    key == "dnareplication" ~ "DNA replication",
    
    key == "cellcycle,mitotic" ~ "Cell Cycle, Mitotic",
    key == "cellcycle" ~ "Cell Cycle",
    key == "g2mtransition" ~ "G2/M Transition",
    key == "mitoticg2g2mphases" ~ "Mitotic G2-G2/M Phases",
    key == "cellcyclecheckpoints" ~ "Cell Cycle Checkpoints",
    key == "mitoticanaphase" ~ "Mitotic Anaphase",
    key == "mitoticmetaphaseandanaphase" ~ "Mitotic Metaphase and Anaphase",
    key == "mphase" ~ "M Phase",
    key == "mitoticg1phaseandg1stransition" ~ "Mitotic G1 Phase and G1/S Transition",
    key == "resolutionofsisterchromatidcohesion" ~ "Resolution of Sister Chromatid Cohesion",
    key == "g1stransition" ~ "G1/S Transition",
    
    key == "g2mcheckpoint" ~ "G2-M Checkpoint",
    key == "e2ftargets" ~ "E2F Targets",
    key == "mitoticspindle" ~ "Mitotic Spindle",
    key == "dnarepair" ~ "DNA Repair",
    
    TRUE ~ str_squish(x)
  )
}

df <- df %>%
  mutate(
    Term_clean = clean_term(Term),
    negLog10P = -log10(adjP)
  )

# ================== Select representative terms ==================
# 这里只保留最能说明 cell-cycle execution 的核心 term。
# 如果你想减少图的拥挤，可以删掉 1-2 个。

selected_terms <- c(
  "Cell Cycle, Mitotic",
  "G2/M Transition",
  "Cell Cycle Checkpoints",
  "G2-M Checkpoint",
  "E2F Targets",
  "Mitotic Spindle",
  "Mitotic Cell Cycle Phase Transition",
  "Spindle Assembly Checkpoint Signaling",
  "Mitotic Nuclear Division",
  "Regulation of Cyclin-Dependent Protein Kinase Activity",
  "Mitotic Spindle Organization",
  "Cell cycle"
)

plot_df <- df %>%
  filter(Term_clean %in% selected_terms) %>%
  group_by(Method, Category, Term_clean) %>%
  summarise(
    adjP = min(adjP, na.rm = TRUE),
    negLog10P = -log10(adjP),
    .groups = "drop"
  )

# Keep only terms that appear in at least two methods, to avoid isolated rows
term_keep <- plot_df %>%
  count(Term_clean) %>%
  filter(n >= 2) %>%
  pull(Term_clean)

plot_df <- plot_df %>%
  filter(Term_clean %in% term_keep)

# Define order
method_order <- c("MCODE", "PPI-Leiden", "K-MAD")

term_order <- c(
  "G2-M Checkpoint",
  "E2F Targets",
  "Mitotic Spindle",
  "Cell Cycle, Mitotic",
  "G2/M Transition",
  "Cell Cycle Checkpoints",
  "Cell cycle",
  "Mitotic Cell Cycle Phase Transition",
  "Spindle Assembly Checkpoint Signaling",
  "Mitotic Nuclear Division",
  "Regulation of Cyclin-Dependent Protein Kinase Activity",
  "Mitotic Spindle Organization"
)

term_order <- term_order[term_order %in% unique(plot_df$Term_clean)]

plot_df <- plot_df %>%
  mutate(
    Method = factor(Method, levels = method_order),
    Term_clean = factor(Term_clean, levels = rev(term_order)),
    Category = factor(Category, levels = c("GO", "KEGG", "Reactome", "Hallmark"))
  )

# Save plotting data
write_csv(plot_df, plot_csv_out)

# ================== Plot ==================

# 为了让横轴不挤，可以给方法名稍微换行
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

p <- ggplot(plot_df, aes(x = Method_label, y = Term_clean)) +
  geom_point(
    aes(size = negLog10P, fill = negLog10P),
    shape = 21,
    color = "grey20",
    stroke = 0.35,
    alpha = 0.95
  ) +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  scale_size_continuous(
    name = expression(-log[10]("adj. P")),
    range = c(3, 8)
  ) +
  scale_fill_gradientn(
    name = expression(-log[10]("adj. P")),
    colours = c("#E6F2FF", "#8EC9E6", "#FEE08B", "#F46D43", "#B2182B")
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Functional enrichment of cell-cycle execution modules"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    strip.text.y = element_text(face = "bold", size = 10.5, angle = 90),
    strip.background = element_rect(fill = "grey92", color = "grey70"),
    axis.text.x = element_text(size = 10.5, face = "bold", angle = 0, vjust = 0.5),
    axis.text.y = element_text(size = 9.6),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    plot.margin = margin(8, 12, 8, 8)
  )

ggsave(pdf_out, p, width = 8.8, height = 7.2, device = cairo_pdf)
ggsave(png_out, p, width = 8.8, height = 7.2, dpi = 300, type = "cairo", bg = "white")

cat("Saved plot:\n")
cat(" - ", pdf_out, "\n")
cat(" - ", png_out, "\n")
cat("Saved plotting table:\n")
cat(" - ", plot_csv_out, "\n")