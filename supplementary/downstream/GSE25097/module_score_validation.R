## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: UTF-8 -*-

# ============================================================
# GSE25097 external validation for K-MAD transition modules
# healthy / cirrhosis / adjacent non-tumor / tumor
#
# Outputs:
# 1. module gene coverage
# 2. sample-level module scores
# 3. group summary
# 4. Kruskal-Wallis and pairwise Wilcoxon tests
# 5. colored horizontal boxplot
# 6. unified blue-white-red group mean heatmap
# 7. colored PCA based on module scores
# 8. colored ROC curves
# 9. AUC barplot
# 10. five-module logistic ROC
# ============================================================

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(pheatmap)
  library(pROC)
})

# ============================================================
# 0. Path configuration
# ============================================================

base_dir <- file.path(PROJECT_ROOT, "runs/GSE25097"

expr_file <- file.path(base_dir, "GSE25097_gene_expression_with_symbols.csv")
sample_info_file <- file.path(base_dir, "GSE25097_sample_info.csv")
module_dir <- file.path(base_dir, "module")

outdir <- file.path(base_dir, "result", "module_score_validation_final")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

figdir <- file.path(outdir, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

cat("============================================================\n")
cat("GSE25097 K-MAD module score external validation\n")
cat("============================================================\n")
cat("Base dir:", base_dir, "\n")
cat("Expression file:", expr_file, "\n")
cat("Sample info file:", sample_info_file, "\n")
cat("Module dir:", module_dir, "\n")
cat("Output dir:", outdir, "\n\n")

# ============================================================
# 1. Global style settings
# ============================================================

group_order <- c("healthy", "cirrhosis", "non_tumor", "tumor")

group_label_map <- c(
  "healthy"    = "Healthy",
  "cirrhosis"  = "Cirrhosis",
  "non_tumor"  = "Adjacent non-tumor",
  "tumor"      = "Tumor"
)

# 与前文 CoreCYP 图保持一致：肝硬化/非肿瘤偏蓝，肿瘤偏红
group_colors <- c(
  "healthy"    = "#B8C0D9",
  "cirrhosis"  = "#66C2E0",
  "non_tumor"  = "#4DB6AC",
  "tumor"      = "#F26B5B"
)

module_order <- c(
  "Cell_cycle_execution",
  "checkpoint_brake",
  "CYP_detoxification",
  "ECM_fibrosis_invasion",
  "stress_responsive_transcription"
)

module_label_map <- c(
  "Cell_cycle_execution" = "Cell-cycle execution",
  "checkpoint_brake" = "Checkpoint-brake",
  "CYP_detoxification" = "CYP detoxification",
  "ECM_fibrosis_invasion" = "ECM/fibrosis/invasion",
  "stress_responsive_transcription" = "Stress-responsive transcription"
)

module_label_wrap_map <- c(
  "Cell_cycle_execution" = "Cell-cycle\nexecution",
  "checkpoint_brake" = "Checkpoint-\nbrake",
  "CYP_detoxification" = "CYP\ndetoxification",
  "ECM_fibrosis_invasion" = "ECM/fibrosis/\ninvasion",
  "stress_responsive_transcription" = "Stress-responsive\ntranscription"
)

# 模块颜色用于 ROC / AUC barplot
module_colors <- c(
  "Cell-cycle execution" = "#F26B5B",
  "Checkpoint-brake" = "#66C2E0",
  "CYP detoxification" = "#4DB6AC",
  "ECM/fibrosis/invasion" = "#E78AC3",
  "Stress-responsive transcription" = "#7E6148"
)

theme_kmad <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(face = "bold", color = "black"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.45),
      strip.background = element_rect(fill = "#F0F0F0", color = "grey35", linewidth = 0.45),
      strip.text = element_text(face = "bold", color = "black"),
      legend.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
}

# ============================================================
# 2. Load expression matrix
# ============================================================

expr_df <- read.csv(expr_file, check.names = FALSE, stringsAsFactors = FALSE)

if (!"gene_symbol" %in% colnames(expr_df)) {
  stop("Expression matrix must contain a gene_symbol column.")
}

expr_df <- expr_df %>%
  filter(!is.na(gene_symbol), gene_symbol != "")

# Ensure unique gene symbols
expr_df <- expr_df %>%
  group_by(gene_symbol) %>%
  summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

expr_mat <- as.data.frame(expr_df)
rownames(expr_mat) <- toupper(expr_mat$gene_symbol)
expr_mat$gene_symbol <- NULL
expr_mat <- as.matrix(expr_mat)
storage.mode(expr_mat) <- "numeric"

cat("[1] Expression matrix loaded:\n")
cat("    genes  =", nrow(expr_mat), "\n")
cat("    samples=", ncol(expr_mat), "\n\n")

# ============================================================
# 3. Load sample information
# ============================================================

sample_info <- read.csv(sample_info_file, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c("sample_id", "group")
missing_cols <- setdiff(required_cols, colnames(sample_info))
if (length(missing_cols) > 0) {
  stop("sample_info is missing required columns: ", paste(missing_cols, collapse = ", "))
}

sample_info <- sample_info %>%
  filter(sample_id %in% colnames(expr_mat))

expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]

sample_info$group <- factor(sample_info$group, levels = group_order)

cat("[2] Sample groups:\n")
print(table(sample_info$group, useNA = "ifany"))
cat("\n")

if (any(is.na(sample_info$group))) {
  warning("Some samples have groups not included in the predefined group_order.")
}

# ============================================================
# 4. Load module gene lists
# ============================================================

module_files <- list.files(module_dir, pattern = "\\.txt$", full.names = TRUE)

if (length(module_files) == 0) {
  stop("No .txt module files found in module_dir.")
}

read_module_genes <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- unlist(strsplit(x, "[,;\\s]+"))
  x <- trimws(x)
  x <- x[x != ""]
  unique(toupper(x))
}

modules <- lapply(module_files, read_module_genes)
module_names <- basename(module_files) %>%
  str_replace("\\.txt$", "") %>%
  str_replace_all("-", "_") %>%
  str_replace_all(" ", "_")

names(modules) <- module_names

# Reorder modules if all expected names are present
if (all(module_order %in% names(modules))) {
  modules <- modules[module_order]
} else {
  warning("Not all expected modules are present. Using detected module order.")
  module_order <- names(modules)
}

cat("[3] Modules loaded:\n")
for (m in names(modules)) {
  cat("   ", m, ":", length(modules[[m]]), "genes\n")
}
cat("\n")

# ============================================================
# 5. Module gene coverage
# ============================================================

coverage_df <- bind_rows(lapply(names(modules), function(m) {
  input_genes <- modules[[m]]
  detected_genes <- intersect(input_genes, rownames(expr_mat))
  missing_genes <- setdiff(input_genes, rownames(expr_mat))
  
  data.frame(
    module = m,
    module_label = module_label_map[m],
    n_input_genes = length(input_genes),
    n_detected_genes = length(detected_genes),
    coverage_ratio = length(detected_genes) / length(input_genes),
    detected_genes = paste(detected_genes, collapse = ";"),
    missing_genes = paste(missing_genes, collapse = ";"),
    stringsAsFactors = FALSE
  )
}))

write.csv(
  coverage_df,
  file.path(outdir, "GSE25097_module_gene_coverage.csv"),
  row.names = FALSE
)

cat("[4] Module gene coverage:\n")
print(coverage_df[, c("module", "n_input_genes", "n_detected_genes", "coverage_ratio")])
cat("\n")

# ============================================================
# 6. Calculate module scores
# ============================================================
# Gene-wise z-score across all samples, then module score = mean z-score of module genes.

expr_z <- t(scale(t(expr_mat)))
expr_z[is.na(expr_z)] <- 0

module_score_mat <- sapply(names(modules), function(m) {
  genes <- intersect(modules[[m]], rownames(expr_z))
  
  if (length(genes) == 0) {
    warning("Module ", m, " has no detected genes in expression matrix.")
    return(rep(NA_real_, ncol(expr_z)))
  }
  
  colMeans(expr_z[genes, , drop = FALSE], na.rm = TRUE)
})

module_score_df <- as.data.frame(module_score_mat)
module_score_df$sample_id <- rownames(module_score_df)

module_score_df <- module_score_df %>%
  left_join(sample_info, by = "sample_id") %>%
  relocate(sample_id, group)

write.csv(
  module_score_df,
  file.path(outdir, "GSE25097_module_scores.csv"),
  row.names = FALSE
)

cat("[5] Module scores calculated.\n\n")

# ============================================================
# 7. Group summary and statistical tests
# ============================================================

score_long <- module_score_df %>%
  select(sample_id, group, all_of(names(modules))) %>%
  pivot_longer(
    cols = all_of(names(modules)),
    names_to = "module",
    values_to = "module_score"
  ) %>%
  filter(!is.na(group), !is.na(module_score)) %>%
  mutate(
    module = factor(module, levels = module_order),
    module_label = factor(
      module_label_wrap_map[as.character(module)],
      levels = module_label_wrap_map[module_order]
    ),
    module_label_plain = factor(
      module_label_map[as.character(module)],
      levels = module_label_map[module_order]
    ),
    group = factor(group, levels = group_order),
    group_label = factor(
      group_label_map[as.character(group)],
      levels = group_label_map[group_order]
    )
  )

group_summary <- score_long %>%
  group_by(module, module_label_plain, group, group_label) %>%
  summarise(
    n = n(),
    mean_score = mean(module_score, na.rm = TRUE),
    median_score = median(module_score, na.rm = TRUE),
    sd_score = sd(module_score, na.rm = TRUE),
    se_score = sd_score / sqrt(n),
    .groups = "drop"
  )

write.csv(
  group_summary,
  file.path(outdir, "GSE25097_module_score_group_summary.csv"),
  row.names = FALSE
)

kw_df <- score_long %>%
  group_by(module, module_label_plain) %>%
  summarise(
    kruskal_p = kruskal.test(module_score ~ group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(kruskal_fdr = p.adjust(kruskal_p, method = "BH"))

write.csv(
  kw_df,
  file.path(outdir, "GSE25097_module_score_kruskal_test.csv"),
  row.names = FALSE
)

pairwise_list <- lapply(unique(as.character(score_long$module)), function(m) {
  df_m <- score_long %>% filter(module == m)
  comparisons <- combn(group_order, 2, simplify = FALSE)
  
  bind_rows(lapply(comparisons, function(cp) {
    g1 <- cp[1]
    g2 <- cp[2]
    
    x1 <- df_m %>% filter(group == g1) %>% pull(module_score)
    x2 <- df_m %>% filter(group == g2) %>% pull(module_score)
    
    pval <- if (length(x1) < 2 || length(x2) < 2) {
      NA_real_
    } else {
      wilcox.test(x1, x2)$p.value
    }
    
    data.frame(
      module = m,
      module_label = module_label_map[m],
      group1 = g1,
      group2 = g2,
      group1_label = group_label_map[g1],
      group2_label = group_label_map[g2],
      p_value = pval,
      median_group1 = median(x1, na.rm = TRUE),
      median_group2 = median(x2, na.rm = TRUE),
      delta_median = median(x2, na.rm = TRUE) - median(x1, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }))
})

pairwise_df <- bind_rows(pairwise_list) %>%
  group_by(module) %>%
  mutate(fdr_within_module = p.adjust(p_value, method = "BH")) %>%
  ungroup()

write.csv(
  pairwise_df,
  file.path(outdir, "GSE25097_module_score_pairwise_wilcoxon.csv"),
  row.names = FALSE
)

cat("[6] Group summary and statistical tests saved.\n\n")

# ============================================================
# 8. Figure 1: horizontal colored boxplot
# ============================================================

p_box <- ggplot(score_long, aes(x = group_label, y = module_score, fill = group)) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.62,
    linewidth = 0.55,
    alpha = 0.86,
    color = "black"
  ) +
  geom_jitter(
    aes(color = group),
    width = 0.15,
    size = 0.62,
    alpha = 0.42,
    show.legend = FALSE
  ) +
  facet_wrap(~ module_label, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  labs(
    x = NULL,
    y = "Module score"
  ) +
  theme_kmad(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1, color = "black"),
    axis.title.y = element_text(face = "bold", size = 12),
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(
  file.path(figdir, "Fig10A_GSE25097_module_score_boxplot.pdf"),
  p_box,
  width = 17,
  height = 4.4
)

ggsave(
  file.path(figdir, "Fig10A_GSE25097_module_score_boxplot.png"),
  p_box,
  width = 17,
  height = 4.4,
  dpi = 300
)

cat("[7] Boxplot saved.\n\n")

# ============================================================
# 9. Figure 2: unified group mean heatmap
# ============================================================

heat_df <- group_summary %>%
  mutate(
    module = factor(as.character(module), levels = module_order),
    group = factor(as.character(group), levels = group_order)
  ) %>%
  arrange(module, group) %>%
  select(module, group, mean_score) %>%
  pivot_wider(names_from = group, values_from = mean_score)

heat_mat <- as.data.frame(heat_df)
rownames(heat_mat) <- as.character(heat_mat$module)
heat_mat$module <- NULL
heat_mat <- as.matrix(heat_mat)

heat_mat <- heat_mat[module_order, group_order, drop = FALSE]
rownames(heat_mat) <- module_label_map[rownames(heat_mat)]
colnames(heat_mat) <- group_label_map[colnames(heat_mat)]

# 与全文相关性/表达热图统一：蓝-白-红
heat_colors <- colorRampPalette(c("#4575B4", "white", "#D73027"))(100)

# module score 以 0 为中心对称显示
lim <- max(abs(heat_mat), na.rm = TRUE)
breaks <- seq(-lim, lim, length.out = 101)

pdf(
  file.path(figdir, "Fig10B_GSE25097_module_score_group_mean_heatmap.pdf"),
  width = 7.2,
  height = 4.8
)

pheatmap(
  mat = heat_mat,
  color = heat_colors,
  breaks = breaks,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "none",
  border_color = "white",
  fontsize = 11,
  fontsize_row = 11,
  fontsize_col = 11,
  angle_col = 45,
  main = "",
  treeheight_row = 40,
  treeheight_col = 0
)

dev.off()

png(
  file.path(figdir, "Fig10B_GSE25097_module_score_group_mean_heatmap.png"),
  width = 2200,
  height = 1450,
  res = 300,
  type = "cairo"
)

pheatmap(
  mat = heat_mat,
  color = heat_colors,
  breaks = breaks,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  scale = "none",
  border_color = "white",
  fontsize = 11,
  fontsize_row = 11,
  fontsize_col = 11,
  angle_col = 45,
  main = "",
  treeheight_row = 40,
  treeheight_col = 0
)

dev.off()

cat("[8] Heatmap saved.\n\n")

# ============================================================
# 10. Figure 3: PCA based on module scores
# ============================================================

pca_input <- module_score_df %>%
  select(all_of(names(modules))) %>%
  as.data.frame()

rownames(pca_input) <- module_score_df$sample_id
pca_input <- pca_input[complete.cases(pca_input), , drop = FALSE]

pca_res <- prcomp(pca_input, center = TRUE, scale. = TRUE)

pca_df <- as.data.frame(pca_res$x[, 1:2, drop = FALSE])
pca_df$sample_id <- rownames(pca_df)

pca_df <- pca_df %>%
  left_join(sample_info, by = "sample_id") %>%
  mutate(
    group = factor(group, levels = group_order),
    group_label = factor(
      group_label_map[as.character(group)],
      levels = group_label_map[group_order]
    )
  )

var_explained <- summary(pca_res)$importance[2, 1:2] * 100

write.csv(
  pca_df,
  file.path(outdir, "GSE25097_module_score_PCA_coordinates.csv"),
  row.names = FALSE
)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group, shape = group_label)) +
  geom_point(size = 2.4, alpha = 0.82) +
  stat_ellipse(
    aes(group = group, color = group),
    type = "norm",
    linetype = 2,
    linewidth = 0.55,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = group_colors,
    breaks = group_order,
    labels = group_label_map[group_order]
  ) +
  labs(
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    color = "Group",
    shape = "Group"
  ) +
  theme_kmad(base_size = 12) +
  theme(
    legend.position = "right"
  )

ggsave(
  file.path(figdir, "Fig10C_GSE25097_module_score_PCA.pdf"),
  p_pca,
  width = 7,
  height = 6
)

ggsave(
  file.path(figdir, "Fig10C_GSE25097_module_score_PCA.png"),
  p_pca,
  width = 7,
  height = 6,
  dpi = 300
)

cat("[9] PCA saved.\n\n")

# ============================================================
# 11. ROC: tumor vs all non-tumor states
# ============================================================

roc_df <- module_score_df %>%
  filter(!is.na(group)) %>%
  mutate(
    tumor_binary = ifelse(group == "tumor", 1, 0)
  )

roc_summary <- bind_rows(lapply(names(modules), function(m) {
  df <- roc_df %>%
    select(tumor_binary, all_of(m)) %>%
    filter(!is.na(.data[[m]]))
  
  roc_obj <- roc(
    response = df$tumor_binary,
    predictor = df[[m]],
    quiet = TRUE,
    direction = "auto"
  )
  
  data.frame(
    module = m,
    module_label = module_label_map[m],
    comparison = "tumor_vs_all_non_tumor_states",
    auc = as.numeric(auc(roc_obj)),
    stringsAsFactors = FALSE
  )
}))

write.csv(
  roc_summary,
  file.path(outdir, "GSE25097_ROC_tumor_vs_all_nontumor_summary.csv"),
  row.names = FALSE
)

roc_plot_df <- bind_rows(lapply(names(modules), function(m) {
  df <- roc_df %>%
    select(tumor_binary, all_of(m)) %>%
    filter(!is.na(.data[[m]]))
  
  roc_obj <- roc(
    response = df$tumor_binary,
    predictor = df[[m]],
    quiet = TRUE,
    direction = "auto"
  )
  
  auc_val <- as.numeric(auc(roc_obj))
  label_text <- paste0(module_label_map[m], " (AUC=", sprintf("%.3f", auc_val), ")")
  
  data.frame(
    fpr = 1 - roc_obj$specificities,
    sensitivity = roc_obj$sensitivities,
    module = m,
    module_label = module_label_map[m],
    label = label_text,
    auc = auc_val,
    stringsAsFactors = FALSE
  )
}))

roc_label_order <- roc_summary %>%
  mutate(
    module = factor(module, levels = module_order),
    label = paste0(module_label, " (AUC=", sprintf("%.3f", auc), ")")
  ) %>%
  arrange(module) %>%
  pull(label)

roc_plot_df$label <- factor(roc_plot_df$label, levels = roc_label_order)

roc_label_colors <- setNames(
  module_colors[module_label_map[module_order]],
  roc_label_order
)

p_roc <- ggplot(roc_plot_df, aes(x = fpr, y = sensitivity, color = label)) +
  geom_line(linewidth = 1.05) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    linewidth = 0.45,
    color = "grey55"
  ) +
  scale_color_manual(values = roc_label_colors) +
  coord_equal() +
  labs(
    x = "False positive rate",
    y = "True positive rate",
    color = "Module"
  ) +
  theme_kmad(base_size = 12) +
  theme(
    legend.position = "right"
  )

ggsave(
  file.path(figdir, "Fig10D_GSE25097_module_ROC_curves.pdf"),
  p_roc,
  width = 8.2,
  height = 6.2
)

ggsave(
  file.path(figdir, "Fig10D_GSE25097_module_ROC_curves.png"),
  p_roc,
  width = 8.2,
  height = 6.2,
  dpi = 300
)

cat("[10] ROC curves saved.\n\n")

# ============================================================
# 12. Figure 5: AUC barplot
# ============================================================

auc_bar_df <- roc_summary %>%
  mutate(
    module_label = factor(module_label, levels = module_label_map[module_order])
  ) %>%
  arrange(desc(auc))

p_auc <- ggplot(auc_bar_df, aes(x = reorder(module_label, auc), y = auc, fill = module_label)) +
  geom_col(width = 0.68, color = "black", linewidth = 0.35, alpha = 0.88) +
  geom_text(
    aes(label = sprintf("%.3f", auc)),
    hjust = -0.12,
    size = 3.6
  ) +
  coord_flip() +
  scale_fill_manual(values = module_colors) +
  scale_y_continuous(
    limits = c(0, 1.05),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    x = NULL,
    y = "AUC"
  ) +
  theme_kmad(base_size = 12) +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank()
  )

ggsave(
  file.path(figdir, "Fig10E_GSE25097_module_AUC_barplot.pdf"),
  p_auc,
  width = 7.2,
  height = 4.8
)

ggsave(
  file.path(figdir, "Fig10E_GSE25097_module_AUC_barplot.png"),
  p_auc,
  width = 7.2,
  height = 4.8,
  dpi = 300
)

cat("[11] AUC barplot saved.\n\n")

# ============================================================
# 13. Five-module logistic regression and red ROC
# ============================================================

logit_df <- roc_df %>%
  select(tumor_binary, all_of(names(modules))) %>%
  filter(complete.cases(.))

if (length(unique(logit_df$tumor_binary)) == 2 && nrow(logit_df) > 20) {
  
  formula_text <- paste("tumor_binary ~", paste(names(modules), collapse = " + "))
  fit <- glm(as.formula(formula_text), data = logit_df, family = binomial())
  pred <- predict(fit, type = "response")
  
  roc_fit <- roc(logit_df$tumor_binary, pred, quiet = TRUE)
  auc_fit <- as.numeric(auc(roc_fit))
  
  logistic_summary <- data.frame(
    model = "five_module_logistic_model",
    comparison = "tumor_vs_all_non_tumor_states",
    auc = auc_fit,
    n_samples = nrow(logit_df),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    logistic_summary,
    file.path(outdir, "GSE25097_five_module_logistic_ROC_summary.csv"),
    row.names = FALSE
  )
  
  sink(file.path(outdir, "GSE25097_five_module_logistic_model_summary.txt"))
  print(summary(fit))
  sink()
  
  roc_fit_df <- data.frame(
    fpr = 1 - roc_fit$specificities,
    sensitivity = roc_fit$sensitivities
  )
  
  p_logit_roc <- ggplot(roc_fit_df, aes(x = fpr, y = sensitivity)) +
    geom_line(color = "#F26B5B", linewidth = 1.2) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = 2,
      linewidth = 0.45,
      color = "grey55"
    ) +
    coord_equal() +
    annotate(
      "text",
      x = 0.62,
      y = 0.18,
      label = paste0("AUC = ", sprintf("%.3f", auc_fit)),
      size = 5,
      fontface = "bold",
      color = "#F26B5B"
    ) +
    labs(
      x = "False positive rate",
      y = "True positive rate"
    ) +
    theme_kmad(base_size = 12)
  
  ggsave(
    file.path(figdir, "Fig10F_GSE25097_five_module_logistic_ROC.pdf"),
    p_logit_roc,
    width = 5.6,
    height = 5.2
  )
  
  ggsave(
    file.path(figdir, "Fig10F_GSE25097_five_module_logistic_ROC.png"),
    p_logit_roc,
    width = 5.6,
    height = 5.2,
    dpi = 300
  )
  
  cat("[12] Five-module logistic model saved. AUC =", auc_fit, "\n\n")
  
} else {
  warning("Logistic model skipped because binary labels or sample size are insufficient.")
}

# ============================================================
# 14. Save compact summary table for manuscript
# ============================================================

manuscript_summary <- coverage_df %>%
  select(module, module_label, n_input_genes, n_detected_genes, coverage_ratio) %>%
  left_join(
    kw_df %>% select(module, kruskal_p, kruskal_fdr),
    by = "module"
  ) %>%
  left_join(
    roc_summary %>% select(module, auc),
    by = "module"
  ) %>%
  arrange(factor(module, levels = module_order))

write.csv(
  manuscript_summary,
  file.path(outdir, "GSE25097_module_validation_summary_for_manuscript.csv"),
  row.names = FALSE
)

cat("============================================================\n")
cat("✅ GSE25097 module score validation completed!\n")
cat("Results saved to:\n")
cat(outdir, "\n")
cat("Figures saved to:\n")
cat(figdir, "\n")
cat("============================================================\n")