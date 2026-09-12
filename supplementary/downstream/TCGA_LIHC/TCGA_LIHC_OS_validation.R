## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: UTF-8 -*-

# ============================================================
# TCGA-LIHC independent validation for K-MAD modules
#
# Analyses:
# 1. Tumor-only OS Cox for all K-MAD module scores
# 2. Tumor-only OS KM for selected modules and genes
# 3. Tumor vs normal expression comparison for modules and genes
#
# Input:
#   TCGA_LIHC_expression_final.rds
#   TCGA_LIHC_group.rds
#   LIHC_clinicalMatrix
#   module/*.txt
# ============================================================

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(survival)
})

# ============================================================
# 0. Path configuration
# ============================================================

tcga_dir <- file.path(PROJECT_ROOT, "LIHC/data/TCGA-LIHC"
base_dir <- file.path(PROJECT_ROOT, "runs/TCGA_LIHC_verify"

module_dir <- file.path(base_dir, "module")

expr_rds <- file.path(tcga_dir, "TCGA_LIHC_expression_final.rds")
group_rds <- file.path(tcga_dir, "TCGA_LIHC_group.rds")
clinical_file <- file.path(tcga_dir, "LIHC_clinicalMatrix")

outdir <- file.path(base_dir, "result", "OS_validation")
figdir <- file.path(outdir, "figures")
km_dir <- file.path(figdir, "KM_curves")
box_dir <- file.path(figdir, "tumor_normal_boxplots")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(km_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(box_dir, recursive = TRUE, showWarnings = FALSE)

cat("============================================================\n")
cat("TCGA-LIHC K-MAD module/gene OS validation\n")
cat("============================================================\n")
cat("Expression:", expr_rds, "\n")
cat("Clinical:", clinical_file, "\n")
cat("Module dir:", module_dir, "\n")
cat("Output:", outdir, "\n\n")

if (!file.exists(expr_rds)) stop("Expression RDS not found: ", expr_rds)
if (!file.exists(group_rds)) stop("Group RDS not found: ", group_rds)
if (!file.exists(clinical_file)) stop("Clinical file not found: ", clinical_file)
if (!dir.exists(module_dir)) stop("Module dir not found: ", module_dir)

# ============================================================
# 1. Style
# ============================================================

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

group_colors <- c(
  "Low" = "#66C2E0",
  "High" = "#F26B5B"
)

tn_colors <- c(
  "Normal" = "#66C2E0",
  "Tumor" = "#F26B5B"
)

risk_color <- "#F26B5B"
protective_color <- "#4DB6AC"
neutral_color <- "grey60"

# ============================================================
# 2. Helper functions
# ============================================================

sanitize_module_name <- function(x) {
  x <- str_replace(x, "\\.txt$", "")
  x <- str_replace_all(x, "[^A-Za-z0-9]+", "_")
  x <- str_replace_all(x, "_+", "_")
  x <- str_replace_all(x, "^_|_$", "")
  x
}

parse_module_label <- function(file_base) {
  x <- str_replace(file_base, "\\.txt$", "")
  x <- str_replace_all(x, "_", " ")
  x
}

read_module_genes <- function(f) {
  x <- readLines(f, warn = FALSE)
  x <- unlist(strsplit(x, "[,;\\s]+"))
  x <- trimws(x)
  x <- x[x != ""]
  unique(toupper(x))
}

make_km_data <- function(fit) {
  s <- summary(fit)
  
  if (length(s$time) == 0) {
    return(data.frame())
  }
  
  if (!is.null(s$strata)) {
    strata_vec <- rep(names(s$strata), times = as.integer(s$strata))
  } else {
    strata_vec <- rep("All", length(s$time))
  }
  
  if (length(strata_vec) != length(s$time)) {
    strata_vec <- rep("All", length(s$time))
  }
  
  data.frame(
    time = s$time,
    surv = s$surv,
    lower = s$lower,
    upper = s$upper,
    strata = strata_vec,
    stringsAsFactors = FALSE
  )
}

safe_cox <- function(df, value_col, time_col = "OS_time", status_col = "OS_status") {
  df2 <- df %>%
    select(all_of(c(time_col, status_col, value_col))) %>%
    filter(
      !is.na(.data[[time_col]]),
      !is.na(.data[[status_col]]),
      !is.na(.data[[value_col]]),
      .data[[time_col]] > 0
    )
  
  if (nrow(df2) < 20 ||
      length(unique(df2[[status_col]])) < 2 ||
      sd(df2[[value_col]], na.rm = TRUE) == 0) {
    return(c(
      n = nrow(df2),
      events = sum(df2[[status_col]] == 1, na.rm = TRUE),
      HR = NA,
      CI_lower = NA,
      CI_upper = NA,
      p_value = NA
    ))
  }
  
  df2$value_z <- as.numeric(scale(df2[[value_col]]))
  
  fit <- tryCatch(
    coxph(Surv(df2[[time_col]], df2[[status_col]]) ~ value_z, data = df2),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(c(
      n = nrow(df2),
      events = sum(df2[[status_col]] == 1, na.rm = TRUE),
      HR = NA,
      CI_lower = NA,
      CI_upper = NA,
      p_value = NA
    ))
  }
  
  s <- summary(fit)
  
  c(
    n = nrow(df2),
    events = sum(df2[[status_col]] == 1, na.rm = TRUE),
    HR = s$coefficients[1, "exp(coef)"],
    CI_lower = s$conf.int[1, "lower .95"],
    CI_upper = s$conf.int[1, "upper .95"],
    p_value = s$coefficients[1, "Pr(>|z|)"]
  )
}

plot_km_value <- function(df, value_col, label, prefix, time_col = "OS_time", status_col = "OS_status") {
  df2 <- df %>%
    select(sample_id, all_of(c(time_col, status_col, value_col))) %>%
    filter(
      !is.na(.data[[time_col]]),
      !is.na(.data[[status_col]]),
      !is.na(.data[[value_col]]),
      .data[[time_col]] > 0
    )
  
  if (nrow(df2) < 20 || length(unique(df2[[status_col]])) < 2) {
    warning("Skipping KM: ", label)
    return(NULL)
  }
  
  cutoff <- median(df2[[value_col]], na.rm = TRUE)
  
  df2 <- df2 %>%
    mutate(
      value_group = ifelse(.data[[value_col]] >= cutoff, "High", "Low"),
      value_group = factor(value_group, levels = c("Low", "High"))
    )
  
  surv_obj <- Surv(df2[[time_col]], df2[[status_col]])
  fit <- survfit(surv_obj ~ value_group, data = df2)
  logrank <- survdiff(surv_obj ~ value_group, data = df2)
  p_lr <- 1 - pchisq(logrank$chisq, df = length(logrank$n) - 1)
  
  km_df <- make_km_data(fit)
  
  if (nrow(km_df) == 0) return(NULL)
  
  km_df <- km_df %>%
    mutate(
      value_group = str_replace(strata, "value_group=", ""),
      value_group = factor(value_group, levels = c("Low", "High"))
    )
  
  p <- ggplot(km_df, aes(x = time, y = surv, color = value_group)) +
    geom_step(linewidth = 1.05) +
    scale_color_manual(values = group_colors, drop = FALSE) +
    labs(
      x = "Overall survival time (days)",
      y = "Overall survival probability",
      color = label,
      title = label
    ) +
    annotate(
      "text",
      x = max(df2[[time_col]], na.rm = TRUE) * 0.58,
      y = 0.18,
      label = paste0("Log-rank P = ", signif(p_lr, 3)),
      size = 4
    ) +
    theme_kmad(base_size = 12)
  
  safe_label <- str_replace_all(prefix, "[^A-Za-z0-9_]+", "_")
  
  ggsave(
    file.path(km_dir, paste0("KM_OS_", safe_label, ".pdf")),
    p,
    width = 5.8,
    height = 5.0
  )
  
  ggsave(
    file.path(km_dir, paste0("KM_OS_", safe_label, ".png")),
    p,
    width = 5.8,
    height = 5.0,
    dpi = 300
  )
  
  data.frame(
    feature = prefix,
    label = label,
    n = nrow(df2),
    events = sum(df2[[status_col]] == 1, na.rm = TRUE),
    n_low = sum(df2$value_group == "Low"),
    n_high = sum(df2$value_group == "High"),
    events_low = sum(df2[[status_col]][df2$value_group == "Low"] == 1, na.rm = TRUE),
    events_high = sum(df2[[status_col]][df2$value_group == "High"] == 1, na.rm = TRUE),
    cutoff = cutoff,
    logrank_p = p_lr,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 3. Load expression, group, clinical
# ============================================================

cat("[1] Loading TCGA-LIHC data...\n")

expr <- readRDS(expr_rds)
group <- readRDS(group_rds)
clin <- read.delim(clinical_file, check.names = FALSE, stringsAsFactors = FALSE)

expr <- as.matrix(expr)
rownames(expr) <- toupper(rownames(expr))
storage.mode(expr) <- "numeric"

cat("Expression matrix:", nrow(expr), "genes ×", ncol(expr), "samples\n")
cat("Group table:\n")
print(table(group))
cat("Clinical table:", dim(clin), "\n\n")

if (length(group) != ncol(expr)) {
  stop("Length of group does not match expression sample number.")
}

sample_group <- data.frame(
  sample_id = colnames(expr),
  group = as.character(group),
  stringsAsFactors = FALSE
)

# Match clinical
common_samples <- intersect(colnames(expr), clin$sampleID)

cat("Expression-clinical matched samples:", length(common_samples), "\n\n")

expr <- expr[, common_samples, drop = FALSE]
sample_group <- sample_group %>%
  filter(sample_id %in% common_samples) %>%
  arrange(match(sample_id, colnames(expr)))

clin <- clin %>%
  filter(sampleID %in% common_samples) %>%
  arrange(match(sampleID, colnames(expr)))

if (!all(colnames(expr) == clin$sampleID)) {
  stop("Sample order mismatch between expression and clinical.")
}

# ============================================================
# 4. Build OS clinical table
# ============================================================

cat("[2] Building OS table...\n")

clin_os <- clin %>%
  mutate(
    days_to_death_num = suppressWarnings(as.numeric(days_to_death)),
    days_to_last_followup_num = suppressWarnings(as.numeric(days_to_last_followup)),
    OS_time = ifelse(!is.na(days_to_death_num), days_to_death_num, days_to_last_followup_num),
    OS_status = ifelse(vital_status == "DECEASED", 1, 0),
    sample_type_id_num = suppressWarnings(as.numeric(sample_type_id))
  ) %>%
  transmute(
    sample_id = sampleID,
    patient_id = `_PATIENT`,
    sample_type = sample_type,
    sample_type_id = sample_type_id_num,
    vital_status = vital_status,
    OS_time = OS_time,
    OS_status = OS_status
  ) %>%
  left_join(sample_group, by = "sample_id")

write.csv(
  clin_os,
  file.path(outdir, "TCGA_LIHC_clinical_OS_matched.csv"),
  row.names = FALSE
)

cat("OS table summary:\n")
cat("All matched samples:", nrow(clin_os), "\n")
cat("Sample type:\n")
print(table(clin_os$sample_type, useNA = "ifany"))
cat("Group:\n")
print(table(clin_os$group, useNA = "ifany"))
cat("OS complete:", sum(!is.na(clin_os$OS_time) & !is.na(clin_os$OS_status) & clin_os$OS_time > 0), "\n")
cat("Deaths:", sum(clin_os$OS_status == 1, na.rm = TRUE), "\n\n")

# Tumor-only cohort for survival
tumor_samples <- clin_os %>%
  filter(
    group == "Tumor",
    sample_type == "Primary Tumor",
    !is.na(OS_time),
    !is.na(OS_status),
    OS_time > 0
  )

cat("Tumor-only OS cohort:", nrow(tumor_samples), "\n")
cat("Death events:", sum(tumor_samples$OS_status == 1), "\n\n")

write.csv(
  tumor_samples,
  file.path(outdir, "TCGA_LIHC_primary_tumor_OS_samples.csv"),
  row.names = FALSE
)

# ============================================================
# 5. Load modules and calculate coverage/scores
# ============================================================

cat("[3] Loading K-MAD modules...\n")

module_files <- list.files(module_dir, pattern = "\\.txt$", full.names = TRUE)

if (length(module_files) == 0) {
  stop("No module txt files found in: ", module_dir)
}

module_file_base <- basename(module_files)
module_names <- make.unique(sanitize_module_name(module_file_base))
module_labels <- sapply(module_file_base, parse_module_label)
names(module_labels) <- module_names

modules <- lapply(module_files, read_module_genes)
names(modules) <- module_names

module_manifest <- data.frame(
  module = module_names,
  module_label = unname(module_labels[module_names]),
  module_file = module_file_base,
  n_input_genes = sapply(modules, length),
  stringsAsFactors = FALSE
)

write.csv(
  module_manifest,
  file.path(outdir, "TCGA_LIHC_module_manifest.csv"),
  row.names = FALSE
)

print(module_manifest)

cat("\n[4] Calculating module coverage and scores...\n")

expr_z <- t(scale(t(expr)))
expr_z[is.na(expr_z)] <- 0

coverage_df <- bind_rows(lapply(names(modules), function(m) {
  detected <- intersect(modules[[m]], rownames(expr_z))
  missing <- setdiff(modules[[m]], rownames(expr_z))
  
  data.frame(
    module = m,
    module_label = module_labels[m],
    n_input_genes = length(modules[[m]]),
    n_detected_genes = length(detected),
    coverage_ratio = length(detected) / length(modules[[m]]),
    detected_genes = paste(detected, collapse = ";"),
    missing_genes = paste(missing, collapse = ";"),
    stringsAsFactors = FALSE
  )
}))

write.csv(
  coverage_df,
  file.path(outdir, "TCGA_LIHC_module_gene_coverage.csv"),
  row.names = FALSE
)

print(coverage_df[, c("module_label", "n_input_genes", "n_detected_genes", "coverage_ratio")])

module_score_mat <- sapply(names(modules), function(m) {
  genes <- intersect(modules[[m]], rownames(expr_z))
  if (length(genes) == 0) return(rep(NA_real_, ncol(expr_z)))
  colMeans(expr_z[genes, , drop = FALSE], na.rm = TRUE)
})

module_score_df <- as.data.frame(module_score_mat)
module_score_df$sample_id <- rownames(module_score_df)

module_score_df <- module_score_df %>%
  left_join(clin_os, by = "sample_id") %>%
  relocate(sample_id)

write.csv(
  module_score_df,
  file.path(outdir, "TCGA_LIHC_module_scores_with_clinical.csv"),
  row.names = FALSE
)

# ============================================================
# 6. Module-level OS Cox in primary tumor
# ============================================================

cat("\n[5] Running module-level OS Cox in primary tumor samples...\n")

tumor_score_df <- module_score_df %>%
  filter(sample_id %in% tumor_samples$sample_id)

module_os_cox <- bind_rows(lapply(names(modules), function(m) {
  res <- safe_cox(tumor_score_df, value_col = m)
  
  data.frame(
    module = m,
    module_label = module_labels[m],
    n = as.numeric(res["n"]),
    events = as.numeric(res["events"]),
    HR = as.numeric(res["HR"]),
    CI_lower = as.numeric(res["CI_lower"]),
    CI_upper = as.numeric(res["CI_upper"]),
    p_value = as.numeric(res["p_value"]),
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    direction = case_when(
      is.na(HR) ~ NA_character_,
      HR > 1 ~ "risk",
      HR < 1 ~ "protective",
      TRUE ~ "neutral"
    )
  ) %>%
  arrange(p_value)

write.csv(
  module_os_cox,
  file.path(outdir, "TCGA_LIHC_module_score_OS_Cox_summary.csv"),
  row.names = FALSE
)

print(module_os_cox)

# Cox forest plot
forest_df <- module_os_cox %>%
  filter(!is.na(HR), !is.na(CI_lower), !is.na(CI_upper)) %>%
  mutate(module_label = factor(module_label, levels = rev(module_label)))

p_forest <- ggplot(forest_df, aes(x = HR, y = module_label)) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey50", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.18, linewidth = 0.6, color = "grey30") +
  geom_point(aes(color = direction), size = 3.0) +
  scale_color_manual(values = c("risk" = risk_color, "protective" = protective_color, "neutral" = neutral_color)) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio per 1 SD increase in module score",
    y = NULL,
    color = NULL
  ) +
  theme_kmad(base_size = 11) +
  theme(panel.grid.major.y = element_blank())

ggsave(
  file.path(figdir, "TCGA_LIHC_module_score_OS_Cox_forestplot.pdf"),
  p_forest,
  width = 8.5,
  height = 6.4
)

ggsave(
  file.path(figdir, "TCGA_LIHC_module_score_OS_Cox_forestplot.png"),
  p_forest,
  width = 8.5,
  height = 6.4,
  dpi = 300
)

# ============================================================
# 7. Selected module/gene OS KM and Cox
# ============================================================

cat("\n[6] Running selected module/gene OS KM and Cox...\n")

selected_modules <- c("Leiden_r1_5_Module_6", "Leiden_r1_5_Module_2")
selected_modules <- selected_modules[selected_modules %in% names(modules)]

selected_genes <- c(
  "IGFALS", "GHR", "IGF1", "IGF2",
  "CXCR4", "CCL19", "CCL2",
  "CYP7A1", "GSTA2", "CYP3A7"
)

selected_genes <- selected_genes[selected_genes %in% rownames(expr_z)]

# Selected module KM
module_km_summary <- bind_rows(lapply(selected_modules, function(m) {
  cat("  Module KM:", module_labels[m], "\n")
  plot_km_value(
    df = tumor_score_df,
    value_col = m,
    label = module_labels[m],
    prefix = m
  )
}))

if (!is.null(module_km_summary) && nrow(module_km_summary) > 0) {
  write.csv(
    module_km_summary,
    file.path(outdir, "TCGA_LIHC_selected_module_OS_KM_summary.csv"),
    row.names = FALSE
  )
  print(module_km_summary)
}

# Build gene expression table for tumor samples
gene_expr_df <- as.data.frame(t(expr_z[selected_genes, tumor_samples$sample_id, drop = FALSE]))
gene_expr_df$sample_id <- rownames(gene_expr_df)

gene_os_df <- tumor_samples %>%
  left_join(gene_expr_df, by = "sample_id")

gene_os_cox <- bind_rows(lapply(selected_genes, function(g) {
  res <- safe_cox(gene_os_df, value_col = g)
  
  data.frame(
    gene = g,
    n = as.numeric(res["n"]),
    events = as.numeric(res["events"]),
    HR = as.numeric(res["HR"]),
    CI_lower = as.numeric(res["CI_lower"]),
    CI_upper = as.numeric(res["CI_upper"]),
    p_value = as.numeric(res["p_value"]),
    stringsAsFactors = FALSE
  )
})) %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    direction = case_when(
      HR > 1 ~ "risk",
      HR < 1 ~ "protective",
      TRUE ~ "neutral"
    )
  ) %>%
  arrange(p_value)

write.csv(
  gene_os_cox,
  file.path(outdir, "TCGA_LIHC_selected_gene_OS_Cox_summary.csv"),
  row.names = FALSE
)

print(gene_os_cox)

gene_km_summary <- bind_rows(lapply(selected_genes, function(g) {
  cat("  Gene KM:", g, "\n")
  plot_km_value(
    df = gene_os_df,
    value_col = g,
    label = g,
    prefix = paste0("gene_", g)
  )
}))

if (!is.null(gene_km_summary) && nrow(gene_km_summary) > 0) {
  gene_km_summary <- gene_km_summary %>%
    left_join(gene_os_cox, by = c("feature" = "gene"))
  
  write.csv(
    gene_km_summary,
    file.path(outdir, "TCGA_LIHC_selected_gene_OS_KM_summary.csv"),
    row.names = FALSE
  )
  
  print(gene_km_summary)
}

# ============================================================
# 8. Tumor vs normal comparison for selected modules and genes
# ============================================================

cat("\n[7] Tumor vs normal expression comparison...\n")

tn_samples <- clin_os %>%
  filter(group %in% c("Tumor", "Normal")) %>%
  filter(sample_id %in% module_score_df$sample_id)

tn_score_df <- module_score_df %>%
  filter(sample_id %in% tn_samples$sample_id) %>%
  mutate(group = factor(group, levels = c("Normal", "Tumor")))

# Module tumor-normal test
selected_modules_for_box <- selected_modules
if (length(selected_modules_for_box) == 0) {
  selected_modules_for_box <- names(modules)[1:min(2, length(modules))]
}

module_tn_long <- tn_score_df %>%
  select(sample_id, group, all_of(selected_modules_for_box)) %>%
  pivot_longer(
    cols = all_of(selected_modules_for_box),
    names_to = "module",
    values_to = "score"
  ) %>%
  mutate(module_label = module_labels[module])

module_tn_test <- module_tn_long %>%
  group_by(module, module_label) %>%
  summarise(
    n_normal = sum(group == "Normal"),
    n_tumor = sum(group == "Tumor"),
    median_normal = median(score[group == "Normal"], na.rm = TRUE),
    median_tumor = median(score[group == "Tumor"], na.rm = TRUE),
    delta_median = median_tumor - median_normal,
    wilcox_p = wilcox.test(score ~ group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(FDR = p.adjust(wilcox_p, method = "BH"))

write.csv(
  module_tn_test,
  file.path(outdir, "TCGA_LIHC_selected_module_tumor_vs_normal_summary.csv"),
  row.names = FALSE
)

p_module_box <- ggplot(module_tn_long, aes(x = group, y = score, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.86, color = "black") +
  geom_jitter(aes(color = group), width = 0.14, size = 0.6, alpha = 0.45, show.legend = FALSE) +
  facet_wrap(~ module_label, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = tn_colors) +
  scale_color_manual(values = tn_colors) +
  labs(x = NULL, y = "Module score", fill = NULL) +
  theme_kmad(base_size = 11) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank()
  )

ggsave(
  file.path(box_dir, "TCGA_LIHC_selected_module_tumor_vs_normal_boxplot.pdf"),
  p_module_box,
  width = 8.5,
  height = 4.4
)

ggsave(
  file.path(box_dir, "TCGA_LIHC_selected_module_tumor_vs_normal_boxplot.png"),
  p_module_box,
  width = 8.5,
  height = 4.4,
  dpi = 300
)

# Gene tumor-normal
selected_genes_tn <- selected_genes[selected_genes %in% rownames(expr_z)]

gene_tn_expr <- as.data.frame(t(expr_z[selected_genes_tn, tn_samples$sample_id, drop = FALSE]))
gene_tn_expr$sample_id <- rownames(gene_tn_expr)

gene_tn_df <- tn_samples %>%
  select(sample_id, group) %>%
  left_join(gene_tn_expr, by = "sample_id") %>%
  mutate(group = factor(group, levels = c("Normal", "Tumor")))

gene_tn_long <- gene_tn_df %>%
  pivot_longer(
    cols = all_of(selected_genes_tn),
    names_to = "gene",
    values_to = "expr"
  )

gene_tn_test <- gene_tn_long %>%
  group_by(gene) %>%
  summarise(
    n_normal = sum(group == "Normal"),
    n_tumor = sum(group == "Tumor"),
    median_normal = median(expr[group == "Normal"], na.rm = TRUE),
    median_tumor = median(expr[group == "Tumor"], na.rm = TRUE),
    delta_median = median_tumor - median_normal,
    wilcox_p = wilcox.test(expr ~ group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(FDR = p.adjust(wilcox_p, method = "BH")) %>%
  arrange(wilcox_p)

write.csv(
  gene_tn_test,
  file.path(outdir, "TCGA_LIHC_selected_gene_tumor_vs_normal_summary.csv"),
  row.names = FALSE
)

p_gene_box <- ggplot(gene_tn_long, aes(x = group, y = expr, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, alpha = 0.86, color = "black") +
  geom_jitter(aes(color = group), width = 0.14, size = 0.45, alpha = 0.40, show.legend = FALSE) +
  facet_wrap(~ gene, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = tn_colors) +
  scale_color_manual(values = tn_colors) +
  labs(x = NULL, y = "Gene expression z-score", fill = NULL) +
  theme_kmad(base_size = 10) +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank()
  )

ggsave(
  file.path(box_dir, "TCGA_LIHC_selected_gene_tumor_vs_normal_boxplot.pdf"),
  p_gene_box,
  width = 12,
  height = 7.2
)

ggsave(
  file.path(box_dir, "TCGA_LIHC_selected_gene_tumor_vs_normal_boxplot.png"),
  p_gene_box,
  width = 12,
  height = 7.2,
  dpi = 300
)

# ============================================================
# 9. Final manuscript summary
# ============================================================

cat("\n[8] Saving final manuscript summary...\n")

final_summary <- coverage_df %>%
  select(module, module_label, n_input_genes, n_detected_genes, coverage_ratio) %>%
  left_join(
    module_os_cox %>%
      select(module, OS_n = n, OS_events = events, OS_HR = HR, OS_CI_lower = CI_lower,
             OS_CI_upper = CI_upper, OS_cox_p = p_value, OS_cox_FDR = FDR, OS_direction = direction),
    by = "module"
  ) %>%
  arrange(OS_cox_p)

write.csv(
  final_summary,
  file.path(outdir, "TCGA_LIHC_module_OS_validation_summary_for_manuscript.csv"),
  row.names = FALSE
)

print(final_summary)

cat("============================================================\n")
cat("✅ TCGA-LIHC K-MAD OS validation completed!\n")
cat("Results saved to:\n")
cat(outdir, "\n")
cat("Figures saved to:\n")
cat(figdir, "\n")
cat("============================================================\n")