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
# 3. Tumor vs normal expression comparison for selected modules and genes
#
# Updated:
# - Supports renamed module files
# - Uses final biological module labels in figures and tables
# - Keeps original statistical logic unchanged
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

# 建议用新的输出目录，避免覆盖旧结果
outdir <- file.path(base_dir, "result_1", "OS_validation_final_labels")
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
# 2. Final module display labels
# ============================================================

# 注意：
# names(module_display_labels) 必须对应 sanitize_module_name() 处理后的文件名。
# 例如 GH-IGF_JAK_STAT_signaling_module.txt 会变成 GH_IGF_JAK_STAT_signaling_module。

module_display_labels <- c(
  "CYP_detoxification_module" =
    "CYP/xenobiotic detoxification module",
  
  "Chemokine_recruitment_module" =
    "Chemokine recruitment module",
  
  "Cell_cycle_execution_module" =
    "Cell-cycle execution module",
  
  "Stress_responsive_transcription_module" =
    "Stress-responsive transcription module",
  
  # 兼容你当前 typo 文件名：ECM_fibrosin_invasion.txt
  "ECM_fibrosin_invasion" =
    "ECM/fibrosis/invasion module",
  
  # 如果之后改成 ECM_fibrosis_invasion_module.txt，也可自动匹配
  "ECM_fibrosis_invasion_module" =
    "ECM/fibrosis/invasion module",
  
  "GH_IGF_JAK_STAT_signaling_module" =
    "GH–IGF/JAK–STAT signaling module",
  
  "Amino_acid_metabolism_module" =
    "Amino acid/one-carbon/tryptophan metabolism module",
  
  "Oncofetal_MET_module" =
    "Oncofetal/progenitor–MET/Wnt module",
  
  "Lipoprotein_cholesterol_module" =
    "Lipoprotein/cholesterol remodeling module",
  
  "Bile_acid_sterol_transport_module" =
    "Bile acid/sterol transport module",
  
  "checkpoint_brake_module" =
    "Checkpoint-brake module",
  
  "Checkpoint_brake_module" =
    "Checkpoint-brake module",
  
  "Glycerolipid_module" =
    "Glycerolipid/monoacylglycerol metabolism module"
)

module_functional_axis <- c(
  "CYP_detoxification_module" = "Hepatic metabolism",
  "Chemokine_recruitment_module" = "Immune-inflammatory",
  "Cell_cycle_execution_module" = "Cell cycle",
  "Stress_responsive_transcription_module" = "Stress/inflammation",
  "ECM_fibrosin_invasion" = "Stromal remodeling",
  "ECM_fibrosis_invasion_module" = "Stromal remodeling",
  "GH_IGF_JAK_STAT_signaling_module" = "Growth-factor signaling",
  "Amino_acid_metabolism_module" = "Hepatic metabolism",
  "Oncofetal_MET_module" = "Progenitor-like signaling",
  "Lipoprotein_cholesterol_module" = "Hepatic metabolism",
  "Bile_acid_sterol_transport_module" = "Hepatic metabolism",
  "checkpoint_brake_module" = "Cell cycle",
  "Checkpoint_brake_module" = "Cell cycle",
  "Glycerolipid_module" = "Minor lipid metabolism"
)

# ============================================================
# 3. Helper functions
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

get_module_label <- function(module_name, file_base = NULL) {
  if (module_name %in% names(module_display_labels)) {
    return(unname(module_display_labels[module_name]))
  }
  if (!is.null(file_base)) {
    return(parse_module_label(file_base))
  }
  return(module_name)
}

get_module_axis <- function(module_name) {
  if (module_name %in% names(module_functional_axis)) {
    return(unname(module_functional_axis[module_name]))
  }
  return("Unannotated")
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
  
  # 更稳健地提取 strata 信息
  if (!is.null(s$strata)) {
    if (length(s$strata) == length(s$time)) {
      # 新版 survival 常见情况：s$strata 本身就是每个 time point 的分组标签
      strata_vec <- as.character(s$strata)
    } else if (!is.null(names(s$strata))) {
      # 旧版或某些对象中：s$strata 是每个 strata 的计数
      strata_vec <- rep(names(s$strata), times = as.integer(s$strata))
    } else {
      strata_vec <- rep("All", length(s$time))
    }
  } else {
    strata_vec <- rep("All", length(s$time))
  }
  
  if (length(strata_vec) != length(s$time)) {
    warning("Strata length does not match survival time length. Check survfit summary.")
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


plot_km_value <- function(df, value_col, label, prefix,
                          time_col = "OS_time",
                          status_col = "OS_status") {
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
      value_group = str_replace(as.character(strata), "^value_group=", ""),
      value_group = str_trim(value_group),
      value_group = factor(value_group, levels = c("Low", "High"))
    ) %>%
    filter(!is.na(value_group))
  
  # 检查分组是否正确
  cat("KM groups for", label, ":\n")
  print(table(km_df$value_group, useNA = "ifany"))
  
  if (length(unique(km_df$value_group)) < 2) {
    warning("Only one KM group detected after parsing strata for: ", label)
  }
  
  p_label <- ifelse(
    p_lr < 0.001,
    paste0("Log-rank P = ", formatC(p_lr, format = "e", digits = 2)),
    paste0("Log-rank P = ", signif(p_lr, 3))
  )
  
  p <- ggplot(km_df, aes(x = time, y = surv, color = value_group, group = value_group)) +
    geom_step(linewidth = 1.1) +
    scale_color_manual(
      values = group_colors,
      breaks = c("Low", "High"),
      limits = c("Low", "High"),
      drop = FALSE
    ) +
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
      label = p_label,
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
# 4. Load expression, group, clinical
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
# 5. Build OS clinical table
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
# 6. Load modules and calculate coverage/scores
# ============================================================

cat("[3] Loading K-MAD modules...\n")

module_files <- list.files(module_dir, pattern = "\\.txt$", full.names = TRUE)

if (length(module_files) == 0) {
  stop("No module txt files found in: ", module_dir)
}

module_file_base <- basename(module_files)
module_names <- make.unique(sanitize_module_name(module_file_base))

module_labels <- mapply(
  FUN = get_module_label,
  module_name = module_names,
  file_base = module_file_base,
  USE.NAMES = FALSE
)
names(module_labels) <- module_names

module_axes <- sapply(module_names, get_module_axis)
names(module_axes) <- module_names

modules <- lapply(module_files, read_module_genes)
names(modules) <- module_names

module_manifest <- data.frame(
  module = module_names,
  module_label = unname(module_labels[module_names]),
  functional_axis = unname(module_axes[module_names]),
  module_file = module_file_base,
  n_input_genes = sapply(modules, length),
  stringsAsFactors = FALSE
)

write.csv(
  module_manifest,
  file.path(outdir, "TCGA_LIHC_module_manifest.csv"),
  row.names = FALSE
)

cat("\nModule manifest:\n")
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
    functional_axis = module_axes[m],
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

print(coverage_df[, c("module_label", "functional_axis", "n_input_genes", "n_detected_genes", "coverage_ratio")])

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
# 7. Module-level OS Cox in primary tumor
# ============================================================

cat("\n[5] Running module-level OS Cox in primary tumor samples...\n")

tumor_score_df <- module_score_df %>%
  filter(sample_id %in% tumor_samples$sample_id)

module_os_cox <- bind_rows(lapply(names(modules), function(m) {
  res <- safe_cox(tumor_score_df, value_col = m)
  
  data.frame(
    module = m,
    module_label = module_labels[m],
    functional_axis = module_axes[m],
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
  mutate(
    module_label_wrapped = str_wrap(module_label, width = 38),
    module_label_wrapped = factor(module_label_wrapped, levels = rev(module_label_wrapped))
  )

p_forest <- ggplot(forest_df, aes(x = HR, y = module_label_wrapped)) +
  geom_vline(xintercept = 1, linetype = 2, color = "grey50", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_lower, xmax = CI_upper), height = 0.18, linewidth = 0.6, color = "grey30") +
  geom_point(aes(color = direction), size = 3.0) +
  scale_color_manual(
    values = c("risk" = risk_color, "protective" = protective_color, "neutral" = neutral_color),
    na.value = neutral_color
  ) +
  scale_x_log10() +
  labs(
    x = "Hazard ratio per 1 SD increase in module score",
    y = NULL,
    color = NULL
  ) +
  theme_kmad(base_size = 10.5) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "top"
  )

ggsave(
  file.path(figdir, "TCGA_LIHC_module_score_OS_Cox_forestplot.pdf"),
  p_forest,
  width = 9.2,
  height = 6.8
)

ggsave(
  file.path(figdir, "TCGA_LIHC_module_score_OS_Cox_forestplot.png"),
  p_forest,
  width = 9.2,
  height = 6.8,
  dpi = 300
)

# ============================================================
# 8. Selected module/gene OS KM and Cox
# ============================================================

cat("\n[6] Running selected module/gene OS KM and Cox...\n")

# 主文重点：GH–IGF/JAK–STAT signaling module 和 Chemokine recruitment module
selected_modules <- c(
  "GH_IGF_JAK_STAT_signaling_module",
  "Chemokine_recruitment_module"
)
selected_modules <- selected_modules[selected_modules %in% names(modules)]

cat("Selected modules:\n")
print(data.frame(
  module = selected_modules,
  label = module_labels[selected_modules],
  stringsAsFactors = FALSE
))

# 保留多个代表基因，主图可重点使用 GHR / IGF1 / IGFALS / IGF2
selected_genes <- c(
  "GHR", "IGF1", "IGFALS", "IGF2",
  "CXCR4", "CCL19", "CCL2",
  "CYP7A1", "GSTA2", "CYP3A7"
)
selected_genes <- selected_genes[selected_genes %in% rownames(expr_z)]

cat("Selected genes detected:\n")
print(selected_genes)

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
      is.na(HR) ~ NA_character_,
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
    prefix = g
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
# 9. Tumor vs normal comparison for selected modules and genes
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
  mutate(
    module_label = module_labels[module],
    module_label_wrapped = str_wrap(module_label, width = 32)
  )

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
  facet_wrap(~ module_label_wrapped, scales = "free_y", nrow = 1) +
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
# 10. Final manuscript summary
# ============================================================

cat("\n[8] Saving final manuscript summary...\n")

final_summary <- coverage_df %>%
  select(module, module_label, functional_axis, n_input_genes, n_detected_genes, coverage_ratio) %>%
  left_join(
    module_os_cox %>%
      select(
        module,
        OS_n = n,
        OS_events = events,
        OS_HR = HR,
        OS_CI_lower = CI_lower,
        OS_CI_upper = CI_upper,
        OS_cox_p = p_value,
        OS_cox_FDR = FDR,
        OS_direction = direction
      ),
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