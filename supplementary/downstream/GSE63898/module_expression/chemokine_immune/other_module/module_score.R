## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# Figure 7c
# Module score boxplot of K-MAD immune-inflammatory sublayers
# GSE63898: Cirrhosis vs HCC
# ============================================================

rm(list = ls())

library(dplyr)
library(ggplot2)
library(tidyr)

# ============================================================
# 1. 路径设置
# ============================================================

BASE_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune"

OUT_DIR <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/chemokine_immune/other_module/Figure7c_KMAD_immune_sublayers_module_score"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

MODULE_FILES <- c(
  Chemokine_recruitment = file.path(BASE_DIR, "other_module", "kmadf-chemokine.txt"),
  Stress_responsive_transcription = file.path(BASE_DIR, "other_module", "kmad-stress-responsive.txt")
)

EXPR_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_gene_level_expr_mat.rds"
SAMPLE_INFO_RDS <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result/GSE63898_sample_info.rds"

PDF_OUT <- file.path(OUT_DIR, "Figure7c_KMAD_immune_sublayers_module_score_boxplot.pdf")
PNG_OUT <- file.path(OUT_DIR, "Figure7c_KMAD_immune_sublayers_module_score_boxplot.png")

LONG_CSV_OUT <- file.path(OUT_DIR, "KMAD_immune_sublayers_module_score_per_sample_long.csv")
WIDE_CSV_OUT <- file.path(OUT_DIR, "KMAD_immune_sublayers_module_score_per_sample_wide.csv")
STATS_CSV_OUT <- file.path(OUT_DIR, "KMAD_immune_sublayers_module_score_stats.csv")
GENE_USED_CSV_OUT <- file.path(OUT_DIR, "KMAD_immune_sublayers_genes_used.csv")

# ============================================================
# 2. 读取模块基因
# ============================================================

read_gene_list <- function(file) {
  if (!file.exists(file)) {
    stop(paste0("Gene file not found: ", file))
  }
  
  x <- readLines(file, warn = FALSE, encoding = "UTF-8")
  x <- paste(x, collapse = "\n")
  x <- unlist(strsplit(x, split = "[,\n;\t ]+"))
  x <- trimws(x)
  x <- x[x != ""]
  unique(toupper(x))
}

cat("读取模块基因集...\n")

module_genes <- lapply(MODULE_FILES, read_gene_list)

for (nm in names(module_genes)) {
  cat("\n[", nm, "] ", length(module_genes[[nm]]), " genes\n", sep = "")
  print(module_genes[[nm]])
}

# ============================================================
# 3. 读取表达矩阵和样本信息
# ============================================================

cat("\n读取 gene-level 表达矩阵和样本信息...\n")

expr_mat <- readRDS(EXPR_RDS)
sample_info <- readRDS(SAMPLE_INFO_RDS)

expr_mat <- as.matrix(expr_mat)

# 统一 gene symbol 大写，避免大小写不一致
rownames(expr_mat) <- toupper(rownames(expr_mat))

cat("表达矩阵维度：", dim(expr_mat), "\n")
cat("样本信息维度：", dim(sample_info), "\n")

# ============================================================
# 4. 自动识别 sample ID 列和 group 列
# ============================================================

find_best_sample_id_col <- function(df, expr_colnames) {
  candidate_cols <- c(
    "sample_id", "SampleID", "sample", "Sample",
    "geo_accession", "GSM", "gsm",
    "title", "source_name"
  )
  candidate_cols <- candidate_cols[candidate_cols %in% colnames(df)]
  
  if (length(candidate_cols) == 0) {
    return(NULL)
  }
  
  hit_counts <- sapply(candidate_cols, function(cc) {
    sum(as.character(df[[cc]]) %in% expr_colnames)
  })
  
  best_col <- names(hit_counts)[which.max(hit_counts)]
  
  if (max(hit_counts) == 0) {
    return(NULL)
  }
  
  return(best_col)
}

find_group_col <- function(df) {
  candidate_cols <- c(
    "group_label", "group", "Group",
    "condition", "Condition",
    "disease", "Disease",
    "source_name", "title"
  )
  
  candidate_cols <- candidate_cols[candidate_cols %in% colnames(df)]
  
  if (length(candidate_cols) == 0) {
    return(NULL)
  }
  
  for (cc in candidate_cols) {
    vals <- unique(as.character(df[[cc]]))
    vals_low <- tolower(vals)
    
    if (any(grepl("hcc", vals_low)) && any(grepl("cirr", vals_low))) {
      return(cc)
    }
  }
  
  return(candidate_cols[1])
}

sample_id_col <- find_best_sample_id_col(sample_info, colnames(expr_mat))
group_col <- find_group_col(sample_info)

if (is.null(sample_id_col)) {
  stop("无法自动识别 sample ID 列，请检查 sample_info。")
}

if (is.null(group_col)) {
  stop("无法自动识别 group 列，请检查 sample_info。")
}

cat("识别到 sample ID 列：", sample_id_col, "\n")
cat("识别到分组列：", group_col, "\n")

# ============================================================
# 5. 样本对齐与分组整理
# ============================================================

sample_info[[sample_id_col]] <- as.character(sample_info[[sample_id_col]])

common_samples <- intersect(colnames(expr_mat), sample_info[[sample_id_col]])

if (length(common_samples) == 0) {
  stop("表达矩阵列名和 sample_info 中的 sample ID 没有交集。")
}

expr_mat <- expr_mat[, common_samples, drop = FALSE]
sample_info2 <- sample_info[match(common_samples, sample_info[[sample_id_col]]), , drop = FALSE]

stopifnot(all(sample_info2[[sample_id_col]] == colnames(expr_mat)))

sample_info2$group_label <- as.character(sample_info2[[group_col]])

sample_info2$group_label <- ifelse(
  grepl("hcc", tolower(sample_info2$group_label)),
  "HCC",
  sample_info2$group_label
)

sample_info2$group_label <- ifelse(
  grepl("cirr", tolower(sample_info2$group_label)),
  "Cirrhosis",
  sample_info2$group_label
)

sample_info2$group_label <- factor(
  sample_info2$group_label,
  levels = c("Cirrhosis", "HCC")
)

cat("\n样本分组统计：\n")
print(table(sample_info2$group_label))

# ============================================================
# 6. 计算 module score
# ============================================================

calc_module_score <- function(expr_mat, gene_set, module_name) {
  gene_set <- unique(toupper(gene_set))
  
  genes_present <- intersect(gene_set, rownames(expr_mat))
  genes_missing <- setdiff(gene_set, rownames(expr_mat))
  
  cat("\n[", module_name, "] input genes: ", length(gene_set), "\n", sep = "")
  cat("[", module_name, "] genes present: ", length(genes_present), "\n", sep = "")
  cat("[", module_name, "] genes missing: ", length(genes_missing), "\n", sep = "")
  
  if (length(genes_missing) > 0) {
    cat("[", module_name, "] missing genes: ", paste(genes_missing, collapse = ", "), "\n", sep = "")
  }
  
  if (length(genes_present) == 0) {
    stop(paste0("模块 ", module_name, " 没有基因出现在表达矩阵中。"))
  }
  
  sub_expr <- expr_mat[genes_present, , drop = FALSE]
  
  # 对每个基因在所有样本中做 z-score
  z_expr <- t(scale(t(sub_expr)))
  z_expr[is.na(z_expr)] <- 0
  
  # 每个样本的 module score = 模块基因 z-score 均值
  score <- colMeans(z_expr, na.rm = TRUE)
  
  score_df <- data.frame(
    sample_id = colnames(expr_mat),
    Module_raw = module_name,
    module_score = as.numeric(score),
    stringsAsFactors = FALSE
  )
  
  gene_info <- data.frame(
    Module_raw = module_name,
    Input_Gene = gene_set,
    Present_in_Expr = gene_set %in% genes_present,
    stringsAsFactors = FALSE
  )
  
  return(list(score_df = score_df, gene_info = gene_info))
}

score_list <- list()
gene_info_list <- list()

for (nm in names(module_genes)) {
  res <- calc_module_score(expr_mat, module_genes[[nm]], nm)
  score_list[[nm]] <- res$score_df
  gene_info_list[[nm]] <- res$gene_info
}

score_long <- bind_rows(score_list)
gene_info_df <- bind_rows(gene_info_list)

score_long <- score_long %>%
  left_join(
    sample_info2 %>%
      mutate(sample_id = .data[[sample_id_col]]) %>%
      select(sample_id, group_label),
    by = "sample_id"
  )

score_long$Module <- factor(
  score_long$Module_raw,
  levels = c("Chemokine_recruitment", "Stress_responsive_transcription"),
  labels = c("Chemokine\nrecruitment", "Stress-responsive\ntranscription")
)

# ============================================================
# 7. Wilcoxon 检验
# ============================================================

format_p <- function(p) {
  format(p, scientific = TRUE, digits = 4)
}

stats_df <- score_long %>%
  group_by(Module, Module_raw) %>%
  summarise(
    n_cirrhosis = sum(group_label == "Cirrhosis"),
    n_HCC = sum(group_label == "HCC"),
    mean_cirrhosis = mean(module_score[group_label == "Cirrhosis"], na.rm = TRUE),
    mean_HCC = mean(module_score[group_label == "HCC"], na.rm = TRUE),
    median_cirrhosis = median(module_score[group_label == "Cirrhosis"], na.rm = TRUE),
    median_HCC = median(module_score[group_label == "HCC"], na.rm = TRUE),
    p_value = wilcox.test(
      module_score[group_label == "Cirrhosis"],
      module_score[group_label == "HCC"]
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    p_label = paste0("P = ", sapply(p_value, format_p)),
    direction = case_when(
      median_HCC > median_cirrhosis ~ "Higher in HCC",
      median_HCC < median_cirrhosis ~ "Lower in HCC",
      TRUE ~ "No median difference"
    )
  )

y_pos_df <- score_long %>%
  group_by(Module) %>%
  summarise(
    y_pos = max(module_score, na.rm = TRUE) + 0.25,
    .groups = "drop"
  )

stats_df <- left_join(stats_df, y_pos_df, by = "Module")

cat("\n统计结果：\n")
print(stats_df)

# ============================================================
# 8. 导出结果
# ============================================================

score_wide <- score_long %>%
  select(sample_id, Module, module_score) %>%
  pivot_wider(names_from = Module, values_from = module_score)

score_wide <- score_wide %>%
  left_join(
    sample_info2 %>%
      mutate(sample_id = .data[[sample_id_col]]) %>%
      select(sample_id, group_label),
    by = "sample_id"
  )

write.csv(score_long, LONG_CSV_OUT, row.names = FALSE)
write.csv(score_wide, WIDE_CSV_OUT, row.names = FALSE)
write.csv(stats_df, STATS_CSV_OUT, row.names = FALSE)
write.csv(gene_info_df, GENE_USED_CSV_OUT, row.names = FALSE)

# ============================================================
# 9. 绘制 boxplot
# ============================================================

fill_cols <- c("Cirrhosis" = "#79C3E2", "HCC" = "#F47C6C")
line_cols <- c("Cirrhosis" = "#52B6DE", "HCC" = "#EF6A57")

p <- ggplot(score_long, aes(x = Module, y = module_score, fill = group_label)) +
  geom_boxplot(
    aes(color = group_label),
    width = 0.68,
    position = position_dodge(width = 0.78),
    alpha = 0.88,
    outlier.shape = NA,
    size = 1.05
  ) +
  geom_point(
    aes(color = group_label),
    position = position_jitterdodge(
      jitter.width = 0.16,
      jitter.height = 0,
      dodge.width = 0.78
    ),
    size = 1.9,
    alpha = 0.42
  ) +
  geom_text(
    data = stats_df,
    aes(x = Module, y = y_pos, label = p_label),
    inherit.aes = FALSE,
    size = 4.5,
    fontface = "bold"
  ) +
  scale_fill_manual(values = fill_cols) +
  scale_color_manual(values = line_cols) +
  labs(
    title = "Module scores of K-MAD immune-inflammatory sublayers",
    x = NULL,
    y = "Module score",
    fill = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
    axis.title.y = element_text(size = 20, face = "bold"),
    axis.text.x = element_text(size = 16, face = "bold"),
    axis.text.y = element_text(size = 15),
    legend.position = "top",
    legend.text = element_text(size = 16),
    axis.line = element_line(size = 1.0),
    axis.ticks = element_line(size = 0.9)
  )

ggsave(PDF_OUT, p, width = 10, height = 7.5)
ggsave(PNG_OUT, p, width = 10, height = 7.5, dpi = 300, type = "cairo")

cat("\n完成！\n")
cat("PDF: ", PDF_OUT, "\n", sep = "")
cat("PNG: ", PNG_OUT, "\n", sep = "")
cat("Long CSV: ", LONG_CSV_OUT, "\n", sep = "")
cat("Wide CSV: ", WIDE_CSV_OUT, "\n", sep = "")
cat("Stats: ", STATS_CSV_OUT, "\n", sep = "")
cat("Genes used: ", GENE_USED_CSV_OUT, "\n", sep = "")