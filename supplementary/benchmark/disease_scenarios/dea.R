## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# GSE63898 差异分析（版本 A：gene-level）
# 流程：probe 注释 -> 合并到 gene -> gene-level limma
# 筛选标准：adj.P.Val < 0.001 且 |logFC| > 1
# ============================================================

library(GEOquery)
library(limma)
library(dplyr)
library(ggplot2)
library(readr)



outdir <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result"
if (!dir.exists(outdir)) dir.create(outdir)

# ================== 参数 ==================
p_cutoff <- 0.001
logFC_cutoff <- 1.0
gse_file <- file.path(PROJECT_ROOT, "LIHC/data/geo/dataset/GSE63898_series_matrix.txt"

# ================== 1. 读取 GEO 数据 ==================
cat("\n读取 GSE63898 ...\n")
gse <- getGEO(filename = gse_file)
expr_mat <- exprs(gse)
pdata <- pData(gse)
fdata <- fData(gse)

cat("原始 probe 表达矩阵维度：", dim(expr_mat), "\n")

# ================== 2. 构建样本分组 ==================
sample_info <- data.frame(
  sample_id = colnames(expr_mat),
  source_name = as.character(pdata$source_name_ch1),
  title = as.character(pdata$title),
  stringsAsFactors = FALSE
)

sample_info$group <- case_when(
  grepl("cirrhosis", sample_info$source_name, ignore.case = TRUE) ~ "cirrhosis",
  grepl("hepatocellular carcinoma", sample_info$source_name, ignore.case = TRUE) ~ "HCC",
  TRUE ~ NA_character_
)

sample_info <- sample_info %>% filter(!is.na(group))
expr_mat <- expr_mat[, sample_info$sample_id, drop = FALSE]

cat("样本分组统计：\n")
print(table(sample_info$group))

# ================== 3. probe 注释到 gene ==================
if (!"Gene Symbol" %in% colnames(fdata)) {
  stop("平台注释中未找到 'Gene Symbol' 列，请检查 fData(gse) 的列名")
}

annot <- data.frame(
  probe_id = rownames(fdata),
  gene_symbol = as.character(fdata[["Gene Symbol"]]),
  stringsAsFactors = FALSE
)

annot <- annot %>%
  filter(!is.na(gene_symbol), gene_symbol != "") %>%
  mutate(gene_symbol = trimws(sub("///.*", "", gene_symbol))) %>%
  filter(gene_symbol != "")

# 保留有注释的 probe
expr_df <- as.data.frame(expr_mat)
expr_df$probe_id <- rownames(expr_df)

expr_annot <- expr_df %>%
  inner_join(annot, by = "probe_id")

cat("有基因注释的 probe 数：", nrow(expr_annot), "\n")

# ================== 4. 合并为 gene-level 表达矩阵 ==================
gene_expr <- expr_annot %>%
  select(-probe_id) %>%
  group_by(gene_symbol) %>%
  summarise(across(everything(), mean), .groups = "drop")

gene_expr_mat <- as.data.frame(gene_expr)
rownames(gene_expr_mat) <- gene_expr_mat$gene_symbol
gene_expr_mat$gene_symbol <- NULL
gene_expr_mat <- as.matrix(gene_expr_mat)

cat("gene-level 表达矩阵维度：", dim(gene_expr_mat), "\n")

# 确保样本顺序一致
gene_expr_mat <- gene_expr_mat[, sample_info$sample_id, drop = FALSE]

# ================== 5. gene-level 差异分析 ==================
group_vec <- factor(sample_info$group, levels = c("cirrhosis", "HCC"))
design <- model.matrix(~ 0 + group_vec)
colnames(design) <- c("Cirrhosis", "HCC")

fit <- lmFit(gene_expr_mat, design)
cont.matrix <- makeContrasts(HCC - Cirrhosis, levels = design)
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

deg_gene <- topTable(fit2, number = Inf, adjust.method = "BH")
deg_gene$gene_symbol <- rownames(deg_gene)

write_csv(deg_gene, file.path(outdir, "GSE63898_gene_level_all.csv"))

# ================== 6. 双阈值筛选 ==================
deg_gene_sig <- deg_gene %>%
  filter(adj.P.Val < p_cutoff, abs(logFC) > logFC_cutoff)

deg_gene_up <- deg_gene_sig %>% filter(logFC > 0)
deg_gene_down <- deg_gene_sig %>% filter(logFC < 0)

write_csv(deg_gene_sig, file.path(outdir, "GSE63898_gene_level_sig.csv"))
write_csv(deg_gene_up, file.path(outdir, "GSE63898_gene_level_up.csv"))
write_csv(deg_gene_down, file.path(outdir, "GSE63898_gene_level_down.csv"))

cat("\n========== 版本 A 结果 ==========\n")
cat("显著 DEG 数：", nrow(deg_gene_sig), "\n")
cat("上调基因数：", nrow(deg_gene_up), "\n")
cat("下调基因数：", nrow(deg_gene_down), "\n")

# ================== 7. 火山图 ==================
deg_gene$Significance <- ifelse(
  deg_gene$adj.P.Val < p_cutoff & abs(deg_gene$logFC) > logFC_cutoff,
  ifelse(deg_gene$logFC > 0, "Up", "Down"),
  "Not Sig"
)

p <- ggplot(deg_gene, aes(x = logFC, y = -log10(adj.P.Val), color = Significance)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not Sig" = "grey")) +
  labs(
    title = "GSE63898 Volcano Plot (Gene-level)",
    x = "log2 Fold Change",
    y = "-log10(adj.P.Val)"
  ) +
  theme_minimal() +
  theme(legend.position = "top")

ggsave(file.path(outdir, "GSE63898_gene_level_volcano.pdf"), p, width = 7, height = 6)

cat("版本 A 完成。\n")