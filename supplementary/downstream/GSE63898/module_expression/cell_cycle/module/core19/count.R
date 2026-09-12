## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript
# -*- coding: utf-8 -*-

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
})

# =========================================================
# 1. Input / Output
# =========================================================
cor_file <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/Core19_spearman_correlation_matrix.csv"
out_dir  <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module/core19/cor_summary"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

summary_txt <- file.path(out_dir, "Core19_correlation_summary.txt")
summary_csv <- file.path(out_dir, "Core19_correlation_summary.csv")
quantile_csv <- file.path(out_dir, "Core19_correlation_quantiles.csv")
hist_png <- file.path(out_dir, "Core19_correlation_histogram.png")
density_png <- file.path(out_dir, "Core19_correlation_density.png")

# =========================================================
# 2. Read correlation matrix
# =========================================================
cor_mat <- read.csv(cor_file, row.names = 1, check.names = FALSE)
cor_mat <- as.matrix(cor_mat)
mode(cor_mat) <- "numeric"

# 强制对称、对角线为1（保险）
cor_mat <- (cor_mat + t(cor_mat)) / 2
diag(cor_mat) <- 1

# =========================================================
# 3. Extract off-diagonal correlations
# =========================================================
off_diag <- cor_mat[upper.tri(cor_mat)]

# =========================================================
# 4. Summary statistics
# =========================================================
summary_df <- data.frame(
  metric = c("min", "max", "mean", "median", "sd"),
  value = c(
    min(off_diag, na.rm = TRUE),
    max(off_diag, na.rm = TRUE),
    mean(off_diag, na.rm = TRUE),
    median(off_diag, na.rm = TRUE),
    sd(off_diag, na.rm = TRUE)
  )
)

quantiles <- quantile(
  off_diag,
  probs = c(0.00, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 1.00),
  na.rm = TRUE
)

quantile_df <- data.frame(
  quantile = names(quantiles),
  value = as.numeric(quantiles)
)

write.csv(summary_df, summary_csv, row.names = FALSE, quote = FALSE)
write.csv(quantile_df, quantile_csv, row.names = FALSE, quote = FALSE)

# =========================================================
# 5. Save text summary
# =========================================================
con <- file(summary_txt, open = "wt")
writeLines("Core19 off-diagonal Spearman correlation summary", con)
writeLines("===============================================", con)
writeLines(sprintf("Min    : %.4f", min(off_diag, na.rm = TRUE)), con)
writeLines(sprintf("Max    : %.4f", max(off_diag, na.rm = TRUE)), con)
writeLines(sprintf("Mean   : %.4f", mean(off_diag, na.rm = TRUE)), con)
writeLines(sprintf("Median : %.4f", median(off_diag, na.rm = TRUE)), con)
writeLines(sprintf("SD     : %.4f", sd(off_diag, na.rm = TRUE)), con)
writeLines("", con)
writeLines("Quantiles:", con)
for (i in seq_along(quantiles)) {
  writeLines(sprintf("%-6s : %.4f", names(quantiles)[i], quantiles[i]), con)
}
writeLines("", con)

# 给一个自动建议阈值
q10 <- as.numeric(quantiles["10%"])
q25 <- as.numeric(quantiles["25%"])
q50 <- as.numeric(quantiles["50%"])
q75 <- as.numeric(quantiles["75%"])
q90 <- as.numeric(quantiles["90%"])
q95 <- as.numeric(quantiles["95%"])

writeLines("Suggested heatmap thresholds:", con)
writeLines(sprintf("Low-end blue start      : %.2f", floor(q10 * 100) / 100), con)
writeLines(sprintf("Blue-to-neutral         : %.2f", round(q25, 2)), con)
writeLines(sprintf("Neutral center          : %.2f", round(q50, 2)), con)
writeLines(sprintf("Neutral-to-warm         : %.2f", round(q75, 2)), con)
writeLines(sprintf("Warm/orange start       : %.2f", round(q90, 2)), con)
writeLines(sprintf("Strong red emphasis     : %.2f", round(q95, 2)), con)
close(con)

# =========================================================
# 6. Plot histogram
# =========================================================
plot_df <- data.frame(correlation = off_diag)

p1 <- ggplot(plot_df, aes(x = correlation)) +
  geom_histogram(bins = 15, color = "black", fill = "grey70") +
  theme_bw(base_size = 14) +
  labs(
    title = "Distribution of Core19 off-diagonal correlations",
    x = "Spearman correlation",
    y = "Count"
  )

ggsave(hist_png, p1, width = 7, height = 5, dpi = 300)

# =========================================================
# 7. Plot density
# =========================================================
p2 <- ggplot(plot_df, aes(x = correlation)) +
  geom_density(fill = "grey70", alpha = 0.8) +
  theme_bw(base_size = 14) +
  labs(
    title = "Density of Core19 off-diagonal correlations",
    x = "Spearman correlation",
    y = "Density"
  )

ggsave(density_png, p2, width = 7, height = 5, dpi = 300)

# =========================================================
# 8. Print to console
# =========================================================
cat("Done!\n")
cat("Summary:\n")
print(summary_df)
cat("\nQuantiles:\n")
print(quantile_df)
cat("\nOutputs saved to:\n", out_dir, "\n")