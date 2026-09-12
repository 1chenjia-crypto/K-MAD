## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
#!/usr/bin/env Rscript

library(ggplot2)
library(RColorBrewer)
library(dplyr)
options(bitmapType = "cairo")

# ============================================================
# 0. 路径设置：只需要改这里
# ============================================================

dea_dir <- file.path(PROJECT_ROOT, "GSE63898_cirrhosis_hcc/DEA/result"
enrich_dir <- file.path(dea_dir, "DEG_enrichment")

up_go_file <- file.path(enrich_dir, "Up_DEGs", "Up_DEGs_GO_BP_enrichment_sig.csv")
down_go_file <- file.path(enrich_dir, "Down_DEGs", "Down_DEGs_GO_BP_enrichment_sig.csv")

outdir <- file.path(dea_dir, "Figure2_GO_BP_senior_style_kong")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 1. 读取并整理富集结果
# ============================================================

prepare_go_bp_data <- function(infile, top_n = 10) {
  
  data <- read.csv(infile, check.names = FALSE)
  
  # 兼容你的 gseapy/enrichr 输出列名
  if ("Term" %in% colnames(data)) {
    data$Description <- data$Term
  }
  
  if ("Adjusted_P_value" %in% colnames(data)) {
    data$p.adjust <- data$Adjusted_P_value
  } else if ("Adjusted P-value" %in% colnames(data)) {
    data$p.adjust <- data[["Adjusted P-value"]]
  }
  
  if (!"Description" %in% colnames(data)) {
    stop("No Description or Term column found in: ", infile)
  }
  
  if (!"p.adjust" %in% colnames(data)) {
    stop("No adjusted p-value column found in: ", infile)
  }
  
  # 如果没有 Count，就从 Overlap 里提取前面的 gene count
  if (!"Count" %in% colnames(data)) {
    if ("Overlap_Ratio" %in% colnames(data)) {
      data$Count <- as.numeric(sub("/.*", "", data$Overlap_Ratio))
    } else if ("Overlap" %in% colnames(data)) {
      data$Count <- as.numeric(sub("/.*", "", data$Overlap))
    } else {
      data$Count <- 1
    }
  }
  
  data_sorted <- data %>%
    mutate(
      p.adjust = as.numeric(p.adjust),
      p.adjust = ifelse(p.adjust <= 0, 1e-300, p.adjust),
      log_padj = -log10(p.adjust)
    ) %>%
    arrange(desc(log_padj)) %>%
    head(top_n) %>%
    mutate(
      row_id = row_number(),
      Description = factor(Description, levels = rev(Description)),
      angle = seq(0, 360 - 360 / n(), length.out = n()) * pi / 180,
      label_angle = 90 - 360 * (row_number() - 0.5) / n(),
      label_hjust = ifelse(label_angle < -90, 1, 0),
      label_angle = ifelse(label_angle < -90, label_angle + 180, label_angle)
    )
  
  # 使用 RColorBrewer 的 Set3 配色，和师姐代码保持一致
  selected_colors <- brewer.pal(10, "Set3")
  data_sorted$color <- selected_colors[1:nrow(data_sorted)]
  
  return(data_sorted)
}


# ============================================================
# 2. 完全参考师姐风格的横向 barplot
# ============================================================

create_bar_plot <- function(data, title_text, subtitle_text) {
  
  y_max <- max(data$log_padj) * 1.3
  
  ggplot(data, aes(x = Description, y = log_padj, fill = Description)) +
    geom_col(width = 0.7, show.legend = FALSE, alpha = 0.8) +
    
    # Description 标签放在柱子内部，风格参考师姐示意图
    geom_text(
      aes(y = log_padj * 0.35, label = Description),
      size = 3.8,
      vjust = 0.5,
      color = "black",
      fontface = "italic"
    ) +
    
    # p.adjust 标在柱子右侧，颜色和字体参考师姐示意图
    geom_text(
      aes(
        y = log_padj + y_max * 0.015,
        label = sprintf("p=%.3e", p.adjust)
      ),
      vjust = 0.5,
      hjust = 0,
      size = 3.6,
      color = "darkred",
      fontface = "italic"
    ) +
    
    scale_fill_manual(values = setNames(data$color, data$Description)) +
    
    scale_y_continuous(
      limits = c(0, y_max),
      expand = expansion(mult = c(0, 0.05)),
      name = "-log10(p.adjust)"
    ) +
    
    scale_x_discrete(labels = NULL) +
    
    labs(
      x = NULL,
      title = title_text,
      subtitle = subtitle_text
    ) +
    
    coord_flip() +
    
    theme_minimal() +
    theme(
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = 11, color = "gray30"),
      axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 10)),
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
      plot.margin = margin(20, 40, 20, 20)
    )
}


# ============================================================
# 3. 分别绘制 Up 和 Down 的 GO BP Top10
# ============================================================

up_data <- prepare_go_bp_data(up_go_file, top_n = 10)
down_data <- prepare_go_bp_data(down_go_file, top_n = 10)

up_plot <- create_bar_plot(
  up_data,
  title_text = "GO BP Enrichment Significance",
  subtitle_text = "Genes upregulated in HCC"
)

down_plot <- create_bar_plot(
  down_data,
  title_text = "GO BP Enrichment Significance",
  subtitle_text = "Genes downregulated in HCC"
)

# ============================================================
# 4. 保存图片
# ============================================================

ggsave(
  filename = file.path(outdir, "Figure2C_GO_BP_upregulated_DEGs_senior_style.png"),
  plot = up_plot,
  width = 10,
  height = 6,
  dpi = 400,
  bg = "white"
)

ggsave(
  filename = file.path(outdir, "Figure2C_GO_BP_upregulated_DEGs_senior_style.pdf"),
  plot = up_plot,
  width = 10,
  height = 6,
  bg = "white"
)

ggsave(
  filename = file.path(outdir, "Figure2D_GO_BP_downregulated_DEGs_senior_style.png"),
  plot = down_plot,
  width = 10,
  height = 6,
  dpi = 400,
  bg = "white"
)

ggsave(
  filename = file.path(outdir, "Figure2D_GO_BP_downregulated_DEGs_senior_style.pdf"),
  plot = down_plot,
  width = 10,
  height = 6,
  bg = "white"
)

# 输出排序结果，方便检查
write.csv(
  up_data %>% select(Description, Count, p.adjust, log_padj),
  file.path(outdir, "Figure2C_GO_BP_upregulated_top10_terms.csv"),
  row.names = FALSE
)

write.csv(
  down_data %>% select(Description, Count, p.adjust, log_padj),
  file.path(outdir, "Figure2D_GO_BP_downregulated_top10_terms.csv"),
  row.names = FALSE
)

cat("Done!\n")
cat("Output directory:\n", outdir, "\n")