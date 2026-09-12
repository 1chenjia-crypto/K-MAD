## --- K-MAD release: project-root resolution (added during packaging) ---
PROJECT_ROOT <- Sys.getenv("KMAD_PROJECT_ROOT", unset = "..")
## ----------------------------------------------------------------------
# ============================================================
# Publication-style UpSet-like plot for cell-cycle modules
# Compare K-MAD, MCODE, and PPI-Leiden
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

# ================== Path settings ==================

base_dir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/module"

files <- list(
  KMAD = file.path(base_dir, "KMAD.txt"),
  MCODE = file.path(base_dir, "MCODE.txt"),
  PPI_Leiden = file.path(base_dir, "PPI-Leiden.txt")
)

outdir <- file.path(PROJECT_ROOT, "runs/GSE63898_verify/cell_cycle/other_gene/upset_pretty"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

pdf_out <- file.path(outdir, "cell_cycle_upset_pretty.pdf")
png_out <- file.path(outdir, "cell_cycle_upset_pretty.png")

membership_out <- file.path(outdir, "cell_cycle_membership_matrix.csv")
intersection_out <- file.path(outdir, "cell_cycle_intersections.csv")
setsize_out <- file.path(outdir, "cell_cycle_set_sizes.csv")

# ================== Helper functions ==================

read_gene_file <- function(fp) {
  if (!file.exists(fp)) {
    stop("File not found: ", fp)
  }

  x <- readLines(fp, warn = FALSE)
  x <- paste(x, collapse = ";")

  genes <- unlist(strsplit(x, "[,;\\s]+"))
  genes <- trimws(genes)
  genes <- genes[genes != ""]

  genes <- gsub("\"", "", genes)
  genes <- gsub("'", "", genes)
  genes <- toupper(genes)

  genes <- genes[grepl("^[A-Z0-9][A-Z0-9_.-]*$", genes)]

  unique(genes)
}

make_membership <- function(gene_sets) {
  all_genes <- sort(unique(unlist(gene_sets)))

  membership <- data.frame(Gene = all_genes, stringsAsFactors = FALSE)

  for (nm in names(gene_sets)) {
    membership[[nm]] <- membership$Gene %in% gene_sets[[nm]]
  }

  membership
}

make_intersections <- function(membership, set_names) {
  mat <- membership[, set_names, drop = FALSE]

  pattern <- apply(mat, 1, function(z) paste(as.integer(z), collapse = ""))
  membership$Pattern <- pattern

  patterns <- sort(unique(pattern))
  patterns <- patterns[patterns != paste(rep(0, length(set_names)), collapse = "")]

  res <- lapply(patterns, function(p) {
    idx <- membership$Pattern == p
    active_sets <- set_names[strsplit(p, "")[[1]] == "1"]

    data.frame(
      Pattern = p,
      Combination = paste(active_sets, collapse = "&"),
      Degree = length(active_sets),
      Count = sum(idx),
      Genes = paste(membership$Gene[idx], collapse = ";"),
      stringsAsFactors = FALSE
    )
  })

  res <- do.call(rbind, res)

  # Put shared intersections first, then method-specific intersections
  res <- res[order(-res$Degree, -res$Count, res$Combination), ]
  rownames(res) <- NULL

  res$X <- seq_len(nrow(res))

  res
}

pretty_combination_label <- function(comb) {
  x <- unlist(strsplit(comb, "&"))
  x <- gsub("PPI_Leiden", "PPI-Leiden", x)

  if (length(x) == 3) {
    return("All three")
  }

  if (length(x) == 1) {
    return(paste0(x, "\nonly"))
  }

  paste(x, collapse = " +\n")
}

plot_pretty_upset <- function(membership, intersections, set_names) {

  # Plot labels
  set_label_map <- c(
    KMAD = "K-MAD",
    MCODE = "MCODE",
    PPI_Leiden = "PPI-Leiden"
  )

  set_sizes <- sapply(set_names, function(s) sum(membership[[s]]))

  subtitle_text <- paste(
    paste0(set_label_map[set_names], " = ", set_sizes[set_names]),
    collapse = "   |   "
  )

  # y positions for dot matrix
  set_y <- data.frame(
    Set = c("PPI_Leiden", "MCODE", "KMAD"),
    Set_Label = c("PPI-Leiden", "MCODE", "K-MAD"),
    Y = c(-2.2, -3.2, -4.2),
    stringsAsFactors = FALSE
  )

  # Top bars
  bar_df <- intersections
  bar_df$Label <- vapply(bar_df$Combination, pretty_combination_label, character(1))

  # Dot matrix data
  dot_df <- expand.grid(
    X = bar_df$X,
    Set = set_y$Set,
    stringsAsFactors = FALSE
  )
  dot_df <- merge(dot_df, set_y, by = "Set", all.x = TRUE)
  dot_df$Active <- FALSE

  for (i in seq_len(nrow(bar_df))) {
    active_sets <- unlist(strsplit(bar_df$Combination[i], "&"))
    dot_df$Active[dot_df$X == bar_df$X[i] & dot_df$Set %in% active_sets] <- TRUE
  }

  # Connection segments among active dots
  seg_df <- lapply(seq_len(nrow(bar_df)), function(i) {
    tmp <- dot_df[dot_df$X == bar_df$X[i] & dot_df$Active, ]
    if (nrow(tmp) < 2) return(NULL)

    data.frame(
      X = bar_df$X[i],
      Y_min = min(tmp$Y),
      Y_max = max(tmp$Y)
    )
  })
  seg_df <- do.call(rbind, seg_df)

  # Left set labels
  label_df <- set_y
  label_df$X <- 0.42

  # y breaks for bar part
  max_count <- max(bar_df$Count)
  y_breaks <- pretty(c(0, max_count), n = 4)
  y_breaks <- y_breaks[y_breaks >= 0]

  p <- ggplot() +
    # separator line
    geom_hline(yintercept = -1.15, linewidth = 0.35, color = "grey75") +

    # top intersection bars
    geom_col(
      data = bar_df,
      aes(x = X, y = Count),
      width = 0.62,
      fill = "grey25"
    ) +
    geom_text(
      data = bar_df,
      aes(x = X, y = Count, label = Count),
      vjust = -0.45,
      size = 4.2
    ) +

    # inactive dots
    geom_point(
      data = dot_df,
      aes(x = X, y = Y),
      size = 3.2,
      color = "grey82"
    ) +

    # active connection lines
    geom_segment(
      data = seg_df,
      aes(x = X, xend = X, y = Y_min, yend = Y_max),
      linewidth = 0.8,
      color = "grey25"
    ) +

    # active dots
    geom_point(
      data = dot_df[dot_df$Active, ],
      aes(x = X, y = Y),
      size = 3.6,
      color = "black"
    ) +

    # set labels on the left
    geom_text(
      data = label_df,
      aes(x = X, y = Y, label = Set_Label),
      hjust = 1,
      size = 4.2
    ) +

    scale_x_continuous(
      breaks = bar_df$X,
      labels = bar_df$Label,
      expand = expansion(mult = c(0.08, 0.04))
    ) +
    scale_y_continuous(
      breaks = y_breaks,
      limits = c(-5.1, max_count * 1.22),
      expand = c(0, 0)
    ) +
    coord_cartesian(clip = "off") +
    labs(
      title = "Overlap of cell-cycle modules across three methods",
      subtitle = subtitle_text,
      x = NULL,
      y = "Intersection size"
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      plot.subtitle = element_text(size = 12.5, hjust = 0.5),
      axis.text.x = element_text(size = 11.5, angle = 0, vjust = 1),
      axis.text.y = element_text(size = 11.5),
      axis.title.y = element_text(size = 13),
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      plot.margin = margin(t = 12, r = 20, b = 18, l = 78)
    )

  p
}

# ================== Main analysis ==================

gene_sets <- lapply(files, read_gene_file)

cat("Gene set sizes:\n")
print(sapply(gene_sets, length))

set_names <- names(gene_sets)

membership <- make_membership(gene_sets)
intersections <- make_intersections(membership, set_names)

set_sizes <- data.frame(
  Method = set_names,
  Method_Label = c("K-MAD", "MCODE", "PPI-Leiden"),
  Gene_Count = sapply(gene_sets, length),
  Genes = sapply(gene_sets, function(x) paste(sort(x), collapse = ";")),
  row.names = NULL,
  stringsAsFactors = FALSE
)

# Save result tables
write.csv(membership, membership_out, row.names = FALSE)
write.csv(intersections, intersection_out, row.names = FALSE)
write.csv(set_sizes, setsize_out, row.names = FALSE)

cat("\nIntersection summary:\n")
print(intersections[, c("Combination", "Degree", "Count", "Genes")])

cat("\nSaved tables:\n")
cat(" - ", membership_out, "\n")
cat(" - ", intersection_out, "\n")
cat(" - ", setsize_out, "\n")

# ================== Plot ==================

p <- plot_pretty_upset(
  membership = membership,
  intersections = intersections,
  set_names = set_names
)

ggsave(pdf_out, p, width = 7.2, height = 5.2, device = cairo_pdf)
ggsave(png_out, p, width = 7.2, height = 5.2, dpi = 300, bg = "white")

cat("\nSaved plots:\n")
cat(" - ", pdf_out, "\n")
cat(" - ", png_out, "\n")