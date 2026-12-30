#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript deseq2_analysis.R <featurecounts.txt> <samples.csv>")
}

featurecounts_file <- args[1]
samples_csv_path   <- args[2]

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(gridBase)
})

options(scipen = 999)
options(ggrepel.max.overlaps = Inf)

cat("--- STARTING PAIRWISE DIFFERENTIAL EXPRESSION ANALYSIS (DESeq2) ---\n")

samples_df <- read.csv(samples_csv_path, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% colnames(samples_df))) {
  stop("The samples.csv file must contain 'sample' and 'group' columns!")
}
samples_df$sample <- trimws(as.character(samples_df$sample))
samples_df$group  <- trimws(as.character(samples_df$group))

unique_groups <- unique(samples_df$group)
if (length(unique_groups) < 2) {
  stop("The samples.csv file must contain at least two different groups for a 1 vs 1 comparison!")
}

ref_group  <- unique_groups[1]
test_group <- unique_groups[2]

cat("Reference group (ref):", ref_group, "\n")
cat("Test group (test):", test_group, "\n")

samples_ref  <- samples_df %>% filter(group == ref_group) %>% pull(sample)
samples_test <- samples_df %>% filter(group == test_group) %>% pull(sample)

count_data <- read.delim(
  featurecounts_file,
  header = TRUE,
  skip = 1,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(count_data) <- basename(colnames(count_data))
colnames(count_data) <- gsub("_Aligned\\.sortedByCoord\\.out\\.bam$", "", colnames(count_data))
colnames(count_data) <- gsub("_Aligned\\.out\\.bam$", "", colnames(count_data))

id_col_name <- intersect(c("Geneid", "gene_id"), colnames(count_data))[1]
if (is.na(id_col_name)) {
  stop("Could not find 'Geneid' or 'gene_id' column in the count matrix!")
}

available_ref     <- intersect(samples_ref, colnames(count_data))
available_test    <- intersect(samples_test, colnames(count_data))
available_samples <- c(available_ref, available_test)

if (length(available_ref) == 0 || length(available_test) == 0) {
  stop("No matching sample names for both groups between samples.csv and featureCounts column headers!")
}

count_subset <- count_data[, available_samples, drop = FALSE]
rownames(count_subset) <- count_data[[id_col_name]]

count_mat <- as.matrix(count_subset)
storage.mode(count_mat) <- "integer"

condition <- vapply(
  available_samples,
  function(s) samples_df$group[samples_df$sample == s][1],
  character(1)
)

col_data <- data.frame(
  condition = factor(condition, levels = c(ref_group, test_group)),
  row.names = available_samples
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData   = col_data,
  design    = ~ condition
)

dds$condition <- relevel(dds$condition, ref = ref_group)
dds <- DESeq(dds)

dds_counts <- counts(dds, normalized = TRUE)

coef_name <- paste0("condition_", test_group, "_vs_", ref_group)

res_lfc <- tryCatch({
  lfcShrink(dds, coef = coef_name, type = "apeglm")
}, error = function(e) {
  res <- results(dds, contrast = c("condition", test_group, ref_group))
  lfcShrink(dds, contrast = c("condition", test_group, ref_group), res = res, type = "normal")
})

expr_df <- as.data.frame(res_lfc)
expr_df <- expr_df[!is.na(expr_df$log2FoldChange), , drop = FALSE]
expr_df <- merge(expr_df, dds_counts, by = 0)
rownames(expr_df) <- expr_df$Row.names
expr_df$Row.names <- NULL

expr_annotated_df <- expr_df
expr_annotated_df$padj           <- as.numeric(expr_annotated_df$padj)
expr_annotated_df$log2FoldChange <- as.numeric(expr_annotated_df$log2FoldChange)
expr_annotated_df <- expr_annotated_df[!is.na(expr_annotated_df$padj), , drop = FALSE]

expr_annotated_df$Expression <- "No significant"
expr_annotated_df$Expression <- ifelse(
  expr_annotated_df$log2FoldChange < -1 & expr_annotated_df$padj < 0.05,
  "Downregulated",
  expr_annotated_df$Expression
)
expr_annotated_df$Expression <- ifelse(
  expr_annotated_df$log2FoldChange > 1 & expr_annotated_df$padj < 0.05,
  "Upregulated",
  expr_annotated_df$Expression
)

expr_annotated_df$Transcripts <- ifelse(
  abs(expr_annotated_df$log2FoldChange) > 1 & expr_annotated_df$padj < 0.05,
  "DEGs",
  "No significant"
)
expr_annotated_df$Symbol <- NA_character_

degs_df <- expr_annotated_df[expr_annotated_df$Transcripts == "DEGs", , drop = FALSE]
degs_df$GeneID <- rownames(degs_df)
degs_df <- degs_df[, c("GeneID", setdiff(names(degs_df), "GeneID")), drop = FALSE]

expr_df$GeneID <- rownames(expr_df)
expr_df <- expr_df[, c("GeneID", setdiff(names(expr_df), "GeneID")), drop = FALSE]

expr_save <- expr_df
expr_save$Symbol <- NULL

degs_save <- degs_df
degs_save$Symbol <- NULL

write.csv2(expr_save, "Expression.csv", row.names = FALSE)
write.csv2(degs_save, "Genes_sig.csv", row.names = FALSE)

cat("--- DIFFERENTIAL EXPRESSION ANALYSIS COMPLETED SUCCESSFULLY ---\n")

# --- PCA Plot ---
cat("--- Generating PCA plot ---\n")

vsd <- tryCatch({
  vst(dds, blind = FALSE)
}, error = function(e) {
  message("Note: Too few genes for default VST. Using varianceStabilizingTransformation() instead.")
  varianceStabilizingTransformation(dds, blind = FALSE)
})

pca_data    <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, label = name)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text_repel(size = 4, show.legend = FALSE) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  theme_bw(base_size = 14) +
  ggtitle("PCA Plot of Samples") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("PCA_plot.png", plot = p_pca, width = 8, height = 6, dpi = 300)

# --- Volcano Plot ---
cat("--- Generating Volcano plot ---\n")

p_volcano <- ggplot(
  expr_annotated_df,
  aes(x = log2FoldChange, y = -log10(padj), color = Expression, shape = Expression, fill = Expression)
) +
  geom_point(alpha = 0.6, size = 2) +
  geom_text_repel(show.legend = FALSE, aes(label = Symbol), force = 2, nudge_y = 1, nudge_x = -0.25, color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dotted", linewidth = 0.5, color = "red") +
  geom_hline(yintercept = 1.30103, linetype = "dotted", linewidth = 0.4, color = "red") +
  xlab(expression("log2FoldChange")) +
  ylab("-log10(padj)") +
  scale_color_manual(values = c("Upregulated" = "firebrick", "Downregulated" = "dodgerblue", "No significant" = "grey25")) +
  scale_shape_manual(values = c("Upregulated" = 21, "Downregulated" = 21, "No significant" = 21)) +
  scale_fill_manual(values = c("Upregulated" = "firebrick1", "Downregulated" = "dodgerblue1", "No significant" = "grey50")) +
  theme_bw(base_size = 14) +
  theme(
    plot.title   = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.position = "right"
  ) +
  guides(color = guide_legend(override.aes = list(shape = 15, size = 4)))

ggsave("Volcano_DEGs.png", plot = p_volcano, width = 10, height = 6, dpi = 300)

# --- MA Plot ---
cat("--- Generating MA plot ---\n")

ma_df <- expr_annotated_df
ma_mat <- as.matrix(ma_df[, available_samples, drop = FALSE])
storage.mode(ma_mat) <- "numeric"
ma_df$Means <- log2(rowMeans(ma_mat, na.rm = TRUE) + 1)

p_ma <- ggplot(
  ma_df,
  aes(x = Means, y = log2FoldChange, color = Expression, shape = Expression, fill = Expression)
) +
  geom_point(alpha = 0.6, size = 2) +
  xlab(expression("log2(Mean of normalized counts)")) +
  ylab("log2FoldChange") +
  geom_hline(yintercept = c(-1, 1), linetype = "dotted", linewidth = 0.4, color = "red") +
  scale_color_manual(values = c("Upregulated" = "firebrick", "Downregulated" = "dodgerblue", "No significant" = "grey25")) +
  scale_shape_manual(values = c("Upregulated" = 21, "Downregulated" = 21, "No significant" = 21)) +
  scale_fill_manual(values = c("Upregulated" = "firebrick1", "Downregulated" = "dodgerblue1", "No significant" = "grey50")) +
  geom_text_repel(show.legend = FALSE, aes(label = Symbol), force = 2, nudge_y = 1, nudge_x = -0.25, color = "black") +
  theme_bw(base_size = 14) +
  theme(
    plot.title   = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.position = "right"
  ) +
  guides(color = guide_legend(override.aes = list(shape = 15, size = 4)))

ggsave("MA_plot_DEGs.png", plot = p_ma, width = 10, height = 6, dpi = 300)

# --- Standard DEGs Heatmap ---
cat("--- Generating standard Heatmap ---\n")

cond_colors <- setNames(c("steelblue", "tomato"), c(ref_group, test_group))

if (nrow(degs_df) > 1 && length(available_samples) > 1) {
  sig_matrix_data <- as.matrix(dds_counts[degs_df$GeneID, available_samples, drop = FALSE])
  sig_matrix_scaled <- t(scale(t(log2(sig_matrix_data + 1))))
  sig_matrix_scaled[is.na(sig_matrix_scaled)] <- 0

  ha <- HeatmapAnnotation(
    Condition = col_data$condition,
    col = list(Condition = cond_colors),
    show_legend = c(Condition = TRUE),
    annotation_legend_param = list(
      Condition = list(title = "Condition", direction = "vertical")
    ),
    simple_anno_size = unit(0.4, "cm")
  )

  png("Heatmap_DEGs.png", width = 9, height = 8, units = "in", res = 300)
  ht <- Heatmap(
    sig_matrix_scaled,
    name = "Z-score",
    show_row_names = FALSE,
    column_title = "Differentially Expressed Genes Heatmap",
    top_annotation = ha,
    heatmap_legend_param = list(direction = "vertical"),
    heatmap_width = unit(6, "inch")
  )
  draw(ht, heatmap_legend_side = "right", merge_legends = TRUE, padding = unit(c(10, 15, 10, 10), "mm"))
  dev.off()
} else {
  message("Note: Not enough significant genes to generate a standard heatmap.")
}

# --- Top 10 DEGs Heatmap ---
cat("--- Generating Top 10 DEGs Heatmap ---\n")

if (nrow(degs_df) > 1 && length(available_samples) > 1) {
  top10_n    <- min(10, nrow(degs_df))
  top10_degs <- degs_df[order(degs_df$padj), , drop = FALSE][seq_len(top10_n), , drop = FALSE]

  top10_matrix_data   <- as.matrix(dds_counts[top10_degs$GeneID, available_samples, drop = FALSE])
  top10_matrix_scaled <- t(scale(t(log2(top10_matrix_data + 1))))
  top10_matrix_scaled[is.na(top10_matrix_scaled)] <- 0
  rownames(top10_matrix_scaled) <- top10_degs$GeneID

  ha_top10 <- HeatmapAnnotation(
    Condition = col_data$condition,
    col = list(Condition = cond_colors),
    show_legend = c(Condition = TRUE),
    annotation_legend_param = list(
      Condition = list(title = "Condition", direction = "vertical")
    ),
    simple_anno_size = unit(0.4, "cm")
  )

  png("Heatmap_Top10_DEGs.png", width = 9, height = 8, units = "in", res = 300)
  ht_top10 <- Heatmap(
    top10_matrix_scaled,
    name = "Z-score",
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 10, fontface = "bold"),
    column_title = paste0("Top ", top10_n, " DEGs Heatmap"),
    top_annotation = ha_top10,
    heatmap_legend_param = list(direction = "vertical"),
    heatmap_width = unit(6, "inch")
  )
  draw(ht_top10, heatmap_legend_side = "right", merge_legends = TRUE, padding = unit(c(10, 15, 10, 10), "mm"))
  dev.off()
} else {
  message("Note: Not enough significant DEGs to generate Top 10 heatmap.")
}

# --- Circos Plot Helper ---
n_ref      <- length(available_ref)
n_test     <- length(available_test)
max_height <- n_ref + n_test

plot_degs_circos <- function(input_degs_df, output_png, show_rownames = FALSE) {
  circos_df <- input_degs_df[order(input_degs_df$log2FoldChange), , drop = FALSE]
  circos_df$row_idx <- seq_len(nrow(circos_df))
  rownames(circos_df) <- circos_df$row_idx

  circos_mat <- as.matrix(circos_df[, rev(available_samples), drop = FALSE])
  storage.mode(circos_mat) <- "numeric"
  circos_mat <- log2(circos_mat + 1)
  circos_mat <- t(scale(t(circos_mat), scale = FALSE))
  circos_mat[is.na(circos_mat)] <- 100
  rownames(circos_mat) <- circos_df$GeneID

  col_fun_legend  <- colorRamp2(c(-2, 0, 2), c("blue", "black", "red"))
  col_fun_heatmap <- colorRamp2(c(-2, 0, 2, 100), c("blue", "black", "red", "white"))

  lfc_vals <- as.numeric(circos_df$log2FoldChange)
  names(lfc_vals) <- circos_df$row_idx
  ylim_lfc <- range(lfc_vals, na.rm = TRUE)
  if (!all(is.finite(ylim_lfc)) || ylim_lfc[1] == ylim_lfc[2]) {
    ylim_lfc <- c(-1, 1)
  }

  png(output_png, width = 12, height = 14, units = "in", res = 600)
  plot.new()
  circle_size <- unit(1, "snpc")
  pushViewport(viewport(x = 0.5, y = 1, width = circle_size, height = circle_size, just = c("center", "top")))
  par(omi = gridOMI(), new = TRUE)

  circos.par(track.margin = c(0.02, 0.01))

  if (show_rownames) {
    circos.heatmap(
      circos_mat,
      col = col_fun_heatmap,
      dend.side = NULL,
      rownames.side = "outside",
      track.height = 0.3,
      rownames.cex = 0.8,
      cluster = FALSE
    )
    label_track_idx <- 2
  } else {
    circos.heatmap(
      circos_mat,
      col = col_fun_heatmap,
      dend.side = NULL,
      rownames.side = NULL,
      track.height = 0.3,
      cluster = FALSE
    )
    label_track_idx <- 1
  }

  circos.track(ylim = ylim_lfc, track.height = 0.15, panel.fun = function(x, y) {
    current_subset <- CELL_META$subset
    if (length(current_subset) > 0) {
      y_sub <- lfc_vals[current_subset]
      if (!is.null(CELL_META$row_order)) {
        y_sub <- y_sub[CELL_META$row_order]
      }
      circos.lines(CELL_META$cell.xlim, c(0, 0), lty = 2, col = "grey")
      circos.points(pch = 16, x = seq_along(y_sub) - 0.5, y = y_sub, col = ifelse(y_sub > 0, "red", "blue"))
    }
  }, cell.padding = c(0.02, 0, 0.02, 0))

  circos.track(track.index = label_track_idx, panel.fun = function(x, y) {
    circos.rect(
      CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
      CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), n_ref,
      col = "white", border = "black"
    )
    circos.text(
      CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), n_ref / 2,
      ref_group, cex = 1, facing = "clockwise"
    )

    circos.rect(
      CELL_META$cell.xlim[2] + convert_x(1, "mm"), n_ref,
      CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), max_height,
      col = "white", border = "black"
    )
    circos.text(
      CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), n_ref + (n_test / 2),
      test_group, cex = 1, facing = "clockwise"
    )
  }, bg.border = NA)

  lgd_expr <- ComplexHeatmap::Legend(
    title = "Z-score", col_fun = col_fun_legend, direction = "horizontal",
    labels_gp = gpar(fontsize = 10), title_gp = gpar(fontsize = 12),
    grid_width = unit(2, "cm"), grid_height = unit(4, "mm")
  )
  lgd_lfc <- Legend(
    at = c("Downregulated", "Upregulated"), type = "points",
    legend_gp = gpar(col = c("blue", "red")), title = "log2FoldChange",
    labels_gp = gpar(fontsize = 10), title_gp = gpar(fontsize = 12),
    grid_width = unit(0.4, "cm"), grid_height = unit(4, "mm"), background = "white"
  )

  upViewport()
  lgd_list <- packLegend(lgd_expr, lgd_lfc, direction = "horizontal")
  draw(lgd_list, y = unit(1, "npc") - circle_size, just = "top")

  circos.clear()
  dev.off()
}

# --- Circos Plot: All DEGs ---
cat("--- Generating Circos plot for all DEGs ---\n")

if (nrow(degs_df) == 0) {
  message("No significant differentially expressed genes found (degs_df is empty). Skipping Circos plot.")
} else {
  plot_degs_circos(degs_df, "circos_all_degs.png", show_rownames = FALSE)
  cat("--- Circos plot for all DEGs generated successfully ---\n")
}

# --- Circos Plot: Top 50 DEGs ---
cat("--- Generating Circos plot for Top 50 DEGs ---\n")

if (nrow(degs_df) == 0) {
  message("No significant differentially expressed genes found (degs_df is empty). Skipping Top 50 Circos plot.")
} else {
  n_top50    <- min(50, nrow(degs_df))
  top50_degs <- degs_df[order(degs_df$padj), , drop = FALSE][seq_len(n_top50), , drop = FALSE]
  plot_degs_circos(top50_degs, "circos_top50_degs.png", show_rownames = TRUE)
  cat("--- Circos plot for Top 50 DEGs generated successfully ---\n")
}

cat("--- ALL DESeq2 ANALYSIS AND PLOTS COMPLETED SUCCESSFULLY ---\n")
