#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("Usage: Rscript degs_dels_hybrid.R <genes_sig.csv> <expression.csv> <cpc2_results.txt> <merged.gtf> <samples.csv>")
}

genes_sig_file   <- args[1]
expression_file  <- args[2]
cpc2_file        <- args[3]
gtf_file         <- args[4]
samples_csv_path <- args[5]

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(rtracklayer)
  library(gridBase)
})

options(scipen = 999)
options(ggrepel.max.overlaps = Inf)

cat("--- Loading samples.csv to determine groups ---\n")
samples_df <- read.csv(samples_csv_path, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% colnames(samples_df))) {
  stop("The samples.csv file must contain 'sample' and 'group' columns!")
}
samples_df$sample <- trimws(as.character(samples_df$sample))
samples_df$group  <- trimws(as.character(samples_df$group))

unique_groups <- unique(samples_df$group)
if (length(unique_groups) < 2) {
  stop("The samples.csv file must contain at least two different groups for comparison!")
}

ref_group  <- unique_groups[1]
test_group <- unique_groups[2]

cat("Reference group (ref):", ref_group, "\n")
cat("Test group (test):", test_group, "\n")

samples_ref  <- samples_df %>% filter(group == ref_group) %>% pull(sample)
samples_test <- samples_df %>% filter(group == test_group) %>% pull(sample)
sample_names <- c(samples_ref, samples_test)

cat("--- Loading GTF file ---\n")
gtf <- import(gtf_file)
gtf_df <- as.data.frame(gtf)
gtf_tx <- gtf_df[gtf_df$type %in% "transcript", , drop = FALSE]
if (nrow(gtf_tx) == 0 && "transcript_id" %in% colnames(gtf_df)) {
  gtf_tx <- gtf_df[!is.na(gtf_df$transcript_id), , drop = FALSE]
}
gtf_tx_to_gene <- unique(gtf_tx[, c("transcript_id", "gene_id"), drop = FALSE])
gtf_tx_to_gene <- gtf_tx_to_gene[!duplicated(gtf_tx_to_gene$transcript_id), , drop = FALSE]

cat("--- Loading input files ---\n")
genes_sig     <- read.csv2(genes_sig_file, stringsAsFactors = FALSE, check.names = FALSE)
expression_df <- read.csv2(expression_file, stringsAsFactors = FALSE, check.names = FALSE)

available_ref     <- intersect(samples_ref, colnames(expression_df))
available_test    <- intersect(samples_test, colnames(expression_df))
available_samples <- c(available_ref, available_test)

genes_sig$Transcripts <- NULL

gene_hybrid_status <- data.frame()

if (file.exists(cpc2_file) && file.info(cpc2_file)$size > 0) {
  cpc2 <- read.delim(cpc2_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  cpc2_id_col <- intersect(c("#ID", "X.ID", "transcript_id", "ID"), colnames(cpc2))[1]

  if (!is.na(cpc2_id_col) && "label" %in% colnames(cpc2) && nrow(cpc2) > 0) {
    cpc2_merged <- merge(cpc2, gtf_tx_to_gene, by.x = cpc2_id_col, by.y = "transcript_id")

    if (nrow(cpc2_merged) > 0) {
      gene_hybrid_status <- cpc2_merged %>%
        mutate(is_nc = tolower(label) %in% c("noncoding", "non-coding")) %>%
        group_by(gene_id) %>%
        summarise(
          Total_Isoforms          = n(),
          Protein_Coding_Isoforms = sum(!is_nc),
          Non_Coding_Isoforms     = sum(is_nc),
          Transcripts = case_when(
            Protein_Coding_Isoforms > 0 & Non_Coding_Isoforms > 0  ~ "Hybrid",
            Protein_Coding_Isoforms > 0 & Non_Coding_Isoforms == 0 ~ "DEGs",
            Protein_Coding_Isoforms == 0 & Non_Coding_Isoforms > 0 ~ "DELs",
            TRUE ~ "Other"
          ),
          .groups = "drop"
        )
    }
  }
}

if (nrow(gene_hybrid_status) > 0) {
  genes_sig <- merge(genes_sig, gene_hybrid_status, by.x = "GeneID", by.y = "gene_id", all.x = TRUE)
  genes_sig$Transcripts[is.na(genes_sig$Transcripts)] <- "DEGs"
} else {
  genes_sig$Total_Isoforms          <- NA_integer_
  genes_sig$Protein_Coding_Isoforms <- NA_integer_
  genes_sig$Non_Coding_Isoforms     <- NA_integer_
  genes_sig$Transcripts             <- if (nrow(genes_sig) > 0) "DEGs" else character(0)
}

write.csv2(genes_sig, "Genes_sig_with_coding_potential.csv", row.names = FALSE)

genes_sig_meta <- genes_sig[, c(
  "GeneID",
  "Total_Isoforms",
  "Protein_Coding_Isoforms",
  "Non_Coding_Isoforms",
  "Expression",
  "Transcripts"
), drop = FALSE]

expr_merged <- merge(expression_df, genes_sig_meta, by = "GeneID", all.x = TRUE)
expr_merged$log2FoldChange <- as.numeric(expr_merged$log2FoldChange)
expr_merged$padj           <- as.numeric(expr_merged$padj)
expr_merged$Expression[is.na(expr_merged$Expression)]   <- "No significant"
expr_merged$Transcripts[is.na(expr_merged$Transcripts)] <- "No significant"
expr_merged$Symbol <- NA_character_

# --- Volcano Plot ---
cat("--- Generating Volcano plot with Hybrid / DELs / DEGs split ---\n")

p_volcano <- ggplot(
  expr_merged,
  aes(x = log2FoldChange, y = -log10(padj), color = Transcripts, shape = Expression, fill = Transcripts)
) +
  geom_point(alpha = 0.7, size = 2) +
  geom_text_repel(show.legend = FALSE, aes(label = Symbol), force = 2, nudge_y = 1, nudge_x = -0.25, color = "black") +
  geom_vline(xintercept = c(-1, 1), linetype = "dotted", linewidth = 0.5, color = "red") +
  geom_hline(yintercept = 1.30103, linetype = "dotted", linewidth = 0.4, color = "red") +
  xlab(expression("log2FoldChange")) +
  ylab("-log10(padj)") +
  scale_color_manual(values = c("DELs" = "blue3", "DEGs" = "green3", "Hybrid" = "purple3", "No significant" = "grey25")) +
  scale_shape_manual(values = c("Upregulated" = 21, "Downregulated" = 24, "No significant" = 22)) +
  scale_fill_manual(values = c("DELs" = "blue", "DEGs" = "green", "Hybrid" = "purple", "No significant" = "grey50")) +
  theme_bw(base_size = 14) +
  theme(
    plot.title   = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.position = "right"
  ) +
  guides(color = guide_legend(override.aes = list(shape = 15, size = 4)))

ggsave("Volcano_DEGs_DELs_Hybrid.png", plot = p_volcano, width = 6, height = 6, dpi = 300)

# --- MA Plot ---
cat("--- Generating MA plot with Hybrid / DELs / DEGs split ---\n")

ma_df <- expr_merged
match_samples <- intersect(sample_names, colnames(ma_df))

if (length(match_samples) > 0) {
  ma_mat <- as.matrix(ma_df[, match_samples, drop = FALSE])
  storage.mode(ma_mat) <- "numeric"
  ma_df$Means <- log2(rowMeans(ma_mat, na.rm = TRUE) + 1)
} else {
  ma_df$Means <- 0
}

p_ma <- ggplot(
  ma_df,
  aes(x = Means, y = log2FoldChange, color = Transcripts, shape = Expression, fill = Transcripts)
) +
  geom_point(alpha = 0.7, size = 2) +
  xlab(expression("log2(Mean of normalized counts)")) +
  ylab("log2FoldChange") +
  geom_hline(yintercept = c(-1, 1), linetype = "dotted", linewidth = 0.4, color = "red") +
  scale_color_manual(values = c("DELs" = "blue3", "DEGs" = "green3", "Hybrid" = "purple3", "No significant" = "grey25")) +
  scale_shape_manual(values = c("Upregulated" = 21, "Downregulated" = 24, "No significant" = 22)) +
  scale_fill_manual(values = c("DELs" = "blue", "DEGs" = "green", "Hybrid" = "purple", "No significant" = "grey50")) +
  geom_text_repel(show.legend = FALSE, aes(label = Symbol), force = 2, nudge_y = 1, nudge_x = -0.25, color = "black") +
  theme_bw(base_size = 14) +
  theme(
    plot.title   = element_blank(),
    axis.title.x = element_text(size = 16),
    axis.title.y = element_text(size = 16),
    legend.position = "right"
  ) +
  guides(color = guide_legend(override.aes = list(shape = 15, size = 4)))

ggsave("MA_plot_DEGs_DELs_Hybrid.png", plot = p_ma, width = 10, height = 6, dpi = 300)

# --- Per-Gene Pairwise Correlation Analysis ---
cat("--- Generating Per-Gene Pairwise Correlation Analysis ---\n")

summary_per_gene_corr <- data.frame(
  GeneID1     = character(0),
  GeneID2     = character(0),
  Correlation = numeric(0),
  P_Value     = numeric(0),
  Category1   = character(0),
  Category2   = character(0),
  FDR         = numeric(0),
  stringsAsFactors = FALSE
)

if ("GeneID" %in% colnames(expr_merged) && length(available_samples) > 2) {
  gene_lists <- list(
    DEGs   = expr_merged %>% filter(Transcripts == "DEGs") %>% pull(GeneID),
    DELs   = expr_merged %>% filter(Transcripts == "DELs") %>% pull(GeneID),
    Hybrid = expr_merged %>% filter(Transcripts == "Hybrid") %>% pull(GeneID)
  )

  expr_mat <- as.matrix(expression_df[, available_samples, drop = FALSE])
  storage.mode(expr_mat) <- "numeric"
  rownames(expr_mat) <- expression_df$GeneID

  category_pairs <- combn(names(gene_lists), 2, simplify = FALSE)

  for (pair in category_pairs) {
    cat1 <- pair[1]
    cat2 <- pair[2]

    genes1 <- intersect(gene_lists[[cat1]], rownames(expr_mat))
    genes2 <- intersect(gene_lists[[cat2]], rownames(expr_mat))

    if (length(genes1) > 0 && length(genes2) > 0) {
      sub1 <- expr_mat[genes1, , drop = FALSE]
      sub2 <- expr_mat[genes2, , drop = FALSE]

      cor_matrix <- suppressWarnings(cor(t(sub1), t(sub2), method = "pearson", use = "complete.obs"))
      rownames(cor_matrix) <- rownames(sub1)
      colnames(cor_matrix) <- rownames(sub2)

      n_samples <- ncol(sub1)
      denom <- pmax(1 - cor_matrix^2, .Machine$double.eps)
      t_stat <- cor_matrix * sqrt((n_samples - 2) / denom)
      pval_matrix <- ifelse(
        is.na(cor_matrix),
        NA_real_,
        ifelse(abs(cor_matrix) >= 1, 0, 2 * pt(-abs(t_stat), df = n_samples - 2))
      )
      rownames(pval_matrix) <- rownames(sub1)
      colnames(pval_matrix) <- rownames(sub2)

      df_cor  <- as.data.frame(as.table(cor_matrix), stringsAsFactors = FALSE)
      colnames(df_cor)  <- c("GeneID1", "GeneID2", "Correlation")

      df_pval <- as.data.frame(as.table(pval_matrix), stringsAsFactors = FALSE)
      colnames(df_pval) <- c("GeneID1", "GeneID2", "P_Value")

      pair_df <- merge(df_cor, df_pval, by = c("GeneID1", "GeneID2"))
      pair_df$Category1 <- cat1
      pair_df$Category2 <- cat2

      pair_df <- pair_df %>%
        filter(!is.na(Correlation)) %>%
        mutate(
          Correlation = round(Correlation, 4),
          FDR         = p.adjust(P_Value, method = "fdr")
        )

      summary_per_gene_corr <- rbind(summary_per_gene_corr, pair_df)
    }
  }

  if (nrow(summary_per_gene_corr) > 0) {
    write.csv2(summary_per_gene_corr, "per_gene_pairwise_categories_correlation.csv", row.names = FALSE)
    cat("Saved per-gene correlation table to: per_gene_pairwise_categories_correlation.csv\n")
  } else {
    message("Note: No valid per-gene correlations could be calculated.")
  }
} else {
  message("Note: Missing required columns or fewer than 3 samples for per-gene correlation analysis.")
}

# --- Separate Heatmaps for DEGs, DELs, Hybrid ---
cat("--- Generating Separate Heatmaps for DEGs, DELs, Hybrid ---\n")

categories_list <- c("DEGs", "DELs", "Hybrid")
cond_colors <- setNames(c("steelblue", "tomato"), c(ref_group, test_group))
cond_vector <- factor(
  c(rep(ref_group, length(available_ref)), rep(test_group, length(available_test))),
  levels = c(ref_group, test_group)
)

for (cat_name in categories_list) {
  sub_df <- expr_merged %>% filter(Transcripts == cat_name & Expression != "No significant")
  if (nrow(sub_df) > 1 && length(available_samples) > 1) {
    expr_sub <- expression_df[expression_df$GeneID %in% sub_df$GeneID, , drop = FALSE]
    if (nrow(expr_sub) > 1) {
      mat_data <- as.matrix(expr_sub[, available_samples, drop = FALSE])
      storage.mode(mat_data) <- "numeric"
      rownames(mat_data) <- expr_sub$GeneID

      mat_scaled <- t(scale(t(log2(mat_data + 1))))
      mat_scaled[is.na(mat_scaled)] <- 0

      ha <- HeatmapAnnotation(
        Condition = cond_vector,
        col = list(Condition = cond_colors),
        simple_anno_size = unit(0.4, "cm")
      )

      png(paste0("Heatmap_", cat_name, ".png"), width = 9, height = 8, units = "in", res = 300)
      ht <- Heatmap(
        mat_scaled,
        name = "Z-score",
        show_row_names = FALSE,
        column_title = paste0("Heatmap for ", cat_name),
        top_annotation = ha,
        heatmap_width = unit(6, "inch")
      )
      draw(ht, heatmap_legend_side = "right", merge_legends = TRUE)
      dev.off()
    }
  }
}

# --- Top 10 Heatmaps per Category ---
cat("--- Generating Top 10 Heatmaps for DEGs, DELs, Hybrid ---\n")

for (cat_name in categories_list) {
  top_sub <- expr_merged %>%
    filter(Transcripts == cat_name) %>%
    arrange(padj) %>%
    head(10)

  if (nrow(top_sub) > 1 && length(available_samples) > 1) {
    mat_data <- as.matrix(top_sub[, available_samples, drop = FALSE])
    storage.mode(mat_data) <- "numeric"

    row_labels <- ifelse(is.na(top_sub$Symbol) | top_sub$Symbol == "", top_sub$GeneID, top_sub$Symbol)
    rownames(mat_data) <- row_labels

    mat_scaled <- t(scale(t(log2(mat_data + 1))))
    mat_scaled[is.na(mat_scaled)] <- 0

    ha_top <- HeatmapAnnotation(
      Condition = cond_vector,
      col = list(Condition = cond_colors),
      simple_anno_size = unit(0.4, "cm")
    )

    png(paste0("Heatmap_Top10_", cat_name, ".png"), width = 9, height = 8, units = "in", res = 300)
    ht_top <- Heatmap(
      mat_scaled,
      name = "Z-score",
      show_row_names = TRUE,
      row_names_gp = gpar(fontsize = 10, fontface = "bold"),
      column_title = paste0("Top ", nrow(mat_scaled), " ", cat_name, " Heatmap"),
      top_annotation = ha_top
    )
    draw(ht_top, heatmap_legend_side = "right", merge_legends = TRUE)
    dev.off()
  }
}

# --- 3-Sector Circos Plot ---
cat("--- Generating Circos Plot for DEGs, DELs, Hybrid ---\n")

filtered_df <- expr_merged %>%
  filter(Transcripts %in% categories_list & Expression != "No significant")

gene_counts <- sapply(categories_list, function(cat_name) sum(filtered_df$Transcripts == cat_name))
cat("Gene counts per category for Circos plot:\n")
print(gene_counts)

if (any(gene_counts < 2) || length(available_samples) < 2) {
  failing_cats <- names(gene_counts[gene_counts < 2])
  warning(paste0(
    "Skipping Circos plot generation! Categories with fewer than 2 genes: ",
    paste(failing_cats, collapse = ", "),
    ". hclust requires at least 2 objects per sector."
  ))
} else {
  types_subset <- intersect(categories_list, unique(filtered_df$Transcripts))
  filtered_df$Transcripts <- factor(filtered_df$Transcripts, levels = types_subset)

  circos_df <- filtered_df[order(filtered_df$Transcripts), , drop = FALSE]
  circos_df$row_idx <- seq_len(nrow(circos_df))
  rownames(circos_df) <- circos_df$row_idx

  circos_gene_index <- circos_df[, c("GeneID", "row_idx"), drop = FALSE]

  corr_sig <- summary_per_gene_corr[
    !is.na(summary_per_gene_corr$FDR) &
      summary_per_gene_corr$FDR < 0.05 &
      !is.na(summary_per_gene_corr$Correlation) &
      abs(summary_per_gene_corr$Correlation) > 0.99,
    , drop = FALSE
  ]

  if (nrow(corr_sig) > 0) {
    corr_sig <- merge(corr_sig, circos_gene_index, by.x = "GeneID1", by.y = "GeneID")
    names(corr_sig)[names(corr_sig) == "row_idx"] <- "row_idx_1"

    corr_sig <- merge(corr_sig, circos_gene_index, by.x = "GeneID2", by.y = "GeneID")
    names(corr_sig)[names(corr_sig) == "row_idx"] <- "row_idx_2"
  }

  circos_expr_mat <- as.matrix(circos_df[, available_samples, drop = FALSE])
  storage.mode(circos_expr_mat) <- "numeric"
  rownames(circos_expr_mat) <- circos_df$row_idx

  circos_expr_centered <- log2(circos_expr_mat + 1)
  circos_expr_centered <- t(scale(t(circos_expr_centered), scale = FALSE))
  circos_expr_centered[is.na(circos_expr_centered)] <- 0

  split_sizes <- sapply(types_subset, function(t_name) sum(circos_df$Transcripts == t_name))
  split_factor <- factor(rep(types_subset, split_sizes), levels = types_subset)

  idx_list <- split(seq_len(nrow(circos_df)), circos_df$Transcripts)
  offset_map <- c(DEGs = 0, DELs = 200, Hybrid = 300)

  matrix_parts <- list()
  for (t_name in types_subset) {
    if (length(idx_list[[t_name]]) > 0) {
      part <- circos_expr_centered[idx_list[[t_name]], , drop = FALSE]
      off <- unname(offset_map[t_name])
      if (off != 0) {
        part <- ifelse(part >= 0, part + off, part - off)
      }
      matrix_parts[[t_name]] <- part
    }
  }

  sample_cols_rev <- rev(available_samples)
  heatmap_circos_mat <- do.call(rbind, matrix_parts)
  heatmap_circos_mat <- heatmap_circos_mat[, sample_cols_rev, drop = FALSE]

  col_fun_main <- colorRamp2(
    c(-302, -300, -202, -200, -2, 0, 2, 200, 202, 300, 302),
    c("green", "black", "blue", "black", "green", "black", "red", "black", "red", "black", "yellow")
  )

  png("circos_DEGs_DELs_Hybrid.png", width = 14, height = 16, units = "in", res = 600)
  plot.new()
  circle_size <- unit(1, "snpc")
  pushViewport(viewport(x = 0.5, y = 1, width = circle_size, height = circle_size, just = c("center", "top")))
  par(omi = gridOMI(), new = TRUE)

  circos.par(gap.after = rep(8, length(types_subset)), track.margin = c(0.02, 0.01))

  circos.heatmap(
    heatmap_circos_mat,
    split = split_factor,
    col = col_fun_main,
    dend.side = NULL,
    track.height = 0.4
  )

  n_ref <- length(available_ref)
  n_test <- length(available_test)
  total_samples <- n_ref + n_test

  for (i in seq_along(types_subset)) {
    circos.track(track.index = 1, ylim = c(0, total_samples), panel.fun = function(x, y) {
      if (CELL_META$sector.numeric.index == i) {
        circos.rect(
          CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
          CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), n_ref,
          col = "white", border = "black"
        )
        circos.text(
          CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), n_ref / 2,
          ref_group, cex = 0.9, facing = "clockwise"
        )

        circos.rect(
          CELL_META$cell.xlim[2] + convert_x(1, "mm"), n_ref,
          CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), total_samples,
          col = "white", border = "black"
        )
        circos.text(
          CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), n_ref + (n_test / 2),
          test_group, cex = 0.9, facing = "clockwise"
        )
      }
    }, bg.border = NA)
  }

  lfc_vals <- as.numeric(circos_df$log2FoldChange)
  names(lfc_vals) <- seq_len(nrow(circos_df))
  ylim_lfc <- range(lfc_vals, na.rm = TRUE)
  if (!all(is.finite(ylim_lfc)) || ylim_lfc[1] == ylim_lfc[2]) {
    ylim_lfc <- c(-1, 1)
  }

  circos.track(ylim = ylim_lfc, track.height = 0.15, panel.fun = function(x, y) {
    current_subset <- CELL_META$subset
    if (length(current_subset) > 0) {
      y_sub <- lfc_vals[current_subset]
      if (!is.null(CELL_META$row_order)) {
        y_sub <- y_sub[CELL_META$row_order]
      }
      circos.lines(CELL_META$cell.xlim, c(0, 0), lty = 2, col = "grey")
      circos.points(pch = 16, seq_along(y_sub) - 0.5, y_sub, col = ifelse(y_sub > 0, "red", "blue"))
    }
  }, cell.padding = c(0.02, 0, 0.02, 0))

  has_pos_degs_hybrid <- FALSE
  has_pos_dels_hybrid <- FALSE
  has_pos_degs_dels   <- FALSE
  has_neg_degs_hybrid <- FALSE
  has_neg_dels_hybrid <- FALSE
  has_neg_degs_dels   <- FALSE

  if (nrow(corr_sig) > 0) {
    for (i in seq_len(nrow(corr_sig))) {
      c1 <- as.character(corr_sig$Category1[i])
      c2 <- as.character(corr_sig$Category2[i])
      r_val <- corr_sig$Correlation[i]
      pair_str <- paste(sort(c(c1, c2)), collapse = "-")

      if (r_val > 0 && pair_str == "DEGs-Hybrid") {
        circos.heatmap.link(corr_sig$row_idx_1[i], corr_sig$row_idx_2[i], col = "cyan4")
        has_pos_degs_hybrid <- TRUE
      } else if (r_val > 0 && pair_str == "DELs-Hybrid") {
        circos.heatmap.link(corr_sig$row_idx_1[i], corr_sig$row_idx_2[i], col = "blue")
        has_pos_dels_hybrid <- TRUE
      } else if (r_val > 0 && pair_str == "DEGs-DELs") {
        circos.heatmap.link(corr_sig$row_idx_1[i], corr_sig$row_idx_2[i], col = "springgreen3")
        has_pos_degs_dels <- TRUE
      } else if (r_val < 0 && pair_str == "DEGs-Hybrid") {
        circos.heatmap.link(corr_sig$row_idx_1[i], corr_sig$row_idx_2[i], col = "purple")
        has_neg_degs_hybrid <- TRUE
      } else if (r_val < 0 && pair_str == "DELs-Hybrid") {
        circos.heatmap.link(corr_sig$row_idx_1[i], corr_sig$row_idx_2[i], col = "orange3")
        has_neg_dels_hybrid <- TRUE
      } else if (r_val < 0 && pair_str == "DEGs-DELs") {
        circos.heatmap.link(corr_sig$row_idx_1[i], corr_sig$row_idx_2[i], col = "brown")
        has_neg_degs_dels <- TRUE
      }
    }
  }

  col_fun_degs   <- colorRamp2(c(-2, 0, 2), c("green", "black", "red"))
  col_fun_dels   <- colorRamp2(c(-2, 0, 2), c("blue", "black", "red"))
  col_fun_hybrid <- colorRamp2(c(-2, 0, 2), c("green", "black", "yellow"))

  active_legends <- list()

  if ("DEGs" %in% types_subset && sum(circos_df$Transcripts == "DEGs") > 0) {
    active_legends$degs <- ComplexHeatmap::Legend(
      title = "DEGs Z-score", col_fun = col_fun_degs, direction = "horizontal",
      labels_gp = gpar(fontsize = 10), title_gp = gpar(fontsize = 12),
      grid_width = unit(2, "cm"), grid_height = unit(4, "mm"), background = "white"
    )
  }
  if ("DELs" %in% types_subset && sum(circos_df$Transcripts == "DELs") > 0) {
    active_legends$dels <- ComplexHeatmap::Legend(
      title = "DELs Z-score", col_fun = col_fun_dels, direction = "horizontal",
      labels_gp = gpar(fontsize = 10), title_gp = gpar(fontsize = 12),
      grid_width = unit(2, "cm"), grid_height = unit(4, "mm"), background = "white"
    )
  }
  if ("Hybrid" %in% types_subset && sum(circos_df$Transcripts == "Hybrid") > 0) {
    active_legends$hybrid <- ComplexHeatmap::Legend(
      title = "Hybrid Z-score", col_fun = col_fun_hybrid, direction = "horizontal",
      labels_gp = gpar(fontsize = 10), title_gp = gpar(fontsize = 12),
      grid_width = unit(2, "cm"), grid_height = unit(4, "mm"), background = "white"
    )
  }

  if (nrow(circos_df) > 0) {
    active_legends$log2fc <- Legend(
      at = c("Downregulated", "Upregulated"), type = "points",
      legend_gp = gpar(col = c("blue", "red")), title = "log2FC",
      labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(0.5, "cm"), grid_height = unit(5, "mm"), background = "white"
    )
  }

  pos_link_labels <- c("DEGs - Hybrid", "DELs - Hybrid", "DEGs - DELs")[c(has_pos_degs_hybrid, has_pos_dels_hybrid, has_pos_degs_dels)]
  pos_link_colors <- c("cyan4", "blue", "springgreen3")[c(has_pos_degs_hybrid, has_pos_dels_hybrid, has_pos_degs_dels)]
  if (length(pos_link_labels) > 0) {
    active_legends$links_pos <- Legend(
      at = pos_link_labels, type = "lines", legend_gp = gpar(col = pos_link_colors, lwd = 2),
      title = "Pos. Links", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(0.5, "cm"), grid_height = unit(5, "mm"), background = "white"
    )
  }

  neg_link_labels <- c("DEGs - Hybrid", "DELs - Hybrid", "DEGs - DELs")[c(has_neg_degs_hybrid, has_neg_dels_hybrid, has_neg_degs_dels)]
  neg_link_colors <- c("purple", "orange3", "brown")[c(has_neg_degs_hybrid, has_neg_dels_hybrid, has_neg_degs_dels)]
  if (length(neg_link_labels) > 0) {
    active_legends$links_neg <- Legend(
      at = neg_link_labels, type = "lines", legend_gp = gpar(col = neg_link_colors, lwd = 2),
      title = "Neg. Links", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(0.5, "cm"), grid_height = unit(5, "mm"), background = "white"
    )
  }

  upViewport()

  if (length(active_legends) > 0) {
    lgd_list <- do.call(packLegend, c(active_legends, list(direction = "horizontal", gap = unit(5, "mm"))))
    draw(lgd_list, y = unit(1, "npc") - circle_size, just = "top")
  }

  circos.clear()
  dev.off()

  cat("--- Circos plot generated successfully ---\n")
}
