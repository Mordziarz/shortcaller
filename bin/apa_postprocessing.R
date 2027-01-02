#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript apa_postprocessing.R <dapars2_all_chr.tsv> <samples.csv> [delta_pdui_cutoff] [padj_cutoff]")
}

dapars_file       <- args[1]
samples_csv       <- args[2]
delta_pdui_cutoff <- if (length(args) >= 3) as.numeric(args[3]) else 0.15
padj_cutoff       <- if (length(args) >= 4) as.numeric(args[4]) else 0.05

suppressPackageStartupMessages({
  library(limma)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

options(scipen = 999)
options(ggrepel.max.overlaps = Inf)

cat("--- STARTING APA POSTPROCESSING (DaPars2 + limma arcsin-sqrt PDUI) ---\n")

samples_df <- read.csv(samples_csv, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% colnames(samples_df))) {
  stop("The samples.csv file must contain 'sample' and 'group' columns!")
}
samples_df$sample <- trimws(as.character(samples_df$sample))
samples_df$group  <- trimws(as.character(samples_df$group))

unique_groups <- unique(samples_df$group)
if (length(unique_groups) < 2) {
  stop("The samples.csv file must contain at least two different groups!")
}

ref_group  <- unique_groups[1]
test_group <- unique_groups[2]

samples_ref  <- samples_df %>% filter(group == ref_group) %>% pull(sample)
samples_test <- samples_df %>% filter(group == test_group) %>% pull(sample)

cat("Reference group (G1):", ref_group, "\n")
cat("Test group (G2):", test_group, "\n")

write_empty_apa_outputs <- function() {
  empty_df <- data.frame(
    Event_ID               = character(0),
    Transcript_ID          = character(0),
    GeneID                 = character(0),
    Chrom                  = character(0),
    Strand                 = character(0),
    Loci                   = character(0),
    Predicted_Proximal_APA = numeric(0),
    Mean_PDUI_G1           = numeric(0),
    Mean_PDUI_G2           = numeric(0),
    Delta_PDUI             = numeric(0),
    Effect_Arcsin          = numeric(0),
    t_stat                 = numeric(0),
    P_Value                = numeric(0),
    padj                   = numeric(0),
    APA_Status             = character(0),
    stringsAsFactors       = FALSE
  )
  write.csv2(empty_df, "All_apa.csv", row.names = FALSE)
  write.csv2(empty_df, "APA_significant_results.csv", row.names = FALSE)
}

if (!file.exists(dapars_file) || file.info(dapars_file)$size == 0) {
  message("DaPars2 output file is empty. Writing empty APA tables.")
  write_empty_apa_outputs()
  quit(save = "no", status = 0)
}

apa_dt <- fread(dapars_file, sep = "\t", header = TRUE, data.table = FALSE, check.names = FALSE)
if (nrow(apa_dt) == 0) {
  message("No APA events detected by DaPars2. Writing empty APA tables.")
  write_empty_apa_outputs()
  quit(save = "no", status = 0)
}

# Normalize sample column names exported by DaPars2 (strip path, .bedgraph/.wig, _PDUI)
meta_cols       <- intersect(c("Gene", "fit_value", "Predicted_Proximal_APA", "Loci"), colnames(apa_dt))
raw_sample_cols <- setdiff(colnames(apa_dt), meta_cols)

clean_sample_name <- function(x) {
  x <- basename(x)
  x <- sub("_PDUI$", "", x)
  x <- sub("\\.(bedgraph|bg|wig)$", "", x, ignore.case = TRUE)
  x
}

colnames(apa_dt)[match(raw_sample_cols, colnames(apa_dt))] <- vapply(
  raw_sample_cols, clean_sample_name, character(1)
)

available_ref     <- intersect(samples_ref, colnames(apa_dt))
available_test    <- intersect(samples_test, colnames(apa_dt))
available_samples <- c(available_ref, available_test)

if (length(available_ref) == 0 || length(available_test) == 0) {
  stop("No matching sample names for both groups between samples.csv and DaPars2 output!")
}

# Parse DaPars2 Gene column: transcript_id|gene_id|chrom|strand
apa_dt <- apa_dt[!duplicated(apa_dt$Gene), , drop = FALSE]
gene_parts <- tstrsplit(as.character(apa_dt$Gene), "\\|", fixed = FALSE, fill = NA_character_)
apa_dt$Event_ID      <- as.character(apa_dt$Gene)
apa_dt$Transcript_ID <- if (length(gene_parts) >= 1) gene_parts[[1]] else apa_dt$Event_ID
apa_dt$GeneID        <- if (length(gene_parts) >= 2) gene_parts[[2]] else apa_dt$Transcript_ID
apa_dt$Chrom         <- if (length(gene_parts) >= 3) gene_parts[[3]] else NA_character_
apa_dt$Strand        <- if (length(gene_parts) >= 4) gene_parts[[4]] else NA_character_

for (s in available_samples) {
  apa_dt[[s]] <- suppressWarnings(as.numeric(apa_dt[[s]]))
}

# Require valid PDUI in >=60% of replicates in both groups (e.g. >=3/4, >=2/3, 2/2) and >=3 total
min_req <- function(n) if (n <= 1L) n else max(2L, as.integer(ceiling(n * 0.6)))
min_n_ref  <- min_req(length(available_ref))
min_n_test <- min_req(length(available_test))

pdui_ref_mat  <- as.matrix(apa_dt[, available_ref,  drop = FALSE])
pdui_test_mat <- as.matrix(apa_dt[, available_test, drop = FALSE])

n_valid_ref  <- rowSums(!is.na(pdui_ref_mat))
n_valid_test <- rowSums(!is.na(pdui_test_mat))

keep_idx <- which(
  n_valid_ref >= min_n_ref &
    n_valid_test >= min_n_test &
    (n_valid_ref + n_valid_test) >= 3L
)
apa_dt <- apa_dt[keep_idx, , drop = FALSE]

if (nrow(apa_dt) == 0) {
  message("No APA events passed replicate coverage filtering. Writing empty APA tables.")
  write_empty_apa_outputs()
  quit(save = "no", status = 0)
}

# Filter out constant (zero-variance) 3' UTRs before empirical Bayes and BH adjustment
pdui_all_mat <- as.matrix(apa_dt[, available_samples, drop = FALSE])
storage.mode(pdui_all_mat) <- "numeric"
row_sd <- apply(pdui_all_mat, 1, sd, na.rm = TRUE)
n_const <- sum(is.na(row_sd) | row_sd <= 1e-6)
apa_dt <- apa_dt[!is.na(row_sd) & row_sd > 1e-6, , drop = FALSE]

if (n_const > 0) {
  message(sprintf("Filtered %d constant (zero-variance) 3' UTRs before limma testing.", n_const))
}

if (nrow(apa_dt) == 0) {
  message("No variable APA events remaining after variance filtering. Writing empty APA tables.")
  write_empty_apa_outputs()
  quit(save = "no", status = 0)
}

pdui_ref_mat  <- as.matrix(apa_dt[, available_ref,  drop = FALSE])
pdui_test_mat <- as.matrix(apa_dt[, available_test, drop = FALSE])
pdui_all_mat  <- as.matrix(apa_dt[, available_samples, drop = FALSE])
storage.mode(pdui_all_mat) <- "numeric"
rownames(pdui_all_mat) <- apa_dt$Event_ID

apa_dt$Mean_PDUI_G1 <- rowMeans(pdui_ref_mat,  na.rm = TRUE)
apa_dt$Mean_PDUI_G2 <- rowMeans(pdui_test_mat, na.rm = TRUE)
apa_dt$Delta_PDUI   <- apa_dt$Mean_PDUI_G2 - apa_dt$Mean_PDUI_G1

# --- limma empirical Bayes on arcsin-sqrt(PDUI) ---
if (length(available_samples) < 3 || nrow(apa_dt) < 2) {
  warning("At least 3 total samples across two groups and 2 events are required for limma eBayes. Setting stats to NA.")
  apa_dt$Effect_Arcsin <- NA_real_
  apa_dt$t_stat        <- NA_real_
  apa_dt$P_Value       <- NA_real_
  apa_dt$padj          <- NA_real_
} else {
  pdui_clamped <- pmin(pmax(pdui_all_mat, 0), 1)
  tr_mat <- asin(sqrt(pdui_clamped))
  rownames(tr_mat) <- apa_dt$Event_ID

  group_factor <- factor(
    c(rep(ref_group, length(available_ref)), rep(test_group, length(available_test))),
    levels = c(ref_group, test_group)
  )
  design <- model.matrix(~ group_factor)

  fit <- lmFit(tr_mat, design)
  fit_eb <- tryCatch(
    eBayes(fit, trend = FALSE, robust = TRUE),
    error = function(e) eBayes(fit, trend = FALSE, robust = FALSE)
  )

  res_df <- topTable(fit_eb, coef = 2, number = Inf, adjust.method = "BH", sort.by = "none")

  apa_dt$Effect_Arcsin <- res_df[apa_dt$Event_ID, "logFC"]
  apa_dt$t_stat        <- res_df[apa_dt$Event_ID, "t"]
  apa_dt$P_Value       <- res_df[apa_dt$Event_ID, "P.Value"]
  apa_dt$padj          <- res_df[apa_dt$Event_ID, "adj.P.Val"]
}

apa_dt$APA_Status <- "Not significant"
apa_dt$APA_Status[
  !is.na(apa_dt$padj) & apa_dt$padj < padj_cutoff &
    !is.na(apa_dt$Delta_PDUI) & apa_dt$Delta_PDUI >= delta_pdui_cutoff &
    !is.na(apa_dt$Effect_Arcsin) & apa_dt$Effect_Arcsin > 0
] <- "Lengthening"

apa_dt$APA_Status[
  !is.na(apa_dt$padj) & apa_dt$padj < padj_cutoff &
    !is.na(apa_dt$Delta_PDUI) & apa_dt$Delta_PDUI <= -delta_pdui_cutoff &
    !is.na(apa_dt$Effect_Arcsin) & apa_dt$Effect_Arcsin < 0
] <- "Shortening"

ordered_cols <- c(
  "Event_ID", "Transcript_ID", "GeneID", "Chrom", "Strand",
  intersect(c("Loci", "Predicted_Proximal_APA", "fit_value"), colnames(apa_dt)),
  "Mean_PDUI_G1", "Mean_PDUI_G2", "Delta_PDUI",
  "Effect_Arcsin", "t_stat", "P_Value", "padj", "APA_Status",
  available_samples
)
apa_dt <- apa_dt[, ordered_cols, drop = FALSE]
apa_dt <- apa_dt[order(apa_dt$padj, -abs(apa_dt$Delta_PDUI)), , drop = FALSE]

write.csv2(apa_dt, "All_apa.csv", row.names = FALSE)

apa_sig <- apa_dt[apa_dt$APA_Status != "Not significant", , drop = FALSE]
write.csv2(apa_sig, "APA_significant_results.csv", row.names = FALSE)

cat(sprintf(
  "Tested %d 3' UTRs with limma (arcsin-sqrt PDUI) | Significant APA: %d (Lengthening: %d, Shortening: %d)\n",
  nrow(apa_dt),
  nrow(apa_sig),
  sum(apa_sig$APA_Status == "Lengthening"),
  sum(apa_sig$APA_Status == "Shortening")
))

# --- Plot 1: PDUI Density Distribution across Samples (QC) ---
pdui_long <- apa_dt %>%
  dplyr::select(Event_ID, all_of(available_samples)) %>%
  pivot_longer(cols = all_of(available_samples), names_to = "Sample", values_to = "PDUI") %>%
  filter(!is.na(PDUI)) %>%
  left_join(samples_df[, c("sample", "group")], by = c("Sample" = "sample"))

if (nrow(pdui_long) > 0) {
  p_density <- ggplot(pdui_long, aes(x = PDUI, color = Sample, linetype = group)) +
    geom_density(linewidth = 0.8) +
    theme_bw(base_size = 14) +
    labs(
      title    = "PDUI Distribution Across Samples",
      x        = "PDUI (Percentage of Distal PolyA Site Usage Index)",
      y        = "Density",
      linetype = "Group"
    ) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))

  ggsave("pdui_density_plot.png", plot = p_density, width = 9, height = 6, dpi = 300)
}

# --- Plot 2: Volcano Plot ---
volcano_df <- apa_dt[!is.na(apa_dt$padj) & !is.na(apa_dt$Delta_PDUI), , drop = FALSE]
if (nrow(volcano_df) > 0) {
  volcano_df$neg_log10_padj <- -log10(pmax(volcano_df$padj, 1e-300))

  top_labels <- volcano_df %>%
    filter(APA_Status != "Not significant") %>%
    arrange(padj) %>%
    head(15) %>%
    pull(Event_ID)

  volcano_df$Label <- ifelse(volcano_df$Event_ID %in% top_labels, volcano_df$GeneID, NA_character_)

  p_volcano <- ggplot(
    volcano_df,
    aes(x = Delta_PDUI, y = neg_log10_padj, color = APA_Status, fill = APA_Status)
  ) +
    geom_point(alpha = 0.65, size = 2, shape = 21) +
    geom_text_repel(aes(label = Label), size = 3.2, color = "black", show.legend = FALSE) +
    geom_vline(xintercept = c(-delta_pdui_cutoff, delta_pdui_cutoff), linetype = "dotted", linewidth = 0.5, color = "red") +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dotted", linewidth = 0.4, color = "red") +
    scale_color_manual(values = c("Lengthening" = "firebrick", "Shortening" = "dodgerblue", "Not significant" = "grey35")) +
    scale_fill_manual(values = c("Lengthening" = "firebrick1", "Shortening" = "dodgerblue1", "Not significant" = "grey65")) +
    scale_x_continuous(limits = c(-1, 1)) +
    labs(
      x     = paste0("Delta PDUI (", test_group, " - ", ref_group, ")"),
      y     = "-log10(padj) [limma eBayes]",
      color = "3' UTR Shift",
      fill  = "3' UTR Shift"
    ) +
    theme_bw(base_size = 14) +
    theme(
      axis.title.x    = element_text(size = 16),
      axis.title.y    = element_text(size = 16),
      legend.position = "right"
    )

  ggsave("volcano_apa.png", plot = p_volcano, width = 9, height = 6, dpi = 300)
}

# --- Plot 3: Barplot of Significant Lengthening vs Shortening ---
bar_df <- data.frame(
  APA_Status = factor(c("Lengthening", "Shortening"), levels = c("Lengthening", "Shortening")),
  Count      = c(sum(apa_sig$APA_Status == "Lengthening"), sum(apa_sig$APA_Status == "Shortening"))
)

p_bar <- ggplot(bar_df, aes(x = APA_Status, y = Count, fill = APA_Status)) +
  geom_bar(stat = "identity", width = 0.55, color = "black", linewidth = 0.3) +
  geom_text(aes(label = Count), vjust = -0.4, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Lengthening" = "firebrick", "Shortening" = "dodgerblue")) +
  theme_bw(base_size = 14) +
  labs(
    title = paste0("Significant 3' UTR APA Shifts (", test_group, " vs ", ref_group, ")"),
    x     = "3' UTR Shift Direction",
    y     = "Number of Events"
  ) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

ggsave("apa_events_barplot.png", plot = p_bar, width = 7, height = 5, dpi = 300)

# --- Plot 4: Heatmap of Significant APA Events ---
if (nrow(apa_sig) > 1 && length(available_samples) > 1) {
  hm_mat <- as.matrix(apa_sig[, available_samples, drop = FALSE])
  storage.mode(hm_mat) <- "numeric"
  rownames(hm_mat) <- make.unique(apa_sig$GeneID)

  if (anyNA(hm_mat)) {
    row_means <- rowMeans(hm_mat, na.rm = TRUE)
    row_means[!is.finite(row_means)] <- 0.5
    na_idx <- which(is.na(hm_mat), arr.ind = TRUE)
    hm_mat[na_idx] <- row_means[na_idx[, 1]]
  }

  cond_vector <- factor(
    c(rep(ref_group, length(available_ref)), rep(test_group, length(available_test))),
    levels = c(ref_group, test_group)
  )
  cond_colors <- setNames(c("steelblue", "tomato"), c(ref_group, test_group))

  ha <- HeatmapAnnotation(
    Condition        = cond_vector,
    col              = list(Condition = cond_colors),
    simple_anno_size = unit(0.4, "cm")
  )

  col_fun_pdui <- colorRamp2(c(0, 0.5, 1), c("dodgerblue3", "white", "firebrick3"))

  png("Heatmap_APA.png", width = 9, height = 8, units = "in", res = 300)
  ht <- Heatmap(
    hm_mat,
    name           = "PDUI",
    col            = col_fun_pdui,
    show_row_names = nrow(hm_mat) <= 40,
    row_names_gp   = gpar(fontsize = 9),
    column_title   = "Significant APA Events (PDUI)",
    top_annotation = ha,
    heatmap_width  = unit(6, "inch")
  )
  draw(ht, heatmap_legend_side = "right", merge_legends = TRUE)
  dev.off()
} else {
  message("Note: Fewer than 2 significant APA events; skipping Heatmap_APA.png.")
}

cat("--- APA POSTPROCESSING COMPLETED SUCCESSFULLY ---\n")
