#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript expression_postprocessing.R <featurecounts.txt> <samples.csv> [splicing_significant.csv_or_dir]")
}

featurecounts_file <- args[1]
samples_csv_path   <- args[2]
sig_splicing_input <- if (length(args) >= 3) args[3] else "."

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

options(scipen = 999)

cat("--- STARTING EXPRESSION ANALYSIS AND SPLICING INTEGRATION ---\n")

samples_df <- read.csv(samples_csv_path, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% colnames(samples_df))) {
  stop("The samples.csv file must contain 'sample' and 'group' columns!")
}
samples_df$sample <- trimws(as.character(samples_df$sample))
samples_df$group  <- trimws(as.character(samples_df$group))

unique_groups <- unique(samples_df$group)
if (length(unique_groups) < 2) {
  stop("The samples.csv file must contain at least two different groups!")
}

g1_name <- unique_groups[1]
g2_name <- unique_groups[2]

cat("Group 1:", g1_name, "\n")
cat("Group 2:", g2_name, "\n")

samples_g1 <- samples_df %>% filter(group == g1_name) %>% pull(sample)
samples_g2 <- samples_df %>% filter(group == g2_name) %>% pull(sample)

counts_data <- read.delim(
  featurecounts_file,
  header = TRUE,
  skip = 1,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(counts_data) <- basename(colnames(counts_data))
colnames(counts_data) <- gsub("_Aligned\\.sortedByCoord\\.out\\.bam$", "", colnames(counts_data))
colnames(counts_data) <- gsub("_Aligned\\.out\\.bam$", "", colnames(counts_data))

id_col_name <- intersect(c("Geneid", "gene_id"), colnames(counts_data))[1]
if (is.na(id_col_name)) {
  stop("Could not find 'Geneid' or 'gene_id' column in the count matrix!")
}
if (!"Length" %in% colnames(counts_data)) {
  stop("Could not find 'Length' column in the count matrix!")
}
if (id_col_name != "Geneid") {
  counts_data$Geneid <- counts_data[[id_col_name]]
}

available_g1 <- intersect(samples_g1, colnames(counts_data))
available_g2 <- intersect(samples_g2, colnames(counts_data))

if (length(available_g1) == 0 || length(available_g2) == 0) {
  stop("No matching sample names for both groups between samples.csv and featureCounts column headers!")
}

counts_to_tpm <- function(counts, lengths) {
  counts  <- as.numeric(counts)
  lengths <- as.numeric(lengths)
  rpk <- ifelse(!is.na(lengths) & lengths > 0, counts / (lengths / 1000), 0)
  scaling_factor <- sum(rpk, na.rm = TRUE) / 1e6
  if (is.na(scaling_factor) || scaling_factor == 0) {
    return(rep(0, length(counts)))
  }
  rpk / scaling_factor
}

tpm_data <- counts_data
available_samples <- c(available_g1, available_g2)

for (s in available_samples) {
  tpm_data[[paste0("TPM_", s)]] <- counts_to_tpm(tpm_data[[s]], tpm_data$Length)
}

tpm_cols_g1 <- paste0("TPM_", available_g1)
tpm_cols_g2 <- paste0("TPM_", available_g2)

tpm_data$Mean_TPM_G1 <- rowMeans(tpm_data[, tpm_cols_g1, drop = FALSE], na.rm = TRUE)
tpm_data$Mean_TPM_G2 <- rowMeans(tpm_data[, tpm_cols_g2, drop = FALSE], na.rm = TRUE)

tpm_summary <- tpm_data %>%
  dplyr::select(Geneid, Length, Mean_TPM_G1, Mean_TPM_G2)

g1_for_km <- tpm_summary %>%
  filter(Mean_TPM_G1 > 0) %>%
  mutate(log_TPM = log2(Mean_TPM_G1 + 1))

g2_for_km <- tpm_summary %>%
  filter(Mean_TPM_G2 > 0) %>%
  mutate(log_TPM = log2(Mean_TPM_G2 + 1))

run_kmeans_stratification <- function(df) {
  if (nrow(df) == 0) {
    df$Cluster <- integer(0)
    df$Expression_Class <- character(0)
    return(df)
  }

  n_unique <- length(unique(df$log_TPM))
  if (n_unique < 3) {
    warning("Fewer than 3 distinct log_TPM values for k-means; assigning available genes to 'Medium'.")
    df$Cluster <- 1L
    df$Expression_Class <- "Medium"
    return(df)
  }

  set.seed(123)
  km_result <- kmeans(df$log_TPM, centers = 3, nstart = 25)
  df$Cluster <- km_result$cluster

  cluster_order <- df %>%
    group_by(Cluster) %>%
    summarise(mean_val = mean(log_TPM), .groups = "drop") %>%
    arrange(mean_val) %>%
    pull(Cluster)

  df %>%
    mutate(
      Expression_Class = case_when(
        Cluster == cluster_order[1] ~ "Low",
        Cluster == cluster_order[2] ~ "Medium",
        Cluster == cluster_order[3] ~ "High",
        TRUE ~ NA_character_
      )
    )
}

g1_res <- run_kmeans_stratification(g1_for_km)
g2_res <- run_kmeans_stratification(g2_for_km)

g1_classified <- g1_res %>% dplyr::select(Geneid, Class_G1 = Expression_Class)
g2_classified <- g2_res %>% dplyr::select(Geneid, Class_G2 = Expression_Class)

final_classification <- tpm_summary %>%
  left_join(g1_classified, by = "Geneid") %>%
  left_join(g2_classified, by = "Geneid") %>%
  mutate(
    Class_G1 = replace_na(Class_G1, "No Expression"),
    Class_G2 = replace_na(Class_G2, "No Expression")
  )

cluster_plot_df <- g1_res %>%
  dplyr::select(Geneid, log_TPM_G1 = log_TPM, Class_G1 = Expression_Class) %>%
  inner_join(
    g2_res %>% dplyr::select(Geneid, log_TPM_G2 = log_TPM, Class_G2 = Expression_Class),
    by = "Geneid"
  ) %>%
  mutate(
    Class_G1 = factor(Class_G1, levels = c("Low", "Medium", "High")),
    Class_G2 = factor(Class_G2, levels = c("Low", "Medium", "High"))
  )

class_colors <- c("Low" = "plum3", "Medium" = "aquamarine2", "High" = "magenta3")

p_g1 <- ggplot(cluster_plot_df, aes(x = log_TPM_G1, y = log_TPM_G2, color = Class_G1)) +
  geom_point(size = 0.3, alpha = 0.2) +
  scale_color_manual(values = class_colors) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  labs(
    x = paste(g1_name, "expression (mean TPM)"),
    y = paste(g2_name, "expression (mean TPM)"),
    color = "Class",
    title = ""
  ) +
  theme_bw() +
  theme(legend.position = "none")

p_g2 <- ggplot(cluster_plot_df, aes(x = log_TPM_G1, y = log_TPM_G2, color = Class_G2)) +
  geom_point(size = 0.3, alpha = 0.2) +
  scale_color_manual(values = class_colors) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  labs(
    x = paste(g1_name, "expression (mean TPM)"),
    y = paste(g2_name, "expression (mean TPM)"),
    color = "Class",
    title = ""
  ) +
  theme_bw() +
  theme(legend.position = "none")

p_combined <- p_g1 + p_g2 + plot_layout(guides = "collect") &
  theme(legend.position = "bottom") &
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))

ggsave("expression_cluster_g1.png", plot = p_g1, width = 4, height = 4, dpi = 600, units = "in")
ggsave("expression_cluster_g2.png", plot = p_g2, width = 4, height = 4, dpi = 600, units = "in")
ggsave("expression_cluster.png", plot = p_combined, width = 6, height = 6, dpi = 600, units = "in")

# --- Integration with Significant Splicing Results ---
cat("--- INTEGRATION WITH SIGNIFICANT SPLICING RESULTS ---\n")

sig_file_to_read <- NA_character_
if (nzchar(sig_splicing_input) && file.exists(sig_splicing_input) && !dir.exists(sig_splicing_input)) {
  sig_file_to_read <- sig_splicing_input
} else {
  search_dir <- if (nzchar(sig_splicing_input) && dir.exists(sig_splicing_input)) sig_splicing_input else "."
  sig_splicing_files <- list.files(search_dir, pattern = "^Splicing_significant_results.*\\.csv$", full.names = TRUE)
  if (length(sig_splicing_files) > 0) {
    sig_file_to_read <- sig_splicing_files[order(file.mtime(sig_splicing_files), decreasing = TRUE)][1]
  }
}

if (!is.na(sig_file_to_read) && file.exists(sig_file_to_read) && file.info(sig_file_to_read)$size > 0) {
  cat("Found significant splicing table:", sig_file_to_read, "\n")

  sig_splicing_df <- read.csv2(sig_file_to_read, stringsAsFactors = FALSE, check.names = FALSE)

  if ("GeneID" %in% colnames(sig_splicing_df) && nrow(sig_splicing_df) > 0) {
    if (!"Type" %in% colnames(sig_splicing_df)) {
      fallback_type_col <- intersect(c("OriginalType", "Event", "event_type"), colnames(sig_splicing_df))[1]
      if (!is.na(fallback_type_col)) {
        sig_splicing_df$Type <- sig_splicing_df[[fallback_type_col]]
      }
    }

    if ("Type" %in% colnames(sig_splicing_df)) {
      splicing_expressed <- sig_splicing_df %>%
        left_join(final_classification, by = c("GeneID" = "Geneid"))

      plot_data_final <- splicing_expressed %>%
        rename(Class = Class_G1) %>%
        filter(Class != "No Expression" & !is.na(Class)) %>%
        distinct(Type, GeneID, .keep_all = TRUE) %>%
        dplyr::select(Type, Class)

      if (nrow(plot_data_final) > 0) {
        plot_data_final$Class <- factor(plot_data_final$Class, levels = c("Low", "Medium", "High"))

        p_type <- ggplot(plot_data_final, aes(x = Class, fill = Class)) +
          geom_bar(width = 0.7) +
          facet_wrap(~Type, scales = "free_y") +
          scale_y_continuous(labels = scales::label_number(accuracy = 1)) +
          scale_fill_manual(values = class_colors) +
          labs(
            title = "",
            x = "K-means Expression Class",
            y = "Number of Splicing Events",
            fill = "Expression Class"
          ) +
          theme_minimal() +
          theme(
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold", size = 9),
            axis.text.y = element_text(size = 9),
            strip.text = element_text(face = "bold", size = 10),
            panel.spacing = unit(1.2, "lines"),
            legend.position = "bottom",
            panel.grid.minor = element_blank()
          )

        ggsave("expression_cluster_type.png", plot = p_type, width = 8, height = 4, dpi = 600, units = "in")
      }
    } else {
      cat("No 'Type' column found in significant splicing table. Skipping integrative plot generation.\n")
    }
  } else {
    cat("Significant splicing table is empty. Skipping integrative plot generation.\n")
  }
} else {
  cat("Missing significant splicing file. Skipping integrative plot generation.\n")
}

write.csv2(final_classification, "expression_classification.csv", row.names = FALSE)
cat("--- EXPRESSION ANALYSIS COMPLETED SUCCESSFULLY ---\n")
