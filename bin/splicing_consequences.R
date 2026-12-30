#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6) {
  stop("Usage: Rscript splicing_consequences.R <merged.gtf> <longest_orfs.gff3> <sig_splicing.csv> <cpc2_results.txt> <all_splicing.csv> <out_dir>")
}

gtf_file         <- args[1]
longest_orfs_gff <- args[2]
sig_splicing     <- args[3]
cpc2_file        <- args[4]
all_splicing     <- args[5]
out_dir          <- args[6]

suppressPackageStartupMessages({
  library(rtracklayer)
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

options(scipen = 999)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
output_csv <- file.path(out_dir, "consequence_matrix.csv")

cat("--- Loading GTF annotation ---\n")
gtf    <- import(gtf_file)
gtf_df <- as.data.frame(gtf, stringsAsFactors = FALSE)

# --- Load TransDecoder longest_orfs.gff3 ---
orf_gff_df <- data.frame(
  seqnames   = character(0),
  source     = character(0),
  type       = character(0),
  start      = numeric(0),
  end        = numeric(0),
  score      = character(0),
  strand     = character(0),
  phase      = character(0),
  attributes = character(0),
  stringsAsFactors = FALSE
)

if (length(longest_orfs_gff) > 0 && nzchar(longest_orfs_gff) &&
    file.exists(longest_orfs_gff) && file.info(longest_orfs_gff)$size > 0) {
  gff_lines <- readLines(longest_orfs_gff, warn = FALSE)
  gff_lines <- gff_lines[!grepl("^#", gff_lines) & nzchar(trimws(gff_lines))]

  if (length(gff_lines) > 0) {
    temp_df <- tryCatch(
      read.delim(text = gff_lines, header = FALSE, stringsAsFactors = FALSE, quote = "", fill = TRUE),
      error = function(e) data.frame()
    )

    if (nrow(temp_df) > 0) {
      if (ncol(temp_df) < 9) {
        for (i in seq.int(ncol(temp_df) + 1L, 9L)) {
          temp_df[[i]] <- ""
        }
      }
      temp_df <- temp_df[, 1:9, drop = FALSE]
      colnames(temp_df) <- c("seqnames", "source", "type", "start", "end", "score", "strand", "phase", "attributes")
      temp_df$start <- suppressWarnings(as.numeric(temp_df$start))
      temp_df$end   <- suppressWarnings(as.numeric(temp_df$end))
      orf_gff_df <- temp_df
    }
  }
}

# --- Helper for loading splicing tables ---
load_splicing_file <- function(filepath) {
  df <- data.frame()
  if (length(filepath) == 0 || !nzchar(filepath) ||
      !file.exists(filepath) || file.info(filepath)$size == 0) {
    return(df)
  }

  for (sep_char in c(";", ",", "\t")) {
    temp <- tryCatch(
      read.csv(filepath, sep = sep_char, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) data.frame()
    )
    if (nrow(temp) > 0 && ncol(temp) > 1) {
      df <- temp
      break
    }
  }

  if (nrow(df) == 0) {
    df <- tryCatch(
      read.csv2(filepath, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) data.frame()
    )
  }

  if (nrow(df) > 0) {
    gene_col_candidates <- c("GeneID", "gene_id", "GeneID.", "geneSymbol", "gene_symbol", "ID")
    found_gene_col <- intersect(gene_col_candidates, colnames(df))[1]
    if (!is.na(found_gene_col)) {
      df$GeneID <- trimws(as.character(df[[found_gene_col]]))
    } else {
      df$GeneID <- trimws(as.character(df[[1]]))
    }

    type_col_candidates <- c("OriginalType", "Type", "type", "event_type", "Event", "Splicing_Type")
    found_type_col <- intersect(type_col_candidates, colnames(df))[1]
    if (!is.na(found_type_col)) {
      df$Type <- trimws(as.character(df[[found_type_col]]))
    } else {
      df$Type <- "Alternative_Splicing"
    }
  }

  df
}

cat("--- Loading splicing tables ---\n")
sig_df <- load_splicing_file(sig_splicing)
all_df <- load_splicing_file(all_splicing)

interest_genes <- if ("GeneID" %in% colnames(sig_df) && nrow(sig_df) > 0) {
  unique(sig_df$GeneID[!is.na(sig_df$GeneID) & nzchar(sig_df$GeneID)])
} else {
  character(0)
}

gtf_filtered <- if (length(interest_genes) > 0) {
  gtf_df[gtf_df$gene_id %in% interest_genes, , drop = FALSE]
} else {
  gtf_df[0, , drop = FALSE]
}

if (nrow(gtf_filtered) == 0) {
  empty_matrix <- data.frame(
    gene_id        = character(0),
    Total_Isoforms = integer(0),
    Protein_Coding = integer(0),
    Non_Coding     = integer(0),
    NMD_Isoforms   = integer(0),
    stringsAsFactors = FALSE
  )
  write.csv2(empty_matrix, output_csv, row.names = FALSE)
  cat("No significant splicing genes matched the GTF annotation. Saved empty consequence matrix to:", output_csv, "\n")
  quit(save = "no", status = 0)
}

# --- ORF Lengths from TransDecoder ---
cds_data <- orf_gff_df[orf_gff_df$type == "CDS" & !is.na(orf_gff_df$start) & !is.na(orf_gff_df$end), , drop = FALSE]
if (nrow(cds_data) > 0) {
  cds_data$parent        <- sub(".*Parent=([^;]+).*", "\\1", cds_data$attributes)
  cds_data$transcript_id <- sub("\\.p[0-9]+$", "", cds_data$parent)
  cds_data$width         <- cds_data$end - cds_data$start + 1
  orf_lengths <- aggregate(width ~ transcript_id, data = cds_data, FUN = max)
  colnames(orf_lengths)[2] <- "orf_length"
} else {
  orf_lengths <- data.frame(transcript_id = character(0), orf_length = numeric(0), stringsAsFactors = FALSE)
}

# --- Last Exon-Exon Junction Position ---
exons <- gtf_filtered[gtf_filtered$type == "exon" & !is.na(gtf_filtered$transcript_id), , drop = FALSE]
all_tx_ids <- unique(gtf_filtered$transcript_id[!is.na(gtf_filtered$transcript_id)])

get_last_junction_pos <- function(tx_id) {
  tx_exons <- exons[exons$transcript_id == tx_id, , drop = FALSE]
  if (nrow(tx_exons) < 2) return(0)

  if (all(as.character(tx_exons$strand) == "-")) {
    tx_exons <- tx_exons[order(tx_exons$start, decreasing = TRUE), , drop = FALSE]
  } else {
    tx_exons <- tx_exons[order(tx_exons$start), , drop = FALSE]
  }
  sum(as.numeric(tx_exons$width[seq_len(nrow(tx_exons) - 1L)]), na.rm = TRUE)
}

all_junction_pos <- vapply(all_tx_ids, get_last_junction_pos, numeric(1))

junctions_df <- data.frame(
  transcript_id     = all_tx_ids,
  last_junction_pos = all_junction_pos,
  stringsAsFactors  = FALSE
)

nmd_analysis <- merge(junctions_df, orf_lengths, by = "transcript_id", all.x = TRUE)
nmd_analysis$orf_length[is.na(nmd_analysis$orf_length)] <- 0

nmd_analysis$is_NMD <- ifelse(
  nmd_analysis$last_junction_pos == 0,
  FALSE,
  nmd_analysis$orf_length < (nmd_analysis$last_junction_pos - 50)
)

# --- Coding Potential from CPC2 ---
if (file.exists(cpc2_file) && file.info(cpc2_file)$size > 0) {
  cpc2 <- read.delim(cpc2_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  cpc2_id_col <- intersect(c("#ID", "X.ID", "transcript_id", "ID"), colnames(cpc2))[1]
  if (!is.na(cpc2_id_col) && "label" %in% colnames(cpc2)) {
    cpc2_coding <- cpc2[tolower(cpc2$label) == "coding", cpc2_id_col]
    nmd_analysis$is_coding <- nmd_analysis$transcript_id %in% cpc2_coding
  } else {
    nmd_analysis$is_coding <- TRUE
  }
} else {
  nmd_analysis$is_coding <- TRUE
}

tx_to_gene <- unique(gtf_filtered[
  !is.na(gtf_filtered$transcript_id) & !is.na(gtf_filtered$gene_id),
  c("transcript_id", "gene_id"),
  drop = FALSE
])

nmd_analysis_full <- merge(nmd_analysis, tx_to_gene, by = "transcript_id")

gene_isoform_stats <- nmd_analysis_full %>%
  group_by(gene_id) %>%
  summarise(
    Total_Isoforms = n(),
    Protein_Coding = sum(is_coding),
    Non_Coding     = sum(!is_coding),
    NMD_Isoforms   = sum(is_NMD),
    .groups = "drop"
  )

# --- Aggregate Splicing Events per Gene ---
if (nrow(sig_df) > 0 && all(c("GeneID", "Type") %in% colnames(sig_df))) {
  sig_events_per_gene <- sig_df %>%
    group_by(GeneID, Type) %>%
    summarise(Count = n(), .groups = "drop") %>%
    pivot_wider(
      names_from   = Type,
      values_from  = Count,
      values_fill  = 0,
      names_prefix = "Sig_"
    )
} else {
  sig_events_per_gene <- data.frame(GeneID = character(0), stringsAsFactors = FALSE)
}

if (nrow(all_df) > 0 && all(c("GeneID", "Type") %in% colnames(all_df))) {
  tot_events_per_gene <- all_df %>%
    group_by(GeneID, Type) %>%
    summarise(Total_Count = n(), .groups = "drop") %>%
    pivot_wider(
      names_from   = Type,
      values_from  = Total_Count,
      values_fill  = 0,
      names_prefix = "All_"
    ) %>%
    mutate(total_splicing_events = rowSums(across(where(is.numeric)), na.rm = TRUE))
} else {
  tot_events_per_gene <- data.frame(GeneID = character(0), stringsAsFactors = FALSE)
}

consequence_matrix <- gene_isoform_stats

if (nrow(sig_events_per_gene) > 0 && "GeneID" %in% colnames(sig_events_per_gene)) {
  consequence_matrix <- consequence_matrix %>%
    left_join(sig_events_per_gene, by = c("gene_id" = "GeneID"))
}
if (nrow(tot_events_per_gene) > 0 && "GeneID" %in% colnames(tot_events_per_gene)) {
  consequence_matrix <- consequence_matrix %>%
    left_join(tot_events_per_gene, by = c("gene_id" = "GeneID"))
}

consequence_matrix <- consequence_matrix %>%
  mutate(across(where(is.numeric), ~ replace_na(.x, 0))) %>%
  as.data.frame(stringsAsFactors = FALSE)

sig_cols_all <- grep("^Sig_", colnames(consequence_matrix), value = TRUE)
for (sig_col in sig_cols_all) {
  base_name <- sub("^Sig_", "", sig_col)
  all_col   <- paste0("All_", base_name)
  nosig_col <- paste0("NoSig_", base_name)

  if (all_col %in% colnames(consequence_matrix)) {
    consequence_matrix[[nosig_col]] <- pmax(0, consequence_matrix[[all_col]] - consequence_matrix[[sig_col]])
  } else {
    consequence_matrix[[nosig_col]] <- 0
  }
}

write.csv2(consequence_matrix, output_csv, row.names = FALSE)
cat("Saved complete consequence matrix to:", output_csv, "\n")

# --- Per-Gene Consequence Plots ---
all_genes <- unique(consequence_matrix$gene_id)

if (length(all_genes) > 0 && length(sig_cols_all) > 0) {
  plotted_count <- 0L

  for (g in all_genes) {
    gene_df <- consequence_matrix[consequence_matrix$gene_id == g, , drop = FALSE]
    if (nrow(gene_df) == 0) next

    rownames(gene_df) <- gene_df$gene_id

    sig_cols   <- sig_cols_all
    nosig_cols <- paste0("NoSig_", sub("^Sig_", "", sig_cols))
    nosig_cols <- nosig_cols[nosig_cols %in% colnames(gene_df)]

    mat_sig <- t(as.matrix(gene_df[, sig_cols, drop = FALSE]))
    rownames(mat_sig) <- gsub("_", " ", sub("^Sig_", "", rownames(mat_sig)))

    max_sig_val <- max(mat_sig, na.rm = TRUE)
    if (!is.finite(max_sig_val) || max_sig_val == 0) max_sig_val <- 1
    col_sig <- colorRamp2(c(0, max_sig_val), c("#f7fbff", "#084594"))

    if (length(nosig_cols) == length(sig_cols)) {
      mat_nosig <- t(as.matrix(gene_df[, nosig_cols, drop = FALSE]))
      rownames(mat_nosig) <- gsub("_", " ", sub("^NoSig_", "", rownames(mat_nosig)))
    } else {
      mat_nosig <- matrix(0, nrow = nrow(mat_sig), ncol = ncol(mat_sig), dimnames = dimnames(mat_sig))
    }

    max_nosig_val <- max(mat_nosig, na.rm = TRUE)
    if (!is.finite(max_nosig_val) || max_nosig_val == 0) max_nosig_val <- 1
    col_nosig <- colorRamp2(c(0, max_nosig_val), c("#fffff5", "#990000"))

    barplot_cols <- intersect(c("Total_Isoforms", "Protein_Coding", "NMD_Isoforms"), colnames(gene_df))
    barplot_mat  <- as.matrix(gene_df[, barplot_cols, drop = FALSE])

    barplot_palette <- c(
      "Total_Isoforms" = "#41ab5d",
      "Protein_Coding" = "#ef3b2c",
      "NMD_Isoforms"   = "#fec44f"
    )
    barplot_colors <- barplot_palette[intersect(names(barplot_palette), colnames(barplot_mat))]
    if (length(barplot_colors) == 0) {
      barplot_colors <- c("Total_Isoforms" = "#41ab5d")
    }

    bottom_barplot <- HeatmapAnnotation(
      "Isoform Profile" = anno_barplot(
        barplot_mat,
        beside    = TRUE,
        gp        = gpar(fill = barplot_colors),
        bar_width = 0.8,
        height    = unit(4, "cm")
      ),
      annotation_name_side = "left",
      annotation_name_rot  = 90,
      which                = "column"
    )

    breaks_sig   <- unique(round(seq(0, max_sig_val, length.out = min(3, max_sig_val + 1))))
    breaks_nosig <- unique(round(seq(0, max_nosig_val, length.out = min(3, max_nosig_val + 1))))

    lgd_barplot <- Legend(
      labels    = names(barplot_colors),
      title     = "Isoform Composition",
      legend_gp = gpar(fill = barplot_colors),
      ncol      = 1
    )
    lgd_sig   <- Legend(title = "Significant AS", col_fun = col_sig, at = breaks_sig, labels = breaks_sig)
    lgd_nosig <- Legend(title = "Not significant AS", col_fun = col_nosig, at = breaks_nosig, labels = breaks_nosig)

    all_legends <- packLegend(lgd_sig, lgd_nosig, lgd_barplot, direction = "vertical", gap = unit(4, "mm"))

    ht_list <-
      Heatmap(
        mat_sig,
        name                  = "Significant AS",
        col                   = col_sig,
        rect_gp               = gpar(col = "black", lwd = 1),
        cluster_rows          = FALSE,
        cluster_columns       = FALSE,
        column_title          = "",
        row_names_gp          = gpar(fontsize = 10),
        show_column_names     = FALSE,
        heatmap_legend_param  = list(show = FALSE),
        show_heatmap_legend   = FALSE
      ) %v%
      Heatmap(
        mat_nosig,
        name                  = "Not significant AS",
        col                   = col_nosig,
        rect_gp               = gpar(col = "black", lwd = 1),
        cluster_rows          = FALSE,
        cluster_columns       = FALSE,
        column_title          = "",
        row_names_gp          = gpar(fontsize = 10),
        column_names_gp       = gpar(fontface = "bold.italic", fontsize = 13),
        bottom_annotation     = bottom_barplot,
        heatmap_legend_param  = list(show = FALSE),
        show_heatmap_legend   = FALSE
      )

    safe_gene_name <- gsub("[^A-Za-z0-9._-]", "_", g)
    png_path <- file.path(out_dir, paste0("splicing_consequence_", safe_gene_name, ".png"))

    png(png_path, width = 6, height = 6, res = 600, units = "in")
    draw(
      ht_list,
      column_title            = paste0("Gene: ", g),
      column_title_gp         = gpar(fontsize = 14, fontface = "bold"),
      heatmap_legend_side     = "right",
      annotation_legend_side  = "right",
      annotation_legend_list  = list(all_legends),
      padding                 = unit(c(2, 2, 2, 15), "mm")
    )
    dev.off()

    plotted_count <- plotted_count + 1L
  }

  cat("Generated separate plots for", plotted_count, "genes.\n")
}
