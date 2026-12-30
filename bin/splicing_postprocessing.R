#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript splicing_postprocessing.R <rmats_dir> <samples.csv>")
}

rmats_dir   <- args[1]
samples_csv <- args[2]

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(stringr)
  library(circlize)
  library(ComplexHeatmap)
  library(grid)
  library(dplyr)
  library(gridBase)
})

options(scipen = 999)
options(ggrepel.max.overlaps = Inf)

cat("--- STARTING SPLICING POSTPROCESSING ---\n")

samples_info <- read.csv(samples_csv, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% colnames(samples_info))) {
  stop("The samples.csv file must contain 'sample' and 'group' columns!")
}
samples_info$sample <- trimws(as.character(samples_info$sample))
samples_info$group  <- trimws(as.character(samples_info$group))

unique_groups <- unique(samples_info$group)
if (length(unique_groups) < 2) {
  stop("The samples.csv file must contain at least two different groups!")
}

group_name_1 <- unique_groups[1]
group_name_2 <- unique_groups[2]

cat("Group 1:", group_name_1, "\n")
cat("Group 2:", group_name_2, "\n")

event_types <- c("SE", "MXE", "A5SS", "A3SS", "RI")
data_list   <- list()

for (et in event_types) {
  file_jcec <- file.path(rmats_dir, paste0(et, ".MATS.JCEC.txt"))
  file_jc   <- file.path(rmats_dir, paste0(et, ".MATS.JC.txt"))

  if (file.exists(file_jcec) && file.exists(file_jc) &&
      file.info(file_jcec)$size > 0 && file.info(file_jc)$size > 0) {

    df_jcec <- tryCatch(
      read.delim(file_jcec, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )
    df_jc <- tryCatch(
      read.delim(file_jc, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )

    if (!is.null(df_jcec) && !is.null(df_jc) && nrow(df_jcec) > 0 && nrow(df_jc) > 0) {
      df_tot <- rbind(df_jcec, df_jc)
      df_tot <- df_tot[!duplicated(df_tot$ID), , drop = FALSE]
      df_tot$Type <- et
      data_list[[et]] <- df_tot
    } else {
      message("Nextflow info: Files for type ", et, " are empty. Skipping.")
    }
  } else {
    message("Nextflow info: No files found for type ", et, ". Skipping.")
  }
}

# --- Export significant events per type for rmats2sashimiplot ---
event_types_present <- names(data_list)

for (et in event_types_present) {
  df <- as.data.frame(data_list[[et]], stringsAsFactors = FALSE)

  if (!is.null(df) && nrow(df) > 0 &&
      all(c("FDR", "IncLevelDifference") %in% colnames(df))) {
    df$FDR <- suppressWarnings(as.numeric(df$FDR))
    df$IncLevelDifference <- -suppressWarnings(as.numeric(df$IncLevelDifference))
    df$Type <- NULL

    df_sig <- df[
      !is.na(df$FDR) & df$FDR < 0.05 &
        !is.na(df$IncLevelDifference) & abs(df$IncLevelDifference) > 0.1,
      , drop = FALSE
    ]

    df_sig$geneSymbol <- df_sig$GeneID

    write.table(
      df_sig,
      paste0(et, "_sashimi.txt"),
      sep       = "\t",
      quote     = FALSE,
      row.names = FALSE,
      col.names = TRUE
    )
  }
}

# --- Build unified splicing events table ---
get_col_safe <- function(df, candidates) {
  found <- intersect(candidates, colnames(df))[1]
  if (is.na(found)) rep(NA_character_, nrow(df)) else df[[found]]
}

processed_list <- list()

for (et in event_types_present) {
  df <- data_list[[et]]
  if (is.null(df) || nrow(df) == 0) next

  if (et == "RI") {
    df$index <- paste0(
      df$GeneID, "_", df$riExonStart_0base, "_", df$riExonEnd, "_",
      df$upstreamES, "_", df$upstreamEE, "_", df$downstreamES, "_", df$downstreamEE
    )
  } else if (et == "SE") {
    df$index <- paste0(
      df$GeneID, "_", df$exonStart_0base, "_", df$exonEnd, "_",
      df$upstreamES, "_", df$upstreamEE, "_", df$downstreamES, "_", df$downstreamEE
    )
  } else if (et %in% c("A3SS", "A5SS")) {
    df$index <- paste0(
      df$GeneID, "_", df$longExonStart_0base, "_", df$longExonEnd, "_",
      df$shortES, "_", df$shortEE, "_", df$flankingES, "_", df$flankingEE
    )
  } else if (et == "MXE") {
    exon1_start <- get_col_safe(df, c("1stExonStart_0base", "X1stExonStart_0base"))
    exon1_end   <- get_col_safe(df, c("1stExonEnd", "X1stExonEnd"))
    exon2_start <- get_col_safe(df, c("2ndExonStart_0base", "X2ndExonStart_0base"))
    exon2_end   <- get_col_safe(df, c("2ndExonEnd", "X2ndExonEnd"))
    df$index <- paste0(
      df$GeneID, "_", exon1_start, "_", exon1_end, "_",
      exon2_start, "_", exon2_end, "_",
      df$upstreamES, "_", df$upstreamEE, "_", df$downstreamES, "_", df$downstreamEE
    )
  }

  processed_list[[et]] <- data.frame(
    GeneID             = df$GeneID,
    IncLevel1          = df$IncLevel1,
    IncLevel2          = df$IncLevel2,
    FDR                = df$FDR,
    IncLevelDifference = df$IncLevelDifference,
    ID                 = df$ID,
    index              = df$index,
    Type               = df$Type,
    stringsAsFactors   = FALSE
  )
}

write_empty_splicing_tables <- function() {
  empty_df <- data.frame(
    GeneID             = character(0),
    IncLevel1          = character(0),
    IncLevel2          = character(0),
    FDR                = numeric(0),
    IncLevelDifference = numeric(0),
    ID                 = character(0),
    index              = character(0),
    Type               = character(0),
    OriginalType       = character(0),
    stringsAsFactors   = FALSE
  )
  empty_df[["Inclusion level"]] <- character(0)
  empty_df$Significance         <- character(0)

  if (!file.exists("All_splicing_events.csv")) {
    write.csv2(empty_df, "All_splicing_events.csv", row.names = FALSE)
  }
  if (!file.exists("Splicing_significant_results.csv")) {
    write.csv2(empty_df, "Splicing_significant_results.csv", row.names = FALSE)
  }
}

if (length(processed_list) == 0) {
  message("No splicing events detected in rMATS output. Saving empty CSV tables.")
  write_empty_splicing_tables()
  quit(save = "no", status = 0)
}

all_events_df <- do.call(rbind, processed_list)
rownames(all_events_df) <- NULL
colnames(all_events_df) <- c("GeneID", "IncLevel1", "IncLevel2", "FDR", "IncLevelDifference", "ID", "index", "Type")

all_events_df$IncLevelDifference <- -suppressWarnings(as.numeric(all_events_df$IncLevelDifference))
all_events_df$FDR                <- suppressWarnings(as.numeric(all_events_df$FDR))
all_events_df$OriginalType       <- all_events_df$Type

all_events_df[["Inclusion level"]] <- "Not significant"

idx_higher <- which(!is.na(all_events_df$IncLevelDifference) & !is.na(all_events_df$FDR) &
                      all_events_df$IncLevelDifference > 0.1 & all_events_df$FDR < 0.05)
if (length(idx_higher) > 0) {
  all_events_df[["Inclusion level"]][idx_higher] <- "Higher"
}

idx_lower <- which(!is.na(all_events_df$IncLevelDifference) & !is.na(all_events_df$FDR) &
                     all_events_df$IncLevelDifference < -0.1 & all_events_df$FDR < 0.05)
if (length(idx_lower) > 0) {
  all_events_df[["Inclusion level"]][idx_lower] <- "Lower"
}

all_events_df$Type <- ifelse(
  all_events_df[["Inclusion level"]] == "Not significant",
  "Not significant",
  all_events_df$OriginalType
)
all_events_df$Significance <- ifelse(
  all_events_df[["Inclusion level"]] == "Not significant",
  "Not Significant",
  "Significant"
)
all_events_df$FDR2log <- -log10(all_events_df$FDR)
all_events_df$Name    <- NA_character_

# --- Barplot 1: Total detected events ---
barplot_all_data <- all_events_df %>% count(OriginalType)

p_bar_all <- ggplot(barplot_all_data, aes(x = OriginalType, y = n, fill = OriginalType)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = c("RI" = "red3", "SE" = "green3", "A3SS" = "blue3", "MXE" = "magenta3", "A5SS" = "gold3")) +
  theme_bw(base_size = 14) +
  labs(
    title = "Total Detected Alternative Splicing Events",
    x     = "Event Type",
    y     = "Number of Events"
  ) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1, face = "bold", size = 12),
    axis.text.y     = element_text(size = 12),
    legend.position = "none"
  )

ggsave("splicing_events_total_barplot.png", plot = p_bar_all, width = 8, height = 6, units = "in", dpi = 300)

# --- Barplot 2: Significant vs Not Significant ---
barplot_data <- all_events_df %>% count(OriginalType, Significance)

p_bar <- ggplot(barplot_data, aes(x = OriginalType, y = n, fill = Significance)) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = c("Not Significant" = "grey70", "Significant" = "firebrick")) +
  theme_minimal(base_size = 14) +
  labs(
    title = "Detected Alternative Splicing Events",
    x     = "Event Type",
    y     = "Number of Events",
    fill  = "Status"
  ) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave("splicing_events_barplot.png", plot = p_bar, width = 8, height = 6, dpi = 300)

# --- Volcano Plot ---
p_volcano <- ggplot(
  all_events_df,
  aes(x = IncLevelDifference, y = FDR2log, color = Type, shape = `Inclusion level`, fill = Type)
) +
  geom_point(alpha = 0.5) +
  geom_label_repel(show.legend = FALSE, aes(label = ifelse(!is.na(Name) & Name != "", Name, ""))) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dotted", linewidth = 0.5) +
  geom_hline(yintercept = 1.30103, linetype = "dotted", linewidth = 0.4) +
  xlab(expression("InclusionLevelDifference")) +
  ylab("-log10(FDR)") +
  scale_color_manual(values = c(
    "RI" = "red4", "Not significant" = "grey25", "SE" = "green4",
    "A3SS" = "blue4", "MXE" = "magenta4", "A5SS" = "gold4"
  )) +
  scale_shape_manual(values = c("Higher" = 21, "Lower" = 22, "Not significant" = 24)) +
  scale_fill_manual(values = c(
    "RI" = "red1", "Not significant" = "grey50", "SE" = "green1",
    "A3SS" = "blue1", "MXE" = "magenta1", "A5SS" = "gold1"
  )) +
  scale_x_continuous(breaks = pretty_breaks(n = 5), limits = c(-1, 1)) +
  theme_bw() +
  theme(
    plot.title      = element_blank(),
    axis.title.x    = element_text(size = 20),
    axis.title.y    = element_text(size = 20, angle = 90),
    axis.text.y     = element_text(size = 20),
    axis.text.x     = element_text(size = 20),
    legend.position = "right",
    legend.text     = element_text(size = 10, hjust = 0),
    legend.title    = element_text(size = 12, hjust = 0)
  ) +
  guides(
    fill  = guide_legend(reverse = FALSE),
    color = guide_legend(override.aes = list(shape = 15, size = 4))
  )

ggsave("volcano_splicing.png", plot = p_volcano, width = 6, height = 6, units = "in", dpi = 300)

# --- Save all splicing events ---
all_events_df$FDR2log <- NULL
all_events_df$Name    <- NULL

write.csv2(all_events_df, "All_splicing_events.csv", row.names = FALSE)

# --- Filter significant events & Circos Plot ---
sig_events_df <- all_events_df[
  !is.na(all_events_df$FDR) & all_events_df$FDR < 0.05 &
    !is.na(all_events_df$IncLevelDifference) & abs(all_events_df$IncLevelDifference) > 0.1,
  , drop = FALSE
]

all_possible_types <- c("RI", "SE", "A5SS", "A3SS", "MXE")
counts_per_type    <- vapply(all_possible_types, function(t_name) sum(sig_events_df$Type == t_name), integer(1))
valid_types        <- all_possible_types[counts_per_type >= 2]

if (nrow(sig_events_df) == 0) {
  message("No significant splicing events found (sig_events_df is empty). Saving empty CSV and skipping Circos plot.")
  write_empty_splicing_tables()
} else {
  n_per_group_1 <- sum(samples_info$group == group_name_1)
  n_per_group_2 <- sum(samples_info$group == group_name_2)

  g1_cols <- paste0(group_name_1, "_", seq_len(n_per_group_1))
  g2_cols <- paste0(group_name_2, "_", seq_len(n_per_group_2))

  sig_events_df[, g1_cols] <- str_split_fixed(sig_events_df$IncLevel1, ",", n_per_group_1)
  sig_events_df[, g2_cols] <- str_split_fixed(sig_events_df$IncLevel2, ",", n_per_group_2)

  write.csv2(sig_events_df, "Splicing_significant_results.csv", row.names = FALSE)

  if (length(valid_types) < length(all_possible_types)) {
    message("Not every splicing type has at least 2 significant events. Skipping the circlize plot; CSV saved.")
  } else {
    links_map <- list(
      list(t1 = "RI",   t2 = "SE",   col = "blue4"),
      list(t1 = "RI",   t2 = "A5SS", col = "red"),
      list(t1 = "RI",   t2 = "A3SS", col = "palevioletred1"),
      list(t1 = "RI",   t2 = "MXE",  col = "yellow"),
      list(t1 = "SE",   t2 = "A5SS", col = "magenta4"),
      list(t1 = "SE",   t2 = "A3SS", col = "cyan1"),
      list(t1 = "SE",   t2 = "MXE",  col = "darkgreen"),
      list(t1 = "A5SS", t2 = "A3SS", col = "yellow4"),
      list(t1 = "A5SS", t2 = "MXE",  col = "orange"),
      list(t1 = "A3SS", t2 = "MXE",  col = "black")
    )

    types_subset <- intersect(all_possible_types, unique(sig_events_df$Type))
    sig_events_df$Type <- factor(sig_events_df$Type, levels = types_subset)

    circos_df <- sig_events_df[order(sig_events_df$Type), , drop = FALSE]
    circos_df$row_idx <- seq_len(nrow(circos_df))
    rownames(circos_df) <- circos_df$row_idx

    all_sample_cols <- c(g1_cols, g2_cols)

    circos_mat <- matrix(
      suppressWarnings(as.numeric(as.matrix(circos_df[, all_sample_cols, drop = FALSE]))),
      nrow     = nrow(circos_df),
      ncol     = length(all_sample_cols),
      dimnames = list(circos_df$row_idx, all_sample_cols)
    )

    if (anyNA(circos_mat)) {
      row_means <- rowMeans(circos_mat, na.rm = TRUE)
      row_means[!is.finite(row_means)] <- 0
      na_idx <- which(is.na(circos_mat), arr.ind = TRUE)
      circos_mat[na_idx] <- row_means[na_idx[, 1]]
    }

    offset_map <- c(RI = 0, SE = 200, A5SS = 300, A3SS = 400, MXE = 500)
    for (t_name in types_subset) {
      off <- unname(offset_map[t_name])
      if (off != 0) {
        idx_t <- circos_df$Type == t_name
        circos_mat[idx_t, ] <- ifelse(circos_mat[idx_t, ] >= 0, circos_mat[idx_t, ] + off, circos_mat[idx_t, ] - off)
      }
    }

    inc_diff_vals <- as.numeric(circos_df$IncLevelDifference)
    names(inc_diff_vals) <- circos_df$row_idx
    ylim_diff <- range(inc_diff_vals, na.rm = TRUE)
    if (!all(is.finite(ylim_diff)) || ylim_diff[1] == ylim_diff[2]) {
      ylim_diff <- c(-1, 1)
    }

    get_links <- function(t1, t2) {
      df1 <- circos_df[circos_df$Type == t1, , drop = FALSE]
      df2 <- circos_df[circos_df$Type == t2, , drop = FALSE]
      common_genes <- intersect(df1$GeneID, df2$GeneID)
      if (length(common_genes) == 0) return(data.frame())

      link_parts <- lapply(common_genes, function(g) {
        idx1 <- df1$row_idx[df1$GeneID == g]
        idx2 <- df2$row_idx[df2$GeneID == g]
        expand.grid(row_idx_1 = idx1, row_idx_2 = idx2)
      })
      do.call(rbind, link_parts)
    }

    links_table_list <- lapply(links_map, function(lm) {
      if (lm$t1 %in% types_subset && lm$t2 %in% types_subset) {
        df_link <- get_links(lm$t1, lm$t2)
        if (nrow(df_link) > 0) {
          df_link$Link_Type <- paste("Intersected", lm$t1, "&", lm$t2)
          df_link$Color     <- lm$col
          return(df_link)
        }
      }
      NULL
    })

    non_null_links <- Filter(Negate(is.null), links_table_list)
    links_df <- if (length(non_null_links) > 0) do.call(rbind, non_null_links) else data.frame()

    split_sizes  <- vapply(types_subset, function(t_name) sum(circos_df$Type == t_name), integer(1))
    split_factor <- factor(rep(types_subset, split_sizes), levels = types_subset)

    col_fun_main <- colorRamp2(
      c(0, 0.2, 0.4, 0.6, 0.8, 1,
        200, 200.2, 200.4, 200.6, 200.8, 201,
        300, 300.2, 300.4, 300.6, 300.8, 301,
        400, 400.2, 400.4, 400.6, 400.8, 401,
        500, 500.2, 500.4, 500.6, 500.8, 501),
      c("#e5f5e0", "#c7e9c0", "#a1d99b", "#74c476", "#31a354", "#006d2c",
        "#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c",
        "#f1eef6", "#d4b9da", "#c994c7", "#df65b0", "#dd1c77", "#980043",
        "#f2f0f7", "#dadaeb", "#cbc9e2", "#9e9ac8", "#756bb1", "#54278f",
        "#ffffb2", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026")
    )

    png("circlize_splicing_significant.png", width = 14.7, height = 17, units = "in", res = 600)
    plot.new()
    circle_size <- unit(1, "snpc")
    pushViewport(viewport(x = 0.5, y = 1, width = circle_size, height = circle_size, just = c("center", "top")))
    par(omi = gridOMI(), new = TRUE)

    circos.par(gap.after = rep(8, length(types_subset)), track.margin = c(0.02, 0.01))

    col_order_names <- c(g2_cols, g1_cols)
    circos.heatmap(
      circos_mat[, col_order_names, drop = FALSE],
      split         = split_factor,
      col           = col_fun_main,
      dend.side     = NULL,
      rownames.side = NULL,
      track.height  = 0.3,
      cluster       = TRUE
    )

    circos.track(ylim = ylim_diff, track.height = 0.15, panel.fun = function(x, y) {
      current_subset <- CELL_META$subset
      if (length(current_subset) > 0) {
        y_sub <- inc_diff_vals[current_subset]
        if (!is.null(CELL_META$row_order)) {
          y_sub <- y_sub[CELL_META$row_order]
        }
        circos.lines(CELL_META$cell.xlim, c(0, 0), lty = 2, col = "grey")
        circos.points(pch = 16, x = seq_along(y_sub) - 0.5, y = y_sub, col = ifelse(y_sub > 0, "red", "blue"))
      }
    }, cell.padding = c(0.02, 0, 0.02, 0))

    n1         <- length(g1_cols)
    n2         <- length(g2_cols)
    max_height <- n1 + n2

    for (i in seq_along(types_subset)) {
      circos.track(track.index = 1, panel.fun = function(x, y) {
        if (CELL_META$sector.numeric.index == i) {
          circos.rect(
            CELL_META$cell.xlim[2] + convert_x(1, "mm"), 0,
            CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), n1,
            col = "white", border = "black"
          )
          circos.text(
            CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), n1 / 2,
            group_name_1, cex = 1, facing = "clockwise"
          )

          circos.rect(
            CELL_META$cell.xlim[2] + convert_x(1, "mm"), n1,
            CELL_META$cell.xlim[2] + convert_x(6.5, "mm"), max_height,
            col = "white", border = "black"
          )
          circos.text(
            CELL_META$cell.xlim[2] + convert_x(3.5, "mm"), n1 + (n2 / 2),
            group_name_2, cex = 1, facing = "clockwise"
          )
        }
      }, bg.border = NA)
    }

    if (nrow(links_df) > 0) {
      for (lm in links_map) {
        if (lm$t1 %in% types_subset && lm$t2 %in% types_subset) {
          df_link <- links_df[links_df$Link_Type == paste("Intersected", lm$t1, "&", lm$t2), , drop = FALSE]
          if (nrow(df_link) > 0) {
            for (i in seq_len(nrow(df_link))) {
              circos.heatmap.link(df_link$row_idx_1[i], df_link$row_idx_2[i], col = lm$col)
            }
          }
        }
      }
    }

    legend_breaks <- c(0, 0.2, 0.4, 0.6, 0.8, 1)
    col_fun_mxe  <- colorRamp2(legend_breaks, c("#ffffb2", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026"))
    col_fun_ri   <- colorRamp2(legend_breaks, c("#e5f5e0", "#c7e9c0", "#a1d99b", "#74c476", "#31a354", "#006d2c"))
    col_fun_se   <- colorRamp2(legend_breaks, c("#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"))
    col_fun_a5ss <- colorRamp2(legend_breaks, c("#f1eef6", "#d4b9da", "#c994c7", "#df65b0", "#dd1c77", "#980043"))
    col_fun_a3ss <- colorRamp2(legend_breaks, c("#f2f0f7", "#dadaeb", "#cbc9e2", "#9e9ac8", "#756bb1", "#54278f"))

    active_legends <- list()

    if ("MXE" %in% circos_df$Type && sum(circos_df$Type == "MXE") > 0) {
      active_legends$MXE <- ComplexHeatmap::Legend(
        title = "Inc Level MXE", col_fun = col_fun_mxe, labels = legend_breaks, at = legend_breaks,
        direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
        grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
      )
    }
    if ("RI" %in% circos_df$Type && sum(circos_df$Type == "RI") > 0) {
      active_legends$RI <- ComplexHeatmap::Legend(
        title = "Inc Level RI", col_fun = col_fun_ri, labels = legend_breaks, at = legend_breaks,
        direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
        grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
      )
    }
    if ("SE" %in% circos_df$Type && sum(circos_df$Type == "SE") > 0) {
      active_legends$SE <- ComplexHeatmap::Legend(
        title = "Inc Level SE", col_fun = col_fun_se, labels = legend_breaks, at = legend_breaks,
        direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
        grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
      )
    }
    if ("A5SS" %in% circos_df$Type && sum(circos_df$Type == "A5SS") > 0) {
      active_legends$A5SS <- ComplexHeatmap::Legend(
        title = "Inc Level A5SS", col_fun = col_fun_a5ss, labels = legend_breaks, at = legend_breaks,
        direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
        grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
      )
    }
    if ("A3SS" %in% circos_df$Type && sum(circos_df$Type == "A3SS") > 0) {
      active_legends$A3SS <- ComplexHeatmap::Legend(
        title = "Inc Level A3SS", col_fun = col_fun_a3ss, labels = legend_breaks, at = legend_breaks,
        direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
        grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
      )
    }

    if (nrow(circos_df) > 0) {
      active_legends$inc_diff <- Legend(
        at = c("Lower", "Higher"), type = "points", legend_gp = gpar(col = c("blue", "red")),
        title = "IncLevelDiff", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
        grid_width = unit(0.5, "cm"), grid_height = unit(5, "mm"), background = "white"
      )
    }

    all_link_labels <- c(
      "Intersected RI & SE", "Intersected RI & A5SS", "Intersected RI & A3SS", "Intersected RI & MXE",
      "Intersected SE & A5SS", "Intersected SE & A3SS", "Intersected SE & MXE",
      "Intersected A5SS & A3SS", "Intersected A5SS & MXE", "Intersected A3SS & MXE"
    )
    all_link_colors <- c("blue4", "red", "palevioletred1", "yellow", "magenta4", "cyan1", "darkgreen", "yellow4", "orange", "black")

    if (nrow(links_df) > 0) {
      present_links <- intersect(all_link_labels, unique(links_df$Link_Type))
      if (length(present_links) > 0) {
        matched_indices <- match(present_links, all_link_labels)
        active_legends$link <- Legend(
          at = all_link_labels[matched_indices],
          type = "lines",
          legend_gp = gpar(col = all_link_colors[matched_indices], lwd = 2),
          title = "Correlation links",
          labels_gp = gpar(fontsize = 12),
          title_gp = gpar(fontsize = 16),
          grid_width = unit(0.5, "cm"),
          grid_height = unit(5, "mm"),
          background = "white"
        )
      }
    }

    upViewport()

    if (length(active_legends) > 0) {
      lgd_list <- do.call(packLegend, c(active_legends, list(direction = "horizontal", gap = unit(5, "mm"))))
      draw(lgd_list, y = unit(1, "npc") - circle_size, just = "top")
    }

    circos.clear()
    dev.off()
  }
}

cat("--- SPLICING POSTPROCESSING COMPLETED SUCCESSFULLY ---\n")
