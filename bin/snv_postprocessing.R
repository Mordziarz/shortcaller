#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript snv_postprocessing.R <variants_matrix.tsv> <samples_table.csv> [merged.gtf] [min_dp] [max_rpbz] [splice_flank_bp] [min_pooled_maf]")
}

matrix_file     <- args[1]
samples_file    <- args[2]
gtf_file        <- if (length(args) >= 3 && nzchar(args[3])) args[3] else NA_character_
min_dp          <- if (length(args) >= 4) as.numeric(args[4]) else 10
max_abs_rpbz    <- if (length(args) >= 5) as.numeric(args[5]) else 3.0
splice_flank_bp <- if (length(args) >= 6) as.integer(args[6]) else 6L
min_pooled_maf  <- if (length(args) >= 7) as.numeric(args[7]) else 0.05

suppressPackageStartupMessages({
  library(data.table)
  library(rtracklayer)
  library(limma)
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(scales)
  library(circlize)
  library(ComplexHeatmap)
  library(grid)
  library(gridBase)
})

options(scipen = 999)
options(ggrepel.max.overlaps = Inf)

cat("--- STARTING SNV POSTPROCESSING ---\n")
message(sprintf(
  "QC parameters: min_dp=%d | max_|RPBZ|=%.1f | splice_flank=%d bp | min_pooled_maf=%.2f",
  as.integer(min_dp), max_abs_rpbz, as.integer(splice_flank_bp), min_pooled_maf
))

samples_info <- fread(samples_file)
if (!all(c("sample", "group") %in% names(samples_info))) {
  stop("CSV must contain 'sample' and 'group' columns.")
}
samples_info[, sample := trimws(as.character(sample))]
samples_info[, group  := trimws(as.character(group))]

group_map     <- setNames(samples_info$group, samples_info$sample)
unique_groups <- unique(samples_info$group)

if (length(unique_groups) != 2) {
  stop("Exactly two groups are required for comparison.")
}

group_name_1 <- unique_groups[1]
group_name_2 <- unique_groups[2]
message(sprintf("Group 1: %s | Group 2: %s", group_name_1, group_name_2))

write_empty_snv_outputs <- function() {
  empty_dt <- data.table(
    CHROM = character(0), POS = integer(0), REF = character(0), ALT = character(0),
    Substitution = character(0), RPBZ = numeric(0),
    p_value = numeric(0), p_adj = numeric(0),
    Ann_Allele = character(0), Effect = character(0), Impact = character(0),
    Gene_Name = character(0), Gene_ID = character(0), Feature_Type = character(0),
    transcript_id = character(0), BioType = character(0), Rank = character(0),
    HGVS_c = character(0), HGVS_p = character(0),
    delta_AF = numeric(0), delta_RF = numeric(0), Simple_Effect = character(0)
  )
  write.csv2(empty_dt, "All_snv.csv", row.names = FALSE)
  write.csv2(empty_dt, "SNV_significant_results.csv", row.names = FALSE)
}

if (!file.exists(matrix_file) || file.info(matrix_file)$size == 0) {
  message("Variants matrix file is empty. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

dt <- fread(
  matrix_file,
  sep = "\t",
  header = TRUE,
  dec = ".",
  quote = "",
  colClasses = "character"
)

if (nrow(dt) == 0) {
  message("No variants present in matrix file. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

# Keep biallelic SNVs only
dt <- dt[nchar(REF) == 1 & nchar(ALT) == 1]
if (nrow(dt) == 0) {
  message("No single nucleotide variants after filtering. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

id_cols <- c("CHROM", "POS", "REF", "ALT")
dt[, POS := as.integer(POS)]
dt <- unique(dt, by = id_cols)

dt[, Substitution := paste0(REF, ">", ALT)]
dt[, RPBZ := suppressWarnings(as.numeric(ifelse(is.na(RPBZ) | RPBZ == ".", NA_character_, RPBZ)))]

# --- Filter 1: Read Position Bias (read-end / overhang artifacts) ---
n_before_rpbz <- nrow(dt)
dt <- dt[is.na(RPBZ) | abs(RPBZ) <= max_abs_rpbz]
message(sprintf(
  "Filtered %d SNVs with |RPBZ| > %.1f (%d remaining).",
  n_before_rpbz - nrow(dt), max_abs_rpbz, nrow(dt)
))

if (nrow(dt) == 0) {
  message("No variants remaining after RPBZ filter. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

# --- Filter 2: Splice-junction proximity filter (replaces SplitNCigarReads overhang trimming) ---
if (!is.na(gtf_file) && file.exists(gtf_file) && splice_flank_bp > 0L) {
  gtf_gr <- rtracklayer::import(gtf_file)
  gtf_exons <- as.data.table(gtf_gr)[
    type == "exon" & !is.na(transcript_id),
    .(
      seqnames      = as.character(seqnames),
      start         = as.integer(start),
      end           = as.integer(end),
      transcript_id = as.character(transcript_id)
    )
  ]

  if (nrow(gtf_exons) > 0) {
    setorder(gtf_exons, transcript_id, start)
    gtf_exons[, `:=`(exon_idx = seq_len(.N), n_exons = .N), by = transcript_id]
    multi_exons <- gtf_exons[n_exons >= 2L]

    if (nrow(multi_exons) > 0) {
      # Internal splice junctions only (exclude transcript 5' start and 3' end)
      b_end   <- multi_exons[exon_idx < n_exons, .(CHROM = seqnames, boundary = end)]
      b_start <- multi_exons[exon_idx > 1L,      .(CHROM = seqnames, boundary = start)]
      boundaries <- unique(rbind(b_end, b_start))
      boundaries[, `:=`(
        win_start = pmax(1L, boundary - splice_flank_bp),
        win_end   = boundary + splice_flank_bp
      )]
      setkey(boundaries, CHROM, win_start, win_end)

      var_pos <- unique(dt[, .(CHROM, pos_start = POS, pos_end = POS)])
      setkey(var_pos, CHROM, pos_start, pos_end)

      ov <- foverlaps(
        var_pos, boundaries,
        by.x = c("CHROM", "pos_start", "pos_end"),
        by.y = c("CHROM", "win_start", "win_end"),
        nomatch = NULL
      )

      if (nrow(ov) > 0) {
        near_sites <- unique(ov[, .(CHROM, POS = pos_start)])
        n_before_sj <- nrow(dt)
        dt <- dt[!near_sites, on = c("CHROM", "POS")]
        message(sprintf(
          "Filtered %d SNVs within %d bp of internal splice junctions (%d remaining).",
          n_before_sj - nrow(dt), splice_flank_bp, nrow(dt)
        ))
      } else {
        message(sprintf("Filtered 0 SNVs within %d bp of internal splice junctions.", splice_flank_bp))
      }
    }
  }
}

if (nrow(dt) == 0) {
  message("No variants remaining after splice-junction filter. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

# --- Parse first SnpEff ANN entry ---
dt[, ANN_clean := gsub("[\"']", "", ifelse(is.na(ANN), "", ANN))]
dt[, ANN_clean := sub(",.*", "", ANN_clean)]

annotation_cols <- c(
  "Substitution", "RPBZ",
  "Ann_Allele", "Effect", "Impact", "Gene_Name", "Gene_ID",
  "Feature_Type", "transcript_id", "BioType", "Rank", "HGVS_c", "HGVS_p"
)

ann_split_cols <- c(
  "Ann_Allele", "Effect", "Impact", "Gene_Name", "Gene_ID",
  "Feature_Type", "transcript_id", "BioType", "Rank", "HGVS_c", "HGVS_p"
)

dt[, (ann_split_cols) := tstrsplit(ANN_clean, "\\|", keep = 1:11, fill = "")]

clean_gene_id <- function(x) {
  out <- sub("^GENE\\.", "", x)
  out <- sub("~~.*$", "", out)
  out <- sub("\\.p[0-9]+$", "", out)
  is_cl <- grepl("CL\\.[0-9]+", out)
  out[is_cl] <- sub(".*(CL\\.[0-9]+).*", "\\1", out[is_cl])
  out
}

dt[Effect == "intergenic_region", c("Gene_Name", "Gene_ID", "transcript_id") := "intergenic"]
dt[Effect != "intergenic_region", `:=`(
  Gene_Name     = clean_gene_id(Gene_ID),
  Gene_ID       = clean_gene_id(Gene_ID),
  transcript_id = sub("\\.p[0-9]+$", "", transcript_id)
)]

dt[, c("ANN", "ANN_clean") := NULL]

dt_annotations <- unique(dt[, .SD, .SDcols = c(id_cols, annotation_cols)], by = id_cols)
sample_cols    <- setdiff(names(dt), c(id_cols, annotation_cols))

dt[, (sample_cols) := lapply(.SD, as.character), .SDcols = sample_cols]

dt_long <- melt(
  dt,
  id.vars       = id_cols,
  measure.vars  = sample_cols,
  variable.name = "Sample_Metric",
  value.name    = "Value"
)

dt_long[, c("Sample", "Metric") := tstrsplit(Sample_Metric, "_(?=[^_]+$)", perl = TRUE)]
dt_long[, Sample_Metric := NULL]

dt_wide_samples <- dcast(
  dt_long,
  CHROM + POS + REF + ALT + Sample ~ Metric,
  value.var     = "Value",
  fun.aggregate = function(x) x[1]
)

parse_vcf_num <- function(x, default_val = 0) {
  x_clean <- sub(",.*", "", as.character(x))
  val <- suppressWarnings(as.numeric(ifelse(is.na(x_clean) | x_clean == ".", NA_character_, x_clean)))
  ifelse(is.na(val), default_val, val)
}

if (!"SP" %in% names(dt_wide_samples)) dt_wide_samples[, SP := "."]
if (!"GT" %in% names(dt_wide_samples)) dt_wide_samples[, GT := "./."]

if ("AD" %in% names(dt_wide_samples)) {
  ad_clean <- ifelse(is.na(dt_wide_samples$AD) | dt_wide_samples$AD == ".", "0,0", as.character(dt_wide_samples$AD))
  ad_parts <- tstrsplit(ad_clean, ",", fixed = TRUE, fill = "0")
  dt_wide_samples[, `:=`(
    RO = parse_vcf_num(ad_parts[[1]], 0),
    AO = if (length(ad_parts) >= 2L) parse_vcf_num(ad_parts[[2]], 0) else 0
  )]
} else {
  dt_wide_samples[, `:=`(
    RO = parse_vcf_num(RO, 0),
    AO = parse_vcf_num(AO, 0)
  )]
}

dt_wide_samples[, `:=`(
  DP     = parse_vcf_num(DP, 0),
  SP     = parse_vcf_num(SP, NA_real_),
  DP_eff = RO + AO,
  Group  = unname(group_map[Sample])
)]

dt_wide_samples[, `:=`(
  RF        = ifelse(DP_eff > 0, RO / DP_eff, NA_real_),
  AF        = ifelse(DP_eff > 0, AO / DP_eff, NA_real_),
  Successes = AO,
  Failures  = RO
)]

# --- Filter 3: Coverage & recurrence across replicates ---
dt_model_prep <- dt_wide_samples[DP_eff >= min_dp & Group %in% c(group_name_1, group_name_2)]

if (nrow(dt_model_prep) == 0) {
  message("No variants passed minimum per-sample coverage filter. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

min_cov_g1 <- max(1L, as.integer(ceiling(sum(samples_info$group == group_name_1) / 2)))
min_cov_g2 <- max(1L, as.integer(ceiling(sum(samples_info$group == group_name_2) / 2)))

dt_model_prep[, has_AF := !is.na(AF) & AF > 0]

variant_group_stats <- dt_model_prep[, .(
  n_cov       = .N,
  prop_AF_pos = sum(has_AF) / .N
), by = .(CHROM, POS, REF, ALT, Group)]

cov_wide  <- dcast(variant_group_stats, CHROM + POS + REF + ALT ~ Group, value.var = "n_cov",       fill = 0L)
prop_wide <- dcast(variant_group_stats, CHROM + POS + REF + ALT ~ Group, value.var = "prop_AF_pos", fill = 0)

for (g in c(group_name_1, group_name_2)) {
  if (!g %in% names(cov_wide))  cov_wide[,  (g) := 0L]
  if (!g %in% names(prop_wide)) prop_wide[, (g) := 0]
}

pass_cov  <- cov_wide[get(group_name_1) >= min_cov_g1 & get(group_name_2) >= min_cov_g2, ..id_cols]
pass_prop <- prop_wide[(get(group_name_1) >= 0.5) | (get(group_name_2) >= 0.5), ..id_cols]
qualified_ids <- merge(pass_cov, pass_prop, by = id_cols)

dt_model_prep <- dt_model_prep[qualified_ids, on = id_cols, nomatch = NULL]
dt_model_prep[, has_AF := NULL]

if (nrow(dt_model_prep) == 0) {
  message("No variants qualified for statistical testing after coverage/recurrence filters. Writing empty CSV outputs.")
  write_empty_snv_outputs()
  quit(save = "no", status = 0)
}

# --- Filter 4: Group-blind independent filtering by pooled minor allele frequency ---
# Removes fixed homozygous differences against reference (AF ~ 1 across all samples)
# without inspecting group labels, preserving FDR calibration.
if (min_pooled_maf > 0) {
  pooled_stats <- dt_model_prep[, .(
    tot_ao = sum(AO, na.rm = TRUE),
    tot_ro = sum(RO, na.rm = TRUE)
  ), by = id_cols]
  pooled_stats[, pooled_af  := ifelse((tot_ao + tot_ro) > 0, tot_ao / (tot_ao + tot_ro), NA_real_)]
  pooled_stats[, pooled_maf := pmin(pooled_af, 1 - pooled_af)]

  n_before_maf  <- nrow(pooled_stats)
  qualified_ids <- pooled_stats[!is.na(pooled_maf) & pooled_maf >= min_pooled_maf, ..id_cols]
  dt_model_prep <- dt_model_prep[qualified_ids, on = id_cols, nomatch = NULL]

  message(sprintf(
    "Independent filtering (pooled MAF >= %.2f): removed %d nearly invariant sites (%d remaining).",
    min_pooled_maf, n_before_maf - nrow(qualified_ids), nrow(qualified_ids)
  ))

  if (nrow(dt_model_prep) == 0) {
    message("No polymorphic variants remaining after pooled MAF filter. Writing empty CSV outputs.")
    write_empty_snv_outputs()
    quit(save = "no", status = 0)
  }
}

variant_list <- split(dt_model_prep, by = id_cols)
message(sprintf("Number of variants qualified for moderated quasi-binomial GLM testing: %d", length(variant_list)))

# --- Quasi-binomial GLM (empirical Bayes moderated deviance F-test) ---
fit_variant_quasibinom <- function(sub_df, g1, g2) {
  base_row <- data.table(
    CHROM      = sub_df$CHROM[1],
    POS        = as.integer(sub_df$POS[1]),
    REF        = sub_df$REF[1],
    ALT        = sub_df$ALT[1],
    dev_diff   = 0.0,
    phi_dev    = NA_real_,
    df_resid   = NA_real_,
    fallback_p = 1.0,
    is_ql      = FALSE
  )

  tot_s <- sum(sub_df$Successes, na.rm = TRUE)
  tot_f <- sum(sub_df$Failures,  na.rm = TRUE)
  if (tot_s == 0 || tot_f == 0) return(base_row)

  model_df <- data.frame(
    Successes = sub_df$Successes,
    Failures  = sub_df$Failures,
    Group     = factor(sub_df$Group, levels = c(g1, g2))
  )

  # Fallback to Fisher's exact test only when there is no replication (df_resid == 0)
  if (nrow(model_df) <= 2L) {
    agg <- sub_df[, .(Successes = sum(Successes), Failures = sum(Failures)), by = Group]
    if (nrow(agg) < 2L) return(base_row)
    mat <- matrix(
      c(agg[Group == g1, Successes], agg[Group == g1, Failures],
        agg[Group == g2, Successes], agg[Group == g2, Failures]),
      nrow = 2, byrow = TRUE
    )
    if (any(rowSums(mat) == 0) || any(colSums(mat) == 0)) return(base_row)
    base_row[, fallback_p := tryCatch(fisher.test(mat)$p.value, error = function(e) 1.0)]
    return(base_row)
  }

  tryCatch({
    fit <- suppressWarnings(
      glm(cbind(Successes, Failures) ~ Group, family = quasibinomial(), data = model_df)
    )
    df_r <- fit$df.residual
    if (is.na(df_r) || df_r <= 0) return(base_row)

    d_diff <- max(0, fit$null.deviance - fit$deviance)
    p_dev  <- fit$deviance / df_r
    if (is.na(p_dev) || !is.finite(p_dev) || p_dev < 0) return(base_row)

    base_row[, `:=`(
      dev_diff = d_diff,
      phi_dev  = p_dev,
      df_resid = as.numeric(df_r),
      is_ql    = TRUE
    )]
    base_row
  }, error = function(e) base_row)
}

stats_dt <- rbindlist(lapply(
  variant_list,
  fit_variant_quasibinom,
  g1 = group_name_1,
  g2 = group_name_2
))

stats_dt[, p_value := fallback_p]
ql_idx <- which(
  stats_dt$is_ql &
    is.finite(stats_dt$phi_dev) & stats_dt$phi_dev >= 0 &
    is.finite(stats_dt$df_resid) & stats_dt$df_resid > 0
)

if (length(ql_idx) >= 3L) {
  sv <- tryCatch(
    squeezeVar(stats_dt$phi_dev[ql_idx], df = stats_dt$df_resid[ql_idx], robust = TRUE),
    error = function(e) tryCatch(
      squeezeVar(stats_dt$phi_dev[ql_idx], df = stats_dt$df_resid[ql_idx], robust = FALSE),
      error = function(e2) NULL
    )
  )

  if (!is.null(sv)) {
    # Apply binomial dispersion floor (>= 1) AFTER empirical Bayes moderation
    phi_post <- pmax(1.0, sv$var.post)
    df_tot   <- sv$df.prior + stats_dt$df_resid[ql_idx]
    p_ql     <- pf(stats_dt$dev_diff[ql_idx] / phi_post, df1 = 1, df2 = df_tot, lower.tail = FALSE)
    p_ql[is.na(p_ql) | !is.finite(p_ql)] <- 1.0
    stats_dt[ql_idx, p_value := p_ql]

    message(sprintf(
      "Empirical Bayes dispersion moderation (squeezeVar): prior_df=%.2f | prior_phi=%.2f",
      median(sv$df.prior, na.rm = TRUE), median(sv$var.prior, na.rm = TRUE)
    ))
  } else {
    phi_post <- pmax(1.0, stats_dt$phi_dev[ql_idx])
    p_ql     <- pf(stats_dt$dev_diff[ql_idx] / phi_post, df1 = 1, df2 = stats_dt$df_resid[ql_idx], lower.tail = FALSE)
    p_ql[is.na(p_ql) | !is.finite(p_ql)] <- 1.0
    stats_dt[ql_idx, p_value := p_ql]
  }
} else if (length(ql_idx) > 0L) {
  phi_post <- pmax(1.0, stats_dt$phi_dev[ql_idx])
  p_ql     <- pf(stats_dt$dev_diff[ql_idx] / phi_post, df1 = 1, df2 = stats_dt$df_resid[ql_idx], lower.tail = FALSE)
  p_ql[is.na(p_ql) | !is.finite(p_ql)] <- 1.0
  stats_dt[ql_idx, p_value := p_ql]
}

results_stats <- stats_dt[, .(CHROM, POS, REF, ALT, p_value)]
results_stats[, p_adj := p.adjust(p_value, method = "BH")]

# Compute delta_AF and delta_RF on the exact same covered samples used in the GLM
group_means <- dt_model_prep[, .(
  mean_AF = mean(AF, na.rm = TRUE),
  mean_RF = mean(RF, na.rm = TRUE)
), by = .(CHROM, POS, REF, ALT, Group)]

means_wide <- dcast(group_means, CHROM + POS + REF + ALT ~ Group, value.var = c("mean_AF", "mean_RF"))
means_wide[, `:=`(
  delta_AF = get(paste0("mean_AF_", group_name_2)) - get(paste0("mean_AF_", group_name_1)),
  delta_RF = get(paste0("mean_RF_", group_name_2)) - get(paste0("mean_RF_", group_name_1))
)]
means_delta <- means_wide[, .(CHROM, POS, REF, ALT, delta_AF, delta_RF)]

dt_wide_all_metrics <- dcast(
  dt_wide_samples[qualified_ids, on = id_cols, nomatch = NULL],
  CHROM + POS + REF + ALT ~ Sample,
  value.var     = c("GT", "DP", "RO", "AO", "RF", "AF", "SP"),
  fun.aggregate = function(x) x[1]
)

final_output <- merge(results_stats, dt_annotations,      by = id_cols, all.x = TRUE)
final_output <- merge(final_output,  means_delta,         by = id_cols, all.x = TRUE)
final_output <- merge(final_output,  dt_wide_all_metrics, by = id_cols, all.x = TRUE)

final_output[, Simple_Effect := fcase(
  grepl("missense_variant", Effect),    "Missense",
  grepl("5_prime_UTR_variant", Effect), "5' UTR",
  grepl("3_prime_UTR_variant", Effect), "3' UTR",
  grepl("synonymous_variant", Effect),  "Synonymous",
  default = "Other"
)]

setorder(final_output, p_adj)
write.csv2(final_output, "All_snv.csv", row.names = FALSE)

# --- Classification for Plots ---
final_output[, delta_AF := as.numeric(delta_AF)]
final_output[, p_adj    := as.numeric(p_adj)]

final_output[, AltAlleleFracDifference := "Not significant"]
final_output[!is.na(delta_AF) & !is.na(p_adj) & delta_AF >  0.1 & p_adj < 0.05, AltAlleleFracDifference := "Higher"]
final_output[!is.na(delta_AF) & !is.na(p_adj) & delta_AF < -0.1 & p_adj < 0.05, AltAlleleFracDifference := "Lower"]

final_output[, Plot_Effect := ifelse(
  AltAlleleFracDifference == "Not significant",
  "Not significant",
  Simple_Effect
)]

final_output[, Significance := ifelse(
  AltAlleleFracDifference == "Not significant",
  "Not Significant",
  "Significant"
)]

effect_colors <- c(
  "Missense"        = "blue4",
  "5' UTR"          = "cyan4",
  "3' UTR"          = "yellow4",
  "Synonymous"      = "palevioletred1",
  "Other"           = "magenta3",
  "Not significant" = "grey25"
)

effect_fills <- c(
  "Missense"        = "blue1",
  "5' UTR"          = "cyan1",
  "3' UTR"          = "yellow1",
  "Synonymous"      = "palevioletred2",
  "Other"           = "magenta1",
  "Not significant" = "grey50"
)

# --- Barplot 1: Total detected SNVs ---
barplot_all_data <- final_output %>% count(Simple_Effect)

p_bar_all <- ggplot(barplot_all_data, aes(x = Simple_Effect, y = n, fill = Simple_Effect)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = effect_colors) +
  theme_bw(base_size = 14) +
  labs(title = "Total Detected Single Nucleotide Variants", x = "Effect Type", y = "Count") +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1, face = "bold", size = 12),
    axis.text.y     = element_text(size = 12),
    legend.position = "none"
  )

ggsave("single_nucleotide_variant_total_barplot.png", plot = p_bar_all, width = 8, height = 6, dpi = 300)

# --- Barplot 2: Significant vs Not Significant ---
barplot_data <- final_output %>% count(Simple_Effect, Significance)

p_bar <- ggplot(barplot_data, aes(x = Simple_Effect, y = n, fill = Significance)) +
  geom_bar(stat = "identity", position = "stack", color = "black", linewidth = 0.2) +
  scale_fill_manual(values = c("Not Significant" = "grey70", "Significant" = "firebrick")) +
  theme_minimal(base_size = 14) +
  labs(title = "Detected Single Nucleotide Variants", x = "Effect Type", y = "Count", fill = "Status") +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave("single_nucleotide_variant_barplot.png", plot = p_bar, width = 8, height = 6, dpi = 300)

# --- Volcano Plot ---
volcano_df <- copy(final_output)
volcano_df[, Name := NA_character_]
volcano_df[, neg_log10_padj := -log10(pmax(p_adj, 1e-300))]
volcano_df[, Plot_Effect := factor(
  Plot_Effect,
  levels = c("Missense", "5' UTR", "3' UTR", "Synonymous", "Other", "Not significant")
)]

p_volcano <- ggplot(
  volcano_df,
  aes(x = delta_AF, y = neg_log10_padj, color = Plot_Effect, shape = AltAlleleFracDifference, fill = Plot_Effect)
) +
  geom_point(alpha = 0.5) +
  geom_label_repel(show.legend = FALSE, aes(label = ifelse(!is.na(Name) & Name != "", Name, ""))) +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dotted", linewidth = 0.5) +
  geom_hline(yintercept = 1.30103, linetype = "dotted", linewidth = 0.4) +
  xlab(expression("Alternative Allele Difference")) +
  ylab("-log10(padj)") +
  scale_color_manual("Effect", values = effect_colors) +
  scale_fill_manual("Effect", values = effect_fills) +
  scale_shape_manual(
    "Alternative Allele Difference",
    values = c("Higher" = 21, "Lower" = 22, "Not significant" = 24)
  ) +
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
    color = guide_legend(override.aes = list(shape = 15, size = 4)),
    shape = guide_legend(override.aes = list(size = 4))
  )

ggsave("volcano_single_nucleotide_variant.png", plot = p_volcano, width = 7, height = 6, units = "in", dpi = 300)

# --- Significant SNVs & Circos Plot ---
snv_sig <- final_output[!is.na(p_adj) & p_adj < 0.05 & !is.na(delta_AF) & abs(delta_AF) > 0.1]

output_filename <- "SNV_significant_results.csv"
write.csv2(snv_sig, output_filename, row.names = FALSE)

message(sprintf("Significant SNVs (padj < 0.05 & |delta_AF| > 0.1): %d", nrow(snv_sig)))
message("Starting Circos plot generation...")

samples_g1 <- names(group_map)[group_map == group_name_1]
samples_g2 <- names(group_map)[group_map == group_name_2]
af_g1_cols <- intersect(paste0("AF_", samples_g1), names(final_output))
af_g2_cols <- intersect(paste0("AF_", samples_g2), names(final_output))

all_possible_types <- c("Missense", "5' UTR", "3' UTR", "Synonymous", "Other")
counts_per_type    <- vapply(all_possible_types, function(t_name) sum(snv_sig$Simple_Effect == t_name), integer(1))
valid_types        <- all_possible_types[counts_per_type >= 2]

if (nrow(snv_sig) == 0) {
  message("No significant SNV events found (snv_sig is empty). Skipping Circos plot.")
} else if (length(valid_types) < length(all_possible_types)) {
  message("Not every SNV type has at least 2 significant events. Skipping the circlize plot; CSV saved.")
} else {
  links_map <- list(
    list(t1 = "Missense",   t2 = "5' UTR",     col = "blue4"),
    list(t1 = "Missense",   t2 = "3' UTR",     col = "red"),
    list(t1 = "Missense",   t2 = "Synonymous", col = "palevioletred1"),
    list(t1 = "Missense",   t2 = "Other",      col = "yellow"),
    list(t1 = "5' UTR",     t2 = "3' UTR",     col = "magenta4"),
    list(t1 = "5' UTR",     t2 = "Synonymous", col = "cyan1"),
    list(t1 = "5' UTR",     t2 = "Other",      col = "darkgreen"),
    list(t1 = "3' UTR",     t2 = "Synonymous", col = "yellow4"),
    list(t1 = "3' UTR",     t2 = "Other",      col = "orange"),
    list(t1 = "Synonymous", t2 = "Other",      col = "black")
  )

  types_subset <- intersect(all_possible_types, unique(snv_sig$Simple_Effect))
  snv_sig[, Simple_Effect := factor(Simple_Effect, levels = types_subset)]

  circos_df <- copy(snv_sig[order(Simple_Effect)])
  circos_df[, row_idx := seq_len(.N)]

  g1_cols         <- af_g1_cols
  g2_cols         <- af_g2_cols
  all_sample_cols <- c(g1_cols, g2_cols)

  circos_mat <- as.matrix(circos_df[, ..all_sample_cols])
  storage.mode(circos_mat) <- "numeric"
  rownames(circos_mat) <- circos_df$row_idx
  circos_mat[is.na(circos_mat)] <- 0

  offset_map <- c("Missense" = 0, "5' UTR" = 200, "3' UTR" = 300, "Synonymous" = 400, "Other" = 500)
  for (t_name in types_subset) {
    off <- unname(offset_map[t_name])
    if (off != 0) {
      idx_t <- circos_df$Simple_Effect == t_name
      circos_mat[idx_t, ] <- ifelse(circos_mat[idx_t, ] >= 0, circos_mat[idx_t, ] + off, circos_mat[idx_t, ] - off)
    }
  }

  delta_af_vals <- as.numeric(circos_df$delta_AF)
  names(delta_af_vals) <- circos_df$row_idx
  ylim_diff <- range(delta_af_vals, na.rm = TRUE)
  if (!all(is.finite(ylim_diff)) || ylim_diff[1] == ylim_diff[2]) {
    ylim_diff <- c(-1, 1)
  }

  get_links <- function(t1, t2) {
    df1 <- circos_df[Simple_Effect == t1]
    df2 <- circos_df[Simple_Effect == t2]
    common_genes <- intersect(df1$Gene_ID, df2$Gene_ID)
    common_genes <- common_genes[!is.na(common_genes) & common_genes != "intergenic" & nzchar(common_genes)]
    if (length(common_genes) == 0) return(data.frame())

    link_parts <- lapply(common_genes, function(g) {
      idx1 <- df1$row_idx[df1$Gene_ID == g]
      idx2 <- df2$row_idx[df2$Gene_ID == g]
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

  split_sizes  <- vapply(types_subset, function(t_name) sum(circos_df$Simple_Effect == t_name), integer(1))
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

  png("circlize_snv_significant.png", width = 14.7, height = 17, units = "in", res = 600)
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
      y_sub <- delta_af_vals[current_subset]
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
  col_fun_other <- colorRamp2(legend_breaks, c("#ffffb2", "#fed976", "#feb24c", "#fd8d3c", "#f03b20", "#bd0026"))
  col_fun_miss  <- colorRamp2(legend_breaks, c("#e5f5e0", "#c7e9c0", "#a1d99b", "#74c476", "#31a354", "#006d2c"))
  col_fun_utr5  <- colorRamp2(legend_breaks, c("#eff3ff", "#c6dbef", "#9ecae1", "#6baed6", "#3182bd", "#08519c"))
  col_fun_utr3  <- colorRamp2(legend_breaks, c("#f1eef6", "#d4b9da", "#c994c7", "#df65b0", "#dd1c77", "#980043"))
  col_fun_syn   <- colorRamp2(legend_breaks, c("#f2f0f7", "#dadaeb", "#cbc9e2", "#9e9ac8", "#756bb1", "#54278f"))

  active_legends <- list()

  if ("Other" %in% circos_df$Simple_Effect && sum(circos_df$Simple_Effect == "Other") > 0) {
    active_legends$Other <- ComplexHeatmap::Legend(
      title = "AF Other", col_fun = col_fun_other, labels = legend_breaks, at = legend_breaks,
      direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
    )
  }
  if ("Missense" %in% circos_df$Simple_Effect && sum(circos_df$Simple_Effect == "Missense") > 0) {
    active_legends$Missense <- ComplexHeatmap::Legend(
      title = "AF Missense", col_fun = col_fun_miss, labels = legend_breaks, at = legend_breaks,
      direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
    )
  }
  if ("5' UTR" %in% circos_df$Simple_Effect && sum(circos_df$Simple_Effect == "5' UTR") > 0) {
    active_legends$UTR5 <- ComplexHeatmap::Legend(
      title = "AF 5' UTR", col_fun = col_fun_utr5, labels = legend_breaks, at = legend_breaks,
      direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
    )
  }
  if ("3' UTR" %in% circos_df$Simple_Effect && sum(circos_df$Simple_Effect == "3' UTR") > 0) {
    active_legends$UTR3 <- ComplexHeatmap::Legend(
      title = "AF 3' UTR", col_fun = col_fun_utr3, labels = legend_breaks, at = legend_breaks,
      direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
    )
  }
  if ("Synonymous" %in% circos_df$Simple_Effect && sum(circos_df$Simple_Effect == "Synonymous") > 0) {
    active_legends$Synonymous <- ComplexHeatmap::Legend(
      title = "AF Synonymous", col_fun = col_fun_syn, labels = legend_breaks, at = legend_breaks,
      direction = "horizontal", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(3, "cm"), grid_height = unit(5, "mm")
    )
  }

  if (nrow(circos_df) > 0) {
    active_legends$af_diff <- Legend(
      at = c("Lower", "Higher"), type = "points", legend_gp = gpar(col = c("blue", "red")),
      title = "AF Difference", labels_gp = gpar(fontsize = 12), title_gp = gpar(fontsize = 16),
      grid_width = unit(0.5, "cm"), grid_height = unit(5, "mm"), background = "white"
    )
  }

  all_link_labels <- c(
    "Intersected Missense & 5' UTR", "Intersected Missense & 3' UTR", "Intersected Missense & Synonymous", "Intersected Missense & Other",
    "Intersected 5' UTR & 3' UTR", "Intersected 5' UTR & Synonymous", "Intersected 5' UTR & Other",
    "Intersected 3' UTR & Synonymous", "Intersected 3' UTR & Other", "Intersected Synonymous & Other"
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
        title = "Gene Intersection",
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
    lgd_list <- do.call(packLegend, c(active_legends, list(direction = "horizontal", gap = unit(7, "mm"))))
    draw(lgd_list, y = unit(1, "npc") - circle_size, just = "top")
  }

  circos.clear()
  dev.off()
}

cat("--- SNV POSTPROCESSING COMPLETED SUCCESSFULLY ---\n")
