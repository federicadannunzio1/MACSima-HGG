# =============================================================================
# 06_gating.R — Rule-based cell type gating for MACSima imaging data
#
# Gating tree: config/gating_tree.yaml (single source; reference diagram
# info/gating strategy for the analysis.png; adaptations commented there;
# diagram of the tree: docs/gating_tree.md). Per-patient GMM thresholds for
# each gating marker; the tree assigns one cell type per cell.
#
# Output: cell type per cell + fractions per patient
# =============================================================================

source(file.path(getwd(), "R/config.R"))
cfg <- load_config()
source(file.path(getwd(), "R/io.R"))
source(file.path(getwd(), "R/markers.R"))
source(file.path(getwd(), "code/utils/plot_utils.R"))
source(file.path(getwd(), "code/utils/gating_tree.R"))

library(Seurat)
library(mclust)
library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(pheatmap)
library(RColorBrewer)

message("=== Step 6: Rule-based gating ===")

GATING <- read_gating_tree(file.path(getwd(), "config/gating_tree.yaml"))
THR    <- GATING$thresholds

seurat_obj <- readRDS(rds_path(cfg, "seurat_clustered"))

# Extract normalized data as data.frame (cells x markers)
mfi_norm <- t(as.matrix(GetAssayData(seurat_obj, assay = "MFI", layer = "data")))
mfi_df   <- as.data.frame(mfi_norm)
mfi_df$cell_id    <- rownames(mfi_df)
mfi_df$patient_id <- seurat_obj$patient_id
mfi_df$sample_id  <- seurat_obj$sample_id
mfi_df$roi_id     <- seurat_obj$roi_id

markers_seurat <- colnames(mfi_norm)

# ── 1. THRESHOLDS PER MARKER (config/gating_tree.yaml `thresholds`) ──────────
# gmm2:   per patient, two-component Gaussian mixture (fallbacks below).
# negpop: per ROI, negative population: mode of the KDE (fixed bandwidth) + k x MAD of
#         the values below the mode (decision 2 of 19/11).

find_gmm_threshold <- function(values, marker_name) {
  values <- values[is.finite(values)]
  # Mclust starts from a random subset of cells: a fixed seed per fit makes every threshold
  # reproducible and independent of the order of the fits (the global random state is restored).
  if (exists(".Random.seed", envir = globalenv())) {
    old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  }
  set.seed(THR$seed)
  tryCatch({
    fit <- mclust::Mclust(values, G = 2, verbose = FALSE)
    if (is.null(fit)) stop("GMM failed")

    means  <- fit$parameters$mean
    sds    <- sqrt(fit$parameters$variance$sigmasq)
    props  <- fit$parameters$pro

    ord    <- order(means)
    mu_neg <- means[ord[1]];  sd_neg <- sds[min(ord[1], length(sds))]
    mu_pos <- means[ord[2]];  sd_pos <- sds[min(ord[2], length(sds))]
    p_neg  <- props[ord[1]];  p_pos  <- props[ord[2]]

    x_seq  <- seq(mu_neg, mu_pos, length.out = 1000)
    d_neg  <- p_neg * dnorm(x_seq, mu_neg, sd_neg)
    d_pos  <- p_pos * dnorm(x_seq, mu_pos, sd_pos)
    thresh <- x_seq[which.min(abs(d_neg - d_pos))]

    if (thresh <= mu_neg || thresh >= mu_pos) {
      thresh <- (mu_neg + mu_pos) / 2
    }
    list(threshold = thresh, method = "GMM")
  }, error = function(e) {
    list(threshold = quantile(values, THR$on_fit_error), method = "p90")
  })
}

# Gating markers: logical name -> Seurat feature name (config/gating_tree.yaml)
gating_name_map <- unlist(GATING$markers)

# Every gating marker must be in the Seurat object: a missing one would silently
# empty every population gated on it.
missing_markers <- setdiff(gating_name_map, markers_seurat)
if (length(missing_markers) > 0) {
  stop("Gating markers not in the Seurat object: ", paste(missing_markers, collapse = ", "))
}
message(sprintf("Gating markers available: %d / %d", length(gating_name_map), length(gating_name_map)))

# Negative population: highest peak of a Gaussian KDE with a FIXED bandwidth (all cells of the
# ROI, no subsample: deterministic), + k x MAD of the values below it (MAD floor min_mad).
find_negpop_threshold <- function(values, np = THR$negpop) {
  values <- values[is.finite(values)]
  rng    <- quantile(values, unlist(np$range_quantiles), names = FALSE)
  de     <- density(values, bw = np$bandwidth, n = np$grid, from = rng[1], to = rng[2])
  mode   <- de$x[which.max(de$y)]
  low    <- values[values <= mode]
  mad    <- if (length(low) > 10) 1.4826 * median(mode - low) else NA
  list(threshold = mode + np$k_mad * max(mad, np$min_mad, na.rm = TRUE), method = "negpop")
}

if (!THR$method %in% c("gmm2", "negpop")) stop("thresholds$method must be gmm2 or negpop: ", THR$method)
# Cells sharing a threshold: patient (gmm2) or ROI (negpop)
thr_by     <- if (THR$method == "negpop") "sample_id" else "patient_id"
thr_group  <- mfi_df[[thr_by]]
groups     <- unique(thr_group)
group_patient <- mfi_df$patient_id[match(groups, thr_group)]

message(sprintf("Computing thresholds: %s per %s...", THR$method, thr_by))
thresholds <- list()
for (grp in groups) {
  thresholds[[grp]] <- list()
  cells_grp <- thr_group == grp
  for (logic_name in names(gating_name_map)) {
    seurat_name <- gating_name_map[[logic_name]]
    vals        <- mfi_df[[seurat_name]][cells_grp]
    if (THR$method == "negpop") {
      result <- find_negpop_threshold(vals)
    } else {
      result  <- find_gmm_threshold(vals, seurat_name)
      pct_pos <- mean(vals > result$threshold, na.rm = TRUE)
      if (pct_pos > THR$max_positive) {
        result$threshold <- quantile(vals, THR$fallback_quantile, na.rm = TRUE)
        result$method    <- "p85_fallback"
      }
    }
    result$threshold <- unname(result$threshold)
    thresholds[[grp]][[logic_name]] <- result
  }
}

thresholds_df <- do.call(rbind, lapply(groups, function(g) data.frame(
  group_col = thr_by, group = g, marker = names(thresholds[[g]]),
  threshold = vapply(thresholds[[g]], `[[`, 0, "threshold"),
  method    = vapply(thresholds[[g]], `[[`, "", "method"), stringsAsFactors = FALSE)))
write_tsv(thresholds_df, file.path(cfg$paths$tab, "06_gating_thresholds.tsv"))

# Report thresholds
message("\n  Marker       | ", paste(sprintf("%-10s", groups), collapse=" | "), " | method")
for (logic_name in names(gating_name_map)) {
  thresh_vals <- sapply(groups, function(p)
    sprintf("%.2f", thresholds[[p]][[logic_name]]$threshold))
  methods <- sapply(groups, function(p)
    thresholds[[p]][[logic_name]]$method)
  method_str <- ifelse(all(methods == "GMM"), "GMM", paste(unique(methods), collapse="/"))
  message(sprintf("  %-12s | %s | %s",
                  logic_name,
                  paste(sprintf("%-10s", thresh_vals), collapse=" | "),
                  method_str))
}

# ── 2. THRESHOLD VALIDATION PLOTS ────────────────────────────────────────────
plot_threshold <- function(logic_name) {
  seurat_name <- gating_name_map[[logic_name]]
  df_plot <- data.frame(value = mfi_df[[seurat_name]], patient_id = mfi_df$patient_id)

  thresh_df <- data.frame(
    patient_id = group_patient,
    threshold  = sapply(groups, function(p) thresholds[[p]][[logic_name]]$threshold)
  )

  ggplot(df_plot, aes(x = value, color = patient_id)) +
    geom_density(linewidth = 0.7, alpha = 0.8) +
    geom_vline(data = thresh_df,
               aes(xintercept = threshold, color = patient_id),
               linetype = "dashed", linewidth = 0.8) +
    scale_color_manual(values = cfg$colors$patient) +
    labs(title = sprintf("%s (%s)", logic_name, seurat_name),
         x = "arcsinh(MFI/cofactor)", y = "Density", color = "Patient") +
    theme_hgg() +
    theme(legend.position = "none", plot.title = element_text(size = 9))
}

thresh_plots <- lapply(names(gating_name_map), plot_threshold)
thresh_panel <- wrap_plots(thresh_plots, ncol = 4)
save_plot(cfg, thresh_panel,
          file.path(cfg$paths$fig, "qc", "06_gating_thresholds.pdf"),
          width = 16, height = 4 * ceiling(length(gating_name_map) / 4))

# ── 3. APPLY QC FLAGS ────────────────────────────────────────────────────────
flag_cols <- grep("^flag_", colnames(seurat_obj@meta.data), value = TRUE)
flag_mat  <- as.data.frame(seurat_obj@meta.data[, flag_cols, drop = FALSE])

# ── 4. GATING TREE ───────────────────────────────────────────────────────────
# Positivity per gating marker (thresholds of section 1); QC-flagged = NA.
compute_positivity <- function() {
  n   <- nrow(mfi_df)
  pos <- list()
  for (lname in names(gating_name_map)) {
    sname  <- gating_name_map[[lname]]
    vals   <- mfi_df[[sname]]
    result <- rep(NA, n)

    for (grp in groups) {
      idx    <- thr_group == grp
      result[idx] <- vals[idx] > thresholds[[grp]][[lname]]$threshold
    }

    # Mask QC-flagged marker/sample combinations
    flag_col <- sub("{canonical}", to_canonical_name(sname), GATING$flags$column, fixed = TRUE)
    if (flag_col %in% colnames(flag_mat)) {
      is_flagged         <- !is.na(flag_mat[[flag_col]]) & flag_mat[[flag_col]]
      result[is_flagged] <- NA
    }
    pos[[lname]] <- result
  }
  pos
}

message("Applying gating tree...")
positivity <- compute_positivity()
mfi_df$celltype_gating <- apply_gating_tree(GATING, positivity, nrow(mfi_df))

# ── 4b. T CELL FUNCTIONAL ANNOTATIONS (metadata, not exclusive types) ────────
# config/gating_tree.yaml `annotations`: HLA-DR+ = activated, Ki-67+ = proliferating.
# These overlay on differentiation states and are stored as separate columns.
# Same positivity as the tree: NA where the marker is QC-flagged (not measurable in that ROI).
message("Adding T cell functional annotations...")

for (ann in GATING$annotations) {
  is_target <- grepl(ann$labels_regex, mfi_df$celltype_gating)
  col       <- rep(NA, nrow(mfi_df))
  col[is_target] <- positivity[[ann$marker]][is_target]
  mfi_df[[ann$column]] <- col
}

is_any_T <- grepl(GATING$annotations[[1]]$labels_regex, mfi_df$celltype_gating)
n_T <- sum(is_any_T)
n_act <- sum(mfi_df$T_activated, na.rm = TRUE)
n_prol <- sum(mfi_df$T_proliferating, na.rm = TRUE)
message(sprintf("  T cells: %d total, %d activated (HLA-DR+), %d proliferating (Ki-67+)",
                n_T, n_act, n_prol))

# ── 4c. EXHAUSTION RULE: SENSITIVITY TABLE ───────────────────────────────────
# The tree calls a T cell exhausted when all the receptors of the exhausted node are positive
# (diagram, decision 0006; kept by the owner on 26/11 until the thresholds are validated).
# Same cells, % with all / >= 2 / >= 1 of them, per patient (NA = flagged = negative, as the tree).
gn <- gating_nodes(GATING)
RN <- GATING$roles$nodes   # population names from config/gating_tree.yaml (`roles`)
exh_sets <- list(T_CD8 = c(RN$cd8, RN$cd8_exhausted), T_CD4_FoxP3neg = c(RN$cd4_nonreg, RN$cd4_exhausted))
exh_tab <- do.call(rbind, lapply(names(exh_sets), function(pop) {
  ids  <- exh_sets[[pop]]
  rec  <- strsplit(gn$markers[gn$id == ids[2]], ",")[[1]]
  sel  <- mfi_df$celltype_gating %in% gating_labels_under(GATING, ids[1])
  k    <- Reduce(`+`, lapply(rec, function(m) !is.na(positivity[[m]][sel]) & positivity[[m]][sel]))
  pid  <- mfi_df$patient_id[sel]
  one  <- function(kk) data.frame(n_cells = length(kk), pct_all = 100 * mean(kk == length(rec)),
                                  pct_ge2 = 100 * mean(kk >= 2), pct_ge1 = 100 * mean(kk >= 1))
  out  <- rbind(do.call(rbind, lapply(split(k, pid), one)), all_patients = one(k))
  data.frame(population = pop, receptors = paste(rec, collapse = ","),
             patient_id = rownames(out), out, row.names = NULL)
}))
exh_tab[c("pct_all", "pct_ge2", "pct_ge1")] <- round(exh_tab[c("pct_all", "pct_ge2", "pct_ge1")], 1)
write_tsv(exh_tab, file.path(cfg$paths$tab, "06_exhaustion_sensitivity.tsv"))
message("  Exhausted (all receptors / >= 2 / >= 1), all patients:")
for (i in which(exh_tab$patient_id == "all_patients"))
  message(sprintf("    %s: %.1f / %.1f / %.1f %% of %d cells", exh_tab$population[i],
                  exh_tab$pct_all[i], exh_tab$pct_ge2[i], exh_tab$pct_ge1[i], exh_tab$n_cells[i]))

# ── 5. SUMMARY ────────────────────────────────────────────────────────────────
ct_table <- table(mfi_df$celltype_gating)
ct_df    <- as.data.frame(ct_table) %>%
  rename(celltype = Var1, n_cells = Freq) %>%
  mutate(pct = round(100 * n_cells / sum(n_cells), 1)) %>%
  arrange(desc(n_cells))

message("\n--- Gating results (all patients combined) ---")
print(ct_df)
write_tsv(ct_df, file.path(cfg$paths$tab, "06_gating_summary.tsv"))

# ── 6. COMPOSITION PER PATIENT ────────────────────────────────────────────────
CT_ORDER_GATING  <- names(GATING$labels)
CT_COLORS_GATING <- unlist(GATING$labels)

comp_gating <- mfi_df %>%
  mutate(celltype_gating = factor(celltype_gating, levels = CT_ORDER_GATING)) %>%
  group_by(patient_id, celltype_gating) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient_id) %>%
  mutate(fraction = n / sum(n)) %>%
  ungroup()

write_tsv(comp_gating, file.path(cfg$paths$tab, "06_composition_gating.tsv"))

# Add PFS group for plotting
comp_gating <- comp_gating %>%
  left_join(cfg$clinical[, c("patient_id", "pfs_group", "pfs_months")], by = "patient_id")

# Stacked bar per patient, ordered by PFS
p_comp <- ggplot(comp_gating,
                 aes(x = reorder(patient_id, -pfs_months),
                     y = fraction, fill = celltype_gating)) +
  geom_col(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = CT_COLORS_GATING, breaks = CT_ORDER_GATING, drop = FALSE) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Patient (ordered by PFS)", y = "Fraction of cells", fill = "Cell type",
       title = "TME composition per patient - rule-based gating") +
  theme_hgg() +
  guides(fill = guide_legend(ncol = 2)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(cfg, p_comp,
          file.path(cfg$paths$fig, "clustering", "06_composition_gating.pdf"),
          width = 14, height = 8)

# Heatmap patient x cell type
comp_wide <- comp_gating %>%
  select(patient_id, celltype_gating, fraction) %>%
  mutate(celltype_gating = as.character(celltype_gating)) %>%
  pivot_wider(names_from = celltype_gating, values_from = fraction, values_fill = 0) %>%
  tibble::column_to_rownames("patient_id")
comp_wide <- comp_wide[, intersect(CT_ORDER_GATING, colnames(comp_wide)), drop = FALSE]

# Annotation: PFS group
annot_row <- cfg$clinical[, c("patient_id", "pfs_group", "pfs_months")] %>%
  tibble::column_to_rownames("patient_id")
annot_row <- annot_row[rownames(comp_wide), , drop = FALSE]
annot_colors <- list(pfs_group = cfg$colors$pfs_group)

pheatmap(as.matrix(comp_wide),
         color = colorRampPalette(c("white", "#2166AC"))(100),
         display_numbers = TRUE, number_format = "%.2f",
         fontsize_row = 11, fontsize_col = 7,
         cluster_rows = TRUE, cluster_cols = FALSE,
         clustering_method = "ward.D2",
         annotation_row = annot_row,
         annotation_colors = annot_colors,
         main = "Patient x cell type fractions - gating",
         filename = file.path(cfg$paths$fig, "clustering", "06_composition_heatmap_gating.pdf"),
         width = 18, height = 7)

# ── 7. ADD GATING LABELS TO SEURAT ───────────────────────────────────────────
seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = setNames(mfi_df$celltype_gating, mfi_df$cell_id),
  col.name = "celltype_gating"
)

# Add T cell functional annotations
seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = setNames(mfi_df$T_activated, mfi_df$cell_id),
  col.name = "T_activated"
)
seurat_obj <- AddMetaData(
  seurat_obj,
  metadata = setNames(mfi_df$T_proliferating, mfi_df$cell_id),
  col.name = "T_proliferating"
)

# UMAP gating vs clusters
p_umap_gating <- DimPlot(
  seurat_obj, reduction = "umap", group.by = "celltype_gating",
  pt.size = cfg$params$point_size, label = FALSE
) +
  scale_color_manual(values = CT_COLORS_GATING, na.value = "grey80") +
  labs(title = "UMAP - cell type (rule-based gating)", color = "Cell type") +
  theme_hgg()

p_umap_cluster <- DimPlot(
  seurat_obj, reduction = "umap", group.by = "cluster",
  pt.size = cfg$params$point_size, label = TRUE, label.size = 3
) +
  labs(title = "UMAP - Louvain clusters", color = "Cluster") +
  theme_hgg()

save_plot(cfg, p_umap_gating + p_umap_cluster,
          file.path(cfg$paths$fig, "clustering", "06_umap_gating_vs_clustering.pdf"),
          width = 20, height = 7)

# ── 8. SAVE ──────────────────────────────────────────────────────────────────
saveRDS(seurat_obj, rds_path(cfg, "seurat_gated"))
saveRDS(mfi_df,     rds_path(cfg, "mfi_gated"))

# ── 9. GATING DEVIATIONS TABLE ──────────────────────────────────────────────
# Every difference from the reference diagram, generated from config/gating_tree.yaml
write_tsv(gating_deviations(GATING), file.path(cfg$paths$tab, "06_gating_deviations.tsv"))

message("\nStep 6 complete.")
