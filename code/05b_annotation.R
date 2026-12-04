# =============================================================================
# 05b_annotation.R
# Manual cell type annotation from heatmap + corrected feature plots.
# Based on 05_cluster_heatmap.pdf (avg normalized MFI, z-scored across 20 clusters)
# NOTE: Step 06 (gating) is independent — reads from 05, not 05b.
#       This step is for visualization and biological interpretation of clusters.
# =============================================================================

source(file.path(getwd(), "R/config.R"))
cfg <- load_config()
source(file.path(getwd(), "R/io.R"))
source(file.path(getwd(), "R/markers.R"))
source(file.path(getwd(), "code/utils/plot_utils.R"))

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(pheatmap)
library(RColorBrewer)
library(readr)

message("=== Step 5b: Manual annotation (20 clusters) ===")

seurat_obj <- readRDS(rds_path(cfg, "seurat_clustered"))
markers    <- rownames(seurat_obj)

# ── 1. Manual annotation from heatmap ────────────────────────────────────────
# Cluster -> label, label order and colours: config/manual_annotation.yaml (with the markers behind
# each label). The labels were written for the owner's clustering (20 clusters); warn if this one differs.
MANUAL_ANNOT   <- cfg$manual_annotation$clusters
CT_LEVELS      <- names(cfg$manual_annotation$labels)
CELLTYPE_COLORS_MANUAL <- cfg$manual_annotation$labels
cl_data <- unique(as.character(seurat_obj$cluster)); cl_data <- cl_data[order(suppressWarnings(as.numeric(cl_data)))]
if (!setequal(cl_data, names(MANUAL_ANNOT)))
  warning("config/manual_annotation.yaml is for clusters ", paste(names(MANUAL_ANNOT), collapse = ","),
          "; the data has ", paste(cl_data, collapse = ","), ": labels may not match the clusters", immediate. = TRUE)

# Assign to Seurat object
celltype_vec <- MANUAL_ANNOT[as.character(seurat_obj$cluster)]
names(celltype_vec) <- colnames(seurat_obj)
seurat_obj <- AddMetaData(seurat_obj, metadata = celltype_vec, col.name = "celltype")

# Ordered levels for consistent plotting (config/manual_annotation.yaml, labels)
seurat_obj$celltype <- factor(seurat_obj$celltype, levels = CT_LEVELS)

message("\n--- Manual annotation ---")
ct_counts <- table(seurat_obj$celltype)
for (ct in names(ct_counts)) {
  pct <- round(100 * ct_counts[[ct]] / sum(ct_counts), 1)
  message(sprintf("  %-20s : %6d cells (%4.1f%%)", ct, ct_counts[[ct]], pct))
}

# ── 2. UMAP plots with manual annotation ─────────────────────────────────────
p_umap_ct <- DimPlot(seurat_obj, reduction = "umap", group.by = "celltype",
                     label = TRUE, label.size = 3.5, pt.size = cfg$params$point_size,
                     repel = TRUE) +
  scale_color_manual(values = CELLTYPE_COLORS_MANUAL) +
  labs(title = "UMAP — Cell type (manual annotation)", color = "Cell type") +
  theme_hgg()

p_umap_patient <- DimPlot(seurat_obj, reduction = "umap", group.by = "patient_id",
                           pt.size = cfg$params$point_size) +
  scale_color_manual(values = cfg$colors$patient) +
  labs(title = "UMAP — Patient", color = "Patient") +
  theme_hgg()

save_plot(cfg, p_umap_ct + p_umap_patient,
          file.path(cfg$paths$fig, "clustering", "05b_umap_annotated.pdf"),
          width = 16, height = 7)

# ── 3. Patient composition per cluster (key diagnostic plot) ─────────────────
# Who contributes to each cluster? Reveals patient-specific vs shared clusters.
comp_patient_cluster <- seurat_obj@meta.data %>%
  group_by(cluster, patient_id) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(cluster) %>%
  mutate(frac = n / sum(n),
         celltype = MANUAL_ANNOT[as.character(cluster)]) %>%
  ungroup() %>%
  mutate(celltype = factor(celltype, levels = CT_LEVELS))

p_patient_per_cluster <- ggplot(comp_patient_cluster,
                                aes(x = reorder(paste0(cluster, "\n", celltype), as.numeric(cluster)),
                                    y = frac, fill = patient_id)) +
  geom_col(color = "white", linewidth = 0.2) +
  scale_fill_manual(values = cfg$colors$patient) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Cluster (cell type)", y = "Fraction", fill = "Patient",
       title = "Patient composition per cluster — which patient drives each cluster?") +
  theme_hgg() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

save_plot(cfg, p_patient_per_cluster,
          file.path(cfg$paths$fig, "clustering", "05b_patient_per_cluster.pdf"),
          width = 12, height = 6)

# ── 4. Compositional analysis with correct annotation ─────────────────────────
comp_df <- seurat_obj@meta.data %>%
  group_by(patient_id, celltype) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient_id) %>%
  mutate(fraction = n / sum(n)) %>%
  ungroup()

p_comp <- ggplot(comp_df, aes(x = patient_id, y = fraction, fill = celltype)) +
  geom_col(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = CELLTYPE_COLORS_MANUAL) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Patient", y = "Fraction of cells", fill = "Cell type",
       title = "TME composition per patient (blind to outcome)") +
  theme_hgg()

save_plot(cfg, p_comp,
          file.path(cfg$paths$fig, "clustering", "05b_composition_annotated.pdf"),
          width = 10, height = 6)

# Heatmap: patient × cell type fraction
comp_wide <- comp_df %>%
  select(patient_id, celltype, fraction) %>%
  mutate(celltype = as.character(celltype)) %>%
  pivot_wider(names_from = celltype, values_from = fraction, values_fill = 0) %>%
  tibble::column_to_rownames("patient_id")

# Reorder columns
comp_wide <- comp_wide[, intersect(CT_LEVELS, colnames(comp_wide)), drop = FALSE]

pheatmap(as.matrix(comp_wide),
         color            = colorRampPalette(c("white", "#2166AC"))(100),
         display_numbers  = TRUE,
         number_format    = "%.2f",
         fontsize_row     = 11, fontsize_col = 9,
         cluster_rows     = TRUE,
         cluster_cols     = FALSE,
         clustering_method = "ward.D2",
         main   = "TME composition — patient x cell type fractions (blind to outcome)",
         filename = file.path(cfg$paths$fig, "clustering", "05b_composition_heatmap.pdf"),
         width = 12, height = 5)

write_tsv(comp_df, file.path(cfg$paths$tab, "05b_composition_annotated.tsv"))

# ── 5. Feature plots — corrected with proper scaling ─────────────────────────
# Fix: use the arcsinh-normalized values from the "data" layer explicitly
# Use min.cutoff/max.cutoff to clip extremes and improve color dynamic range

key_markers_seurat <- intersect(to_seurat_name(cfg$figure_markers$umap_05b), markers)  # config/plot.yaml

feat_plots <- FeaturePlot(
  seurat_obj,
  features   = key_markers_seurat,
  reduction  = "umap",
  pt.size    = cfg$params$point_size,
  ncol       = 5,
  order      = TRUE,
  min.cutoff = "q5",    # clip bottom 5% → improves color dynamic range
  max.cutoff = "q95"    # clip top 5%
) &
  scale_color_gradientn(colours = c("grey90", "#4292C6", "#08306B")) &
  theme_hgg() &
  theme(legend.position = "right", plot.title = element_text(size = 9))

save_plot(cfg, feat_plots,
          file.path(cfg$paths$fig, "dimred", "05b_umap_features_corrected.pdf"),
          width = 18, height = 3.5 * ceiling(length(key_markers_seurat) / 5))

# ── 6. Heatmap with manual annotation labels ──────────────────────────────────
avg_expr <- AverageExpression(seurat_obj, assay = "MFI", layer = "data",
                               group.by = "celltype", verbose = FALSE)$MFI

marker_var  <- apply(avg_expr, 1, var)
top_markers <- names(sort(marker_var, decreasing = TRUE))[1:min(45, nrow(avg_expr))]
top_markers <- top_markers[!grepl("DAPI", top_markers)]

pheatmap(avg_expr[top_markers, ],
         scale             = "row",
         clustering_method = "ward.D2",
         color             = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
         fontsize_row      = 8,
         fontsize_col      = 9,
         main              = "Avg normalized MFI per cell type (z-scored)",
         filename          = file.path(cfg$paths$fig, "clustering", "05b_celltype_heatmap.pdf"),
         width = 10, height = 11)

# ── 7. Save annotated Seurat object ──────────────────────────────────────────
saveRDS(seurat_obj, rds_path(cfg, "seurat_annotated"))
message("\nStep 5b complete. Saved: output/data/05b_seurat_annotated.rds")
