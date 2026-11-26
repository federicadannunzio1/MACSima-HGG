# =============================================================================
# 04_dimred_harmony.R
# PCA → Harmony batch correction (by patient) → UMAP.
# Output: Seurat with "pca", "harmony", "umap" reductions.
# =============================================================================

source(file.path(getwd(), "R/config.R"))
cfg <- load_config()
source(file.path(getwd(), "R/io.R"))
source(file.path(getwd(), "R/markers.R"))
source(file.path(getwd(), "code/utils/plot_utils.R"))

library(Seurat)
library(harmony)
library(ggplot2)
library(patchwork)

message("=== Step 4: PCA + Harmony + UMAP ===")

seurat_obj <- readRDS(rds_path(cfg, "seurat_normalized"))
markers    <- rownames(seurat_obj)

# ── 1. PCA ───────────────────────────────────────────────────────────────────
message("Running PCA...")
seurat_obj <- RunPCA(
  seurat_obj,
  assay    = "MFI",
  features = markers,
  npcs     = cfg$params$n_pcs,
  reduction.name = "pca",
  verbose  = FALSE
)

p_elbow <- ElbowPlot(seurat_obj, ndims = cfg$params$n_pcs, reduction = "pca") +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red") +
  labs(title = "PCA elbow plot") +
  theme_hgg()

p_pca_patient <- DimPlot(seurat_obj, reduction = "pca", group.by = "patient_id",
                          pt.size = cfg$params$point_size) +
  scale_color_manual(values = cfg$colors$patient) +
  labs(title = "PCA — by patient (pre-Harmony)", color = "Patient") +
  theme_hgg()

# ── 2. Harmony batch correction ───────────────────────────────────────────────
message("Running Harmony (batch = patient_id)...")
seurat_obj <- RunHarmony(
  seurat_obj,
  group.by.vars  = cfg$params$harmony_group,
  reduction      = "pca",
  dims.use       = 1:cfg$params$n_pcs,
  reduction.save = "harmony",
  verbose        = TRUE,
  assay.use      = "MFI"
)

p_harmony_patient <- DimPlot(seurat_obj, reduction = "harmony", group.by = "patient_id",
                              dims = c(1, 2), pt.size = cfg$params$point_size) +
  scale_color_manual(values = cfg$colors$patient) +
  labs(title = "Harmony embedding — by patient", color = "Patient") +
  theme_hgg()

# ── 3. UMAP on Harmony embedding ─────────────────────────────────────────────
message("Running UMAP on Harmony embedding...")
seurat_obj <- RunUMAP(
  seurat_obj,
  reduction      = "harmony",
  dims           = 1:cfg$params$n_pcs,
  n.neighbors    = cfg$params$umap_neighbors,
  min.dist       = cfg$params$umap_mindist,
  reduction.name = "umap",
  verbose        = FALSE
)

# ── 4. UMAP plots ───────────────────────────────────────────────────────────
p_umap_patient <- DimPlot(seurat_obj, reduction = "umap", group.by = "patient_id",
                           pt.size = cfg$params$point_size) +
  scale_color_manual(values = cfg$colors$patient) +
  labs(title = "UMAP — by patient", color = "Patient") +
  theme_hgg()

p_umap_pfs <- DimPlot(seurat_obj, reduction = "umap", group.by = "pfs_group",
                       pt.size = cfg$params$point_size) +
  scale_color_manual(values = cfg$colors$pfs_group) +
  labs(title = "UMAP — by PFS group", color = "PFS group") +
  theme_hgg()

p_umap_sample <- DimPlot(seurat_obj, reduction = "umap", group.by = "sample_id",
                          pt.size = cfg$params$point_size) +
  labs(title = "UMAP — by ROI", color = "ROI") +
  theme_hgg() + NoLegend()

# ── 5. Feature plots ─────────────────────────────────────────────────────────
key_markers <- c("CD3", "CD45", "GFAP", "CD68", "CD56", "CD274", "FoxP3", "CD8a")
key_markers <- intersect(key_markers, markers)

feat_plots <- FeaturePlot(
  seurat_obj, features = key_markers, reduction = "umap",
  pt.size = cfg$params$point_size, ncol = 4, order = TRUE
) & theme_hgg() & theme(legend.position = "right")

# ── 6. Save plots ────────────────────────────────────────────────────────────
dimred_dir <- file.path(cfg$paths$fig, "dimred")

save_plot(cfg, p_elbow,           file.path(dimred_dir, "04_elbow.pdf"),             width = 6,  height = 4)
save_plot(cfg, p_pca_patient,     file.path(dimred_dir, "04_pca_pre_harmony.pdf"),   width = 8,  height = 6)
save_plot(cfg, p_harmony_patient, file.path(dimred_dir, "04_harmony_embedding.pdf"), width = 8,  height = 6)
save_plot(cfg, p_umap_patient + p_umap_pfs,
          file.path(dimred_dir, "04_umap_patient_pfs.pdf"), width = 16, height = 7)
save_plot(cfg, p_umap_sample,     file.path(dimred_dir, "04_umap_roi.pdf"),          width = 8,  height = 7)
save_plot(cfg, feat_plots,        file.path(dimred_dir, "04_umap_features.pdf"),     width = 16, height = 4 * ceiling(length(key_markers) / 4))

# ── 7. Save ──────────────────────────────────────────────────────────────────
saveRDS(seurat_obj, rds_path(cfg, "seurat_dimred"))
message("\nStep 4 complete. Saved: output/data/04_seurat_dimred.rds")
