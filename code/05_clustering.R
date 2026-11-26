# =============================================================================
# 05_clustering.R
# k-NN graph → Louvain clustering at multiple resolutions → clustree validation
# → working resolution → marker heatmap per cluster (read by hand to write 05b).
# Output: Seurat with cluster labels; clustering figures.
# =============================================================================

source(file.path(getwd(), "R/config.R"))
cfg <- load_config()
source(file.path(getwd(), "R/io.R"))
source(file.path(getwd(), "R/markers.R"))
source(file.path(getwd(), "code/utils/plot_utils.R"))

library(Seurat)
library(clustree)
library(ggplot2)
library(patchwork)
library(pheatmap)
library(RColorBrewer)

message("=== Step 5: Clustering + annotation ===")

seurat_obj <- readRDS(rds_path(cfg, "seurat_dimred"))
markers    <- rownames(seurat_obj)

# ── 1. k-NN graph ─────────────────────────────────────────────────────────────
message("Building k-NN graph on Harmony embedding...")
seurat_obj <- FindNeighbors(
  seurat_obj,
  reduction = "harmony",
  dims      = 1:cfg$params$n_pcs,
  verbose   = FALSE
)

# ── 2. Louvain at multiple resolutions ───────────────────────────────────────
# Metadata column of a resolution: 0.15 -> "louvain_res015"
res_col <- function(res) sprintf("louvain_res%s", gsub("\\.", "", sprintf("%.2f", res)))
# All resolutions in one call: with louvain_workers > 1 Seurat clusters them in parallel (future_lapply).
# Each resolution starts from the same seed, so the clusters are the same as one after the other.
# multicore forks the R process: on Windows and inside RStudio future runs them one after the other.
# future warns that the workers draw random numbers: Louvain uses its own seed (random.seed), so it is ignored here.
message("Running Louvain clustering...")
resolutions <- cfg$params$louvain_resolutions
old_plan <- future::plan(future::multicore, workers = cfg$params$louvain_workers)
old_opt  <- options(future.rng.onMisuse = "ignore", future.globals.maxSize = Inf)
seurat_obj <- FindClusters(
  seurat_obj,
  resolution   = resolutions,
  algorithm    = 1,
  random.seed  = cfg$params$louvain_seed,
  verbose      = FALSE
)
future::plan(old_plan); options(old_opt)
snn_cols <- paste0(DefaultAssay(seurat_obj), "_snn_res.", resolutions)   # columns written by FindClusters
for (i in seq_along(resolutions)) {
  # levels in numeric order (0, 1, 2, ..., as seurat_clusters): FindClusters writes these columns as 0, 1, 10, ...
  cl <- seurat_obj@meta.data[[snn_cols[i]]]
  seurat_obj@meta.data[[res_col(resolutions[i])]] <- factor(cl, levels = levels(cl)[order(as.numeric(levels(cl)))])
  message(sprintf("  res=%.2f -> %d clusters  [col: %s]", resolutions[i],
                  length(unique(seurat_obj@meta.data[[snn_cols[i]]])), res_col(resolutions[i])))
}
# Same column order as when the resolutions ran one by one (res 1, seurat_clusters, louvain 1, res 2, louvain 2, ...)
md_cols  <- colnames(seurat_obj@meta.data)
new_cols <- c(snn_cols[1], "seurat_clusters", res_col(resolutions[1]),
              as.vector(rbind(snn_cols[-1], res_col(resolutions[-1]))))
seurat_obj@meta.data <- seurat_obj@meta.data[, c(setdiff(md_cols, new_cols), new_cols)]

# ── 3. Clustree ──────────────────────────────────────────────────────────────
res_cols <- res_col(cfg$params$louvain_resolutions)
for (rc in res_cols) {
  seurat_obj@meta.data[[rc]] <- factor(seurat_obj@meta.data[[rc]])
}

p_clustree <- clustree(seurat_obj@meta.data, prefix = "louvain_res") +
  labs(title = "Clustree - stability across Louvain resolutions") +
  theme(plot.title = element_text(face = "bold"))

save_plot(cfg, p_clustree,
          file.path(cfg$paths$fig, "clustering", "05_clustree.pdf"),
          width = 10, height = 8)

# ── 4. Choose working resolution ─────────────────────────────────────────────
# working_resolution in config/pipeline.yaml (0.15: good balance for 8 patients, ~260k cells).
# Inspect clustree to decide; the 05b labels (config/manual_annotation.yaml) are written for it.
WORKING_RES    <- res_col(cfg$params$working_resolution)
seurat_obj$cluster <- seurat_obj@meta.data[[WORKING_RES]]
Idents(seurat_obj) <- "cluster"

n_clusters <- nlevels(seurat_obj$cluster)
message(sprintf("Working resolution: %.2f -> %d clusters", cfg$params$working_resolution, n_clusters))

# UMAP colored by cluster
p_umap_clust <- DimPlot(seurat_obj, reduction = "umap", group.by = "cluster",
                         label = TRUE, label.size = 4, pt.size = cfg$params$point_size) +
  labs(title = sprintf("UMAP - Louvain clusters (res=%.2f, n=%d)", cfg$params$working_resolution, n_clusters), color = "Cluster") +
  theme_hgg()

# All resolutions side by side
umap_res_plots <- lapply(res_cols, function(rc) {
  DimPlot(seurat_obj, reduction = "umap", group.by = rc,
          pt.size = cfg$params$point_size * 0.5, label = TRUE, label.size = 3) +
    labs(title = paste0("res=", sub("louvain_res0*", "0.", rc))) +
    theme_hgg() + NoLegend()
})
save_plot(cfg, wrap_plots(umap_res_plots, ncol = 3),
          file.path(cfg$paths$fig, "clustering", "05_umap_all_resolutions.pdf"),
          width = 18, height = 12)

# ── 5. Marker expression heatmap per cluster ──────────────────────────────────
avg_expr <- AverageExpression(seurat_obj, assay = "MFI", layer = "data",
                               group.by = "cluster", verbose = FALSE)$MFI

marker_var  <- apply(avg_expr, 1, var)
top_markers <- names(sort(marker_var, decreasing = TRUE))[1:min(50, nrow(avg_expr))]
top_markers <- top_markers[!grepl("DAPI", top_markers)]

pheatmap(avg_expr[top_markers, ],
         scale        = "row",
         clustering_method = "ward.D2",
         color        = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
         fontsize_row = 7,
         fontsize_col = 9,
         main         = "Avg normalized MFI per cluster (z-scored across clusters)",
         filename     = file.path(cfg$paths$fig, "clustering", "05_cluster_heatmap.pdf"),
         width = 12, height = 14)

# ── 6. Clusters on the UMAP ──────────────────────────────────────────────────
# Cell types are not assigned here: by hand in 05b (from the heatmap above) and by the gating tree in 06.
save_plot(cfg, p_umap_clust,
          file.path(cfg$paths$fig, "clustering", "05_umap_clusters.pdf"),
          width = 8, height = 7)

# ── 7. Save ──────────────────────────────────────────────────────────────────
saveRDS(seurat_obj, rds_path(cfg, "seurat_clustered"))
message("\nStep 5 complete. Saved: output/data/05_seurat_clustered.rds")
message("NOTE: Inspect 05_cluster_heatmap.pdf and update config/manual_annotation.yaml (step 05b) with manual labels.")
