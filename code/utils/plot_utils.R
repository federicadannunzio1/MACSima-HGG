# =============================================================================
# plot_utils.R — Shared plotting helpers
# =============================================================================

library(ggplot2)
library(patchwork)

# Clean ggplot2 theme for all plots
theme_hgg <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "grey92", color = NA),
      plot.title        = element_text(size = base_size + 1, face = "bold"),
      legend.key.size   = unit(0.4, "cm"),
      legend.text       = element_text(size = base_size - 2)
    )
}

# Save a ggplot or patchwork object (resolution: cfg$params$dpi, config/pipeline.yaml)
save_plot <- function(cfg, plot, filename, width = 8, height = 6, dpi = cfg$params$dpi) {
  ggsave(filename, plot = plot, width = width, height = height,
         dpi = dpi, bg = "white")
  message("Saved: ", filename)
}

# Violin plot helper for QC metrics
qc_violin <- function(seurat_obj, feature, group_by = "sample_id",
                      y_lab = feature, fill_col = "steelblue") {
  df <- seurat_obj@meta.data
  df$feature_val <- df[[feature]]
  ggplot(df, aes(x = .data[[group_by]], y = feature_val)) +
    geom_violin(fill = fill_col, alpha = 0.7, color = NA) +
    geom_boxplot(width = 0.15, outlier.size = 0.3, fill = "white") +
    labs(x = NULL, y = y_lab) +
    theme_hgg() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
