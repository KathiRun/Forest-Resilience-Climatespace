# ==============================================================================
# Redraw the PCA biplots from the saved PCA models (publication version)
#
# Description:
#   Redraws the biplot of each functional biome (grps90 = 1-12) from the PCA
#   models saved by 01_2_Climate_space_PCA.R. Only the saved prcomp objects are
#   read (scores, loadings, sdev), not the climate point files, so the script
#   runs in seconds per biome and does not need to rerun the PCA.
#   Compared with the quick biplots of 01_2, the plots use the biome name as
#   title, show the variance explained on the axes, use the same symmetric
#   limits on both axes, can drop known outliers (display only) and are saved
#   as png and svg.
#
# Workflow:
#   1. Setup, biome names and plotting theme
#   2. Paths and parameters
#   3. Redraw the biplot of each biome
#
# Inputs:
#   05_data_outputs/PCA/PCA_model_<g>_<env_set>.rds   (from 01_2; missing files are skipped)
#
# Outputs:
#   03_plots/PCA/PCA_biplot_redo_<g>_<env_set>.png
#   03_plots/PCA/PCA_biplot_redo_<g>_<env_set>.svg
#
# Required packages (install beforehand):
#   ggplot2, ggrepel, svglite, here
# ==============================================================================


# ---- 1. Setup ----------------------------------------------------------------

library(ggplot2)   # plotting
library(ggrepel)   # non-overlapping loading labels
library(here)      # project-relative paths

plot_font <- "Helvetica"

# Biome name lookup (grps90 -> biome name)
biome_names <- c(
  "1"  = "Patagonian",
  "2"  = "Boreal",
  "3"  = "Indomalayan",
  "4"  = "Warm Temperate",
  "5"  = "Mesoamerican-Andean",
  "6"  = "Sahelian-Subequatorial",
  "7"  = "East African",
  "8"  = "African Rainforest",
  "9"  = "Cool Temperate",
  "10" = "Temperate-Mediterranean",
  "11" = "Brazilian Tropical",
  "12" = "Amazon Rainforest"
)

# Plotting theme (text sizes in pt)
theme_nature <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = plot_font) +
    theme(
      axis.title        = element_text(size = 7),
      axis.text         = element_text(size = 7, color = "black"),
      axis.line         = element_line(linewidth = 0.4, color = "black"),
      axis.ticks        = element_line(linewidth = 0.3, color = "black"),
      axis.ticks.length = unit(1.5, "mm"),
      panel.grid        = element_blank(),
      panel.border      = element_blank(),
      panel.background  = element_rect(fill = "white", color = NA),
      plot.title        = element_text(size = 7, face = "bold", hjust = 0),
      plot.subtitle     = element_text(size = 7, color = "black"),
      plot.background   = element_rect(fill = "white", color = NA),
      plot.margin       = margin(1, 1, 1, 0, "mm"),
      legend.position   = "none"
    )
}


# ---- 2. Paths and parameters -------------------------------------------------

# Parameters
groups_to_run   <- 1:12     # biome IDs (grps90)
env_sets_to_run <- "env2"   # variable sets, as named in 01_2_Climate_space_PCA.R

# Maximum number of points drawn per biplot (rendering time and svg file size
# scale with the number of points; axis limits and arrow scaling still use all points)
max_points_plotted <- 200000
seed               <- 354

# Biome-specific outlier filters, applied to the scores before plotting
# (display only, the saved PCA models and scores are not changed).
# Biome 2 (Boreal) has one point whose PC1 is far off the rest of the cloud.
outlier_filters <- list(
  "2" = function(scores) scores[scores$PC1 >= -10, ]
)

# Paths
input_dir_PCA   <- here("05_data_outputs", "PCA")
output_plot_PCA <- here("03_plots", "PCA")

dir.create(output_plot_PCA, recursive = TRUE, showWarnings = FALSE)


# ---- 3. Redraw the biplot of each biome --------------------------------------

for (g in groups_to_run) {
  for (env_name in env_sets_to_run) {

    rds_path <- file.path(input_dir_PCA, paste0("PCA_model_", g, "_", env_name, ".rds"))
    if (!file.exists(rds_path)) {
      message("Skipping biome ", g, " (", env_name, "): PCA model not found (", rds_path, ")")
      next
    }

    message("Redrawing biplot for biome (grps90): ", g, " (", env_name, ")")

    pca_model <- readRDS(rds_path)

    # Variable names are already the short display names (set in 01_2)
    scores   <- as.data.frame(pca_model$x[, c("PC1", "PC2")])
    loadings <- as.data.frame(pca_model$rotation[, c("PC1", "PC2")])
    loadings$Variable <- rownames(pca_model$rotation)

    # Drop known outliers first, so that axis limits and arrow scaling are
    # based on the remaining points
    outlier_filter <- outlier_filters[[as.character(g)]]
    if (!is.null(outlier_filter)) {
      n_before <- nrow(scores)
      scores   <- outlier_filter(scores)
      message("  Outlier filter removed ", n_before - nrow(scores), " point(s) from the plot")
    }

    # Subsample the points to draw (plotting only)
    plot_scores <- scores
    if (nrow(plot_scores) > max_points_plotted) {
      set.seed(seed)
      plot_scores <- plot_scores[sample(nrow(plot_scores), max_points_plotted), ]
    }

    var_explained <- pca_model$sdev^2 / sum(pca_model$sdev^2) * 100

    # Scale the loading arrows to 80% of the spread of the point cloud
    arrow_scale <- 0.8 * min(
      max(abs(scores$PC1)) / max(abs(loadings$PC1)),
      max(abs(scores$PC2)) / max(abs(loadings$PC2))
    )
    loadings$PC1_plot <- loadings$PC1 * arrow_scale
    loadings$PC2_plot <- loadings$PC2 * arrow_scale

    # Same symmetric limits on both axes, so that coord_fixed() keeps distances true
    axis_max <- max(abs(c(scores$PC1, scores$PC2, loadings$PC1_plot, loadings$PC2_plot)))

    p <- ggplot() +
      geom_point(data = plot_scores, aes(x = PC1, y = PC2),
                 colour = "grey80", alpha = 0.3, size = 0.8) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
      geom_segment(data = loadings,
                   aes(x = 0, y = 0, xend = PC1_plot, yend = PC2_plot),
                   colour = "#377EB8",
                   arrow  = arrow(length = unit(1.5, "mm"))) +
      geom_text_repel(data = loadings,
                      aes(x = PC1_plot, y = PC2_plot, label = Variable),
                      colour = "black", size = 2.5, family = plot_font) +
      scale_x_continuous(limits = c(-axis_max, axis_max),
                         expand = expansion(mult = 0, add = 0)) +
      scale_y_continuous(limits = c(-axis_max, axis_max),
                         expand = expansion(mult = 0, add = 0)) +
      coord_fixed() +
      labs(x     = sprintf("PC1 (%.1f%%)", var_explained[1]),
           y     = sprintf("PC2 (%.1f%%)", var_explained[2]),
           title = biome_names[[as.character(g)]]) +
      theme_nature()

    out_base <- file.path(output_plot_PCA, paste0("PCA_biplot_redo_", g, "_", env_name))
    ggsave(paste0(out_base, ".png"), p, width = 88, height = 68, units = "mm", dpi = 900)
    ggsave(paste0(out_base, ".svg"), p, width = 88, height = 68, units = "mm")

    rm(pca_model, scores, plot_scores, loadings, p)
  }
}
