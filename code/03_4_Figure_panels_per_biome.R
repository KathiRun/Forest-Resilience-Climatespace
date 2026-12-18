# ==============================================================================
# Multi-panel figure per functional biome (Nature Communications style)
#
# Layout of each figure (2 x 2):
#   a (top-left):     AC1 (TAC)  ~ PC1
#   b (top-right):    Variance   ~ PC1
#   c (bottom-left):  Sensitivity ~ PC1
#   d (bottom-right): PCA biplot of the bioclimatic variables
#
# Key features:
#   - PC1 is oriented per biome so that higher PC1 = warmer (temperature-related
#     axis) or higher PC1 = more water available (water-related axis).
#     The axis type and the sign flip are derived from the PC1 loadings:
#       temperature variables: MAT, MINT
#       water variables:       MAP, Aridity (aridity index: higher = more humid)
#     The group with the larger sum of squared PC1 loadings defines the axis;
#     the sign of its strongest loading defines whether PC1 is flipped.
#   - x-axis label: "Bioclimatic gradient PC1, temperature-related ->" or
#                   "Bioclimatic gradient PC1, water-related ->"
#   - Each response plot shows overall p-value, significance stars and the
#     adjusted R2 of the selected (RAC-corrected) model.
#   - Font sizes are unchanged (7 pt).
#
# Run order: 1) PCA script, 2) the resilience-vs-PC1 script (it writes the
# subsampled data and the correlogram threshold distances used here), 3) this script.
#
# Inputs:
#   01_tidy_data/all_data_combined_subsampled_100perbin.csv
#   04_table_outputs/Correlogram_threshold_distances.csv
#   04_table_outputs/PCA/PCA_loadings.csv   (or 04_table_outputs/PCA_loadings.csv)
#   05_data_outputs/PCA/PCA_model_<g>_env2.rds
#
# Outputs:
#   03_plots/Figure_panels/Panel_<biome>.svg / .pdf
#   04_table_outputs/PC1_orientation_per_biome.csv
#   04_table_outputs/Panel_statistics.csv
#
# Required packages: here, tidyverse, patchwork, scales, spdep, ggrepel, svglite
# ==============================================================================


# ---- 1. Setup ----------------------------------------------------------------

library(here)
library(tidyverse)
library(patchwork)
library(scales)
library(spdep)
library(ggrepel)
library(flextable)   # supplementary loadings table (Word)
library(officer)     # table borders (installed together with flextable)

seed       <- 123
sig_level  <- 0.05
plot_font  <- "Helvetica"
text_size  <- 7           # pt, unchanged
n_biplot   <- 3000        # max. points drawn in each biplot

responses <- c("TAC", "Variance", "Sens")
y_labels  <- c(TAC = "AC1", Variance = "Variance", Sens = "Sensitivity")
digits_lookup <- list(Sens = 0, TAC = 2, Variance = 4)

temp_vars  <- c("MAT", "MINT")
water_vars <- c("MAP", "Aridity")

biome_lookup <- tibble(
  biome_num  = as.character(1:12),
  biome_name = c("Patagonian", "Boreal", "Indomalayan", "Warm Temperate",
                 "Mesoamerican-Andean", "Sahelian-Subequatorial", "East African",
                 "African Rainforest", "Cool Temperate", "Temperate-Mediterranean",
                 "Brazilian Tropical", "Amazon Rainforest")
)

biome_order <- c(
  "Boreal", "Cool Temperate", "Temperate-Mediterranean", "Warm Temperate",
  "East African", "Sahelian-Subequatorial", "Brazilian Tropical",
  "Mesoamerican-Andean", "Amazon Rainforest", "Indomalayan", "African Rainforest"
)

direction_labels <- list(
  TAC      = c("\u2191 Recovery faster",     "\u2193 Recovery slower"),
  Variance = c("\u2191 Variability lower",    "\u2193 Variability higher"),
  Sens     = c("\u2191 Compensation higher",  "\u2193 Compensation lower")
)


# ---- 2. Paths ----------------------------------------------------------------

path_subsample <- here("01_tidy_data", "all_data_combined_subsampled_100perbin.csv")
path_corr      <- here("04_table_outputs", "Correlogram_threshold_distances.csv")
path_loadings  <- here("04_table_outputs", "PCA", "PCA_loadings.csv")
                  
path_pca_dir   <- here("05_data_outputs", "PCA")

output_plot <- here("03_plots", "Figure_panels")
output_tabl <- here("04_table_outputs")
dir.create(output_plot, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(path_subsample), file.exists(path_corr), !is.na(path_loadings))


# ---- 3. Helper functions -----------------------------------------------------

get_stars <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  "ns"
}

format_p <- function(p) {
  if (p < 0.001) return("p < 0.001")
  paste0("p = ", signif(p, 2))
}

rev_power_trans <- function(power = 2) {
  trans_new(name = paste0("rev_power_", power),
            transform = function(x) -(x^power),
            inverse   = function(x) (-x)^(1 / power),
            domain    = c(0, Inf))
}

rev_sqrt_trans <- function() {
  trans_new(name = "rev_sqrt",
            transform = function(x) -sqrt(x),
            inverse   = function(x) (-x)^2,
            domain    = c(0, Inf))
}

y_trans_lookup <- list(
  Sens     = rev_power_trans(power = 2),
  TAC      = rev_sqrt_trans(),
  Variance = rev_sqrt_trans()
)

get_y_breaks <- function(y_values, n_breaks = 8, digits = NULL, trans = NULL) {
  rng <- range(y_values, na.rm = TRUE)
  if (!is.null(trans)) {
    trans_rng    <- trans$transform(rng)
    trans_breaks <- seq(trans_rng[1], trans_rng[2], length.out = n_breaks)
    breaks       <- trans$inverse(trans_breaks)
  } else {
    breaks <- scales::breaks_pretty(n = n_breaks)(rng)
    breaks <- breaks[breaks >= rng[1] & breaks <= rng[2]]
  }
  labels <- if (!is.null(digits)) round(breaks, digits) else round(breaks, 6)
  list(breaks = breaks, labels = labels)
}

# Palette after orientation: low -> high PC1
#   temperature axis: cold (blue) -> warm (red)
#   water axis:       dry (red)   -> wet (blue)
get_palette <- function(axis_type) {
  if (axis_type == "temperature") {
    c("#313695", "#4575B4", "#ABD9E9", "#FFFFBF", "#FDAE61", "#D73027", "#A50026")
  } else {
    c("#A50026", "#D73027", "#FDAE61", "#FFFFBF", "#ABD9E9", "#4575B4", "#313695")
  }
}

theme_nature <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = plot_font) +
    theme(
      axis.title        = element_text(size = base_size),
      axis.text         = element_text(size = base_size, color = "black"),
      axis.line         = element_line(linewidth = 0.4, color = "black"),
      axis.ticks        = element_line(linewidth = 0.3, color = "black"),
      axis.ticks.length = unit(1.5, "mm"),
      panel.grid        = element_blank(),
      panel.border      = element_blank(),
      panel.background  = element_rect(fill = "white", color = NA),
      plot.title        = element_text(size = base_size, face = "bold", hjust = 0),
      plot.subtitle     = element_text(size = base_size, color = "black"),
      plot.background   = element_rect(fill = "white", color = NA),
      plot.margin       = margin(1, 1, 1, 1, "mm"),
      legend.position   = "none"
    )
}

compute_rac <- function(mod, dat, dist) {
  coords <- cbind(dat$lon, dat$lat)
  autocov_dist(resid(mod), coords, nbs = dist, type = "inverse",
               zero.policy = TRUE, style = "W", longlat = TRUE)
}

predict_ci <- function(mod, newdata, level = 0.95) {
  pr    <- predict(mod, newdata = newdata, se.fit = TRUE)
  tcrit <- qt(1 - (1 - level) / 2, df = pr$df)
  newdata$fit <- pr$fit
  newdata$lwr <- pr$fit - tcrit * pr$se.fit
  newdata$upr <- pr$fit + tcrit * pr$se.fit
  newdata
}

nested_anova <- function(m_small, m_large) {
  a <- anova(m_small, m_large)
  list(F = a$F[2], df = a$Df[2], res_df = a$Res.Df[2], p = a$`Pr(>F)`[2])
}

# RAC-corrected null / linear / quadratic models; quadratic is selected only if
# it improves significantly on the linear model (nested F-test)
fit_selected <- function(df_biome, resp, threshold_distance) {
  mod_base     <- lm(reformulate("PC1_env2", response = resp), data = df_biome)
  df_biome$rac <- compute_rac(mod_base, df_biome, threshold_distance)
  mod_null   <- lm(reformulate("rac", response = resp), data = df_biome)
  mod_linear <- lm(reformulate(c("PC1_env2", "rac"), response = resp), data = df_biome)
  mod_quad   <- lm(reformulate(c("PC1_env2", "I(PC1_env2^2)", "rac"), response = resp),
                   data = df_biome)
  selected <- if (nested_anova(mod_linear, mod_quad)$p < sig_level) "quadratic" else "linear"
  mod      <- if (selected == "quadratic") mod_quad else mod_linear
  list(df_biome = df_biome, mod = mod, mod_null = mod_null, selected = selected)
}

# Vertex of an upward-opening parabola (NULL otherwise)
get_vertex <- function(mod, df_biome) {
  coefs <- coef(mod)
  if (!"I(PC1_env2^2)" %in% names(coefs) || coefs[["I(PC1_env2^2)"]] <= 0) return(NULL)
  x <- -coefs[["PC1_env2"]] / (2 * coefs[["I(PC1_env2^2)"]])
  y <- as.numeric(predict(mod, newdata = data.frame(
    PC1_env2 = x, rac = mean(df_biome$rac, na.rm = TRUE))))
  list(x = x, y = y)
}

ggsave_logged <- function(filename, plot, ...) {
  withCallingHandlers(
    ggsave(filename = filename, plot = plot, ...),
    warning = function(w) {
      message("WARNING while saving ", basename(filename), ": ", conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
}


# ---- 4. PC1 orientation per biome ---------------------------------------------

loadings_raw <- read.csv(path_loadings)
if ("Env_set" %in% names(loadings_raw)) {
  loadings_raw <- loadings_raw %>% filter(Env_set == "env2")
}

loadings_df <- loadings_raw %>%
  mutate(Group = as.character(Group)) %>%
  left_join(biome_lookup, by = c("Group" = "biome_num")) %>%
  filter(!is.na(biome_name), biome_name != "Patagonian")


axis_spec <- tribble(
  ~biome_name,                ~key_vars,       ~direction,  ~annotation,
  "Boreal",                   "SR, MDTR",      "increase",  "\u2190 water- and light-related \u2192",
  "Cool Temperate",           "SR, MDTR",      "increase",  "\u2190 water- and light-related \u2192",
  "Temperate-Mediterranean",  "MAP, Aridity",  "decrease",  "\u2190 water- and light-related \u2192",
  "Warm Temperate",           "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "East African",             "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "Sahelian-Subequatorial",   "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "Brazilian Tropical",       "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "Mesoamerican-Andean",      "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "Amazon Rainforest",        "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "Indomalayan",              "MAP, Aridity",  "decrease",  "\u2190 water-related",
  "African Rainforest",       "MAP, Aridity",  "decrease",  "\u2190 water-related"
)

# Summed PC1 loading of the given variables in one biome
sum_loading <- function(b, vars) {
  ld <- loadings_df[loadings_df$biome_name == b, ]
  stopifnot(all(vars %in% ld$Variable))
  sum(ld$PC1[ld$Variable %in% vars])
}

axis_info <- axis_spec %>%
  rowwise() %>%
  mutate(
    key_loading = sum_loading(biome_name, trimws(strsplit(key_vars, ",")[[1]])),
    # flip so that the key variables increase / decrease with PC1 as specified
    flip        = if (direction == "increase") key_loading < 0 else key_loading > 0,
    axis_label  = if (annotation == "") "Bioclimatic gradient PC1" else
      paste0("Bioclimatic gradient PC1, ", annotation)
  ) %>%
  ungroup()

print(axis_info)   # check: axis type and flip per biome
write.csv(axis_info, file.path(output_tabl, "PC1_orientation_per_biome.csv"),
          row.names = FALSE)


# ---- 5. Data -----------------------------------------------------------------

correlog_results <- read.csv(path_corr)
threshold_for <- function(b) correlog_results$threshold_distance[correlog_results$biome == b]

# Subsample used in the main analysis, with PC1 re-oriented
df_sub <- read.csv(path_subsample) %>%
  left_join(axis_info %>% select(biome_name, flip), by = "biome_name") %>%
  mutate(PC1_env2 = if_else(flip, -PC1_env2, PC1_env2)) %>%
  select(-flip)

biomes <- biome_order[biome_order %in% unique(df_sub$biome_name)]


# Response curve; annotation: p-value, stars and adjusted R2 of the selected model
make_plot <- function(df_biome, mod, resp, x_label, palette, annotations,
                      vertex = NULL, text_size = 7) {
  
  y_trans <- y_trans_lookup[[resp]]
  pc1_min <- min(df_biome$PC1_env2, na.rm = TRUE)
  pc1_max <- max(df_biome$PC1_env2, na.rm = TRUE)
  y_scale <- get_y_breaks(df_biome[[resp]], digits = digits_lookup[[resp]], trans = y_trans)
  y_min   <- min(df_biome[[resp]], na.rm = TRUE)
  y_max   <- max(df_biome[[resp]], na.rm = TRUE)
  zero_point <- (0 - pc1_min) / (pc1_max - pc1_min)
  
  pred_df <- predict_ci(mod, data.frame(
    PC1_env2 = seq(pc1_min, pc1_max, length.out = 1000),
    rac      = mean(df_biome$rac, na.rm = TRUE)
  ))
  
  p <- ggplot(df_biome, aes(x = PC1_env2, y = .data[[resp]], color = PC1_env2)) +
    geom_point(size = 1, alpha = 0.8, shape = 19) +
    geom_vline(xintercept = 0, color = "grey40", linewidth = 0.5, linetype = "dashed") +
    scale_color_gradientn(
      colors = palette, limits = c(pc1_min, pc1_max),
      values = c(0, zero_point / 2, zero_point, (zero_point + 1) / 2, 1)
    ) +
    labs(x = x_label, y = y_labels[[resp]]) +
    scale_x_continuous(limits = c(pc1_min, pc1_max), oob = scales::censor,
                       expand = expansion(mult = 0.05)) +
    scale_y_continuous(trans = y_trans, breaks = y_scale$breaks, labels = y_scale$labels,
                       expand = expansion(mult = 0.05)) +
    coord_cartesian(clip = "off") +
    geom_ribbon(data = pred_df, aes(x = PC1_env2, ymin = lwr, ymax = upr),
                fill = "grey60", alpha = 0.3, inherit.aes = FALSE) +
    geom_line(data = pred_df, aes(x = PC1_env2, y = fit),
              color = "black", linewidth = 0.8, inherit.aes = FALSE) +
    theme_nature(base_size = text_size)
  
  if (!is.null(vertex)) {
    seg_length <- (y_max - y_min) * 0.1
    p <- p +
      geom_segment(
        data = data.frame(x = vertex$x, ystart = vertex$y - seg_length,
                          yend = vertex$y + seg_length),
        aes(x = x, xend = x, y = ystart, yend = yend),
        color = "grey20", linewidth = 0.5, linetype = "dotted", inherit.aes = FALSE
      ) +
      geom_point(data = data.frame(x = vertex$x, y = vertex$y), aes(x = x, y = y),
                 shape = 24, size = 3, fill = "black", color = "black",
                 inherit.aes = FALSE)
  }
  
  txt_size <- text_size / ggplot2::.pt
  p +
    annotate("text", x = pc1_min, y = y_min, label = annotations$stat_text,
             hjust = -0.1, vjust = 1, size = txt_size, family = plot_font) +
    annotate("text", x = pc1_min, y = y_min, label = annotations$upper,
             hjust = -0.1, vjust = 6.5, size = txt_size, family = plot_font) +
    annotate("text", x = pc1_min, y = y_max, label = annotations$lower,
             hjust = -0.1, vjust = -1.0, size = txt_size, family = plot_font)
}

# PCA biplot from the saved PCA model, with PC1 re-oriented like the response plots
make_biplot <- function(b_num, flip, text_size = 7) {
  
  pca  <- readRDS(file.path(path_pca_dir, paste0("PCA_model_", b_num, "_env2.rds")))
  sgn  <- if (flip) -1 else 1
  
  scores <- data.frame(PC1 = pca$x[, 1] * sgn, PC2 = pca$x[, 2])
  load   <- data.frame(var = rownames(pca$rotation),
                       PC1 = pca$rotation[, 1] * sgn,
                       PC2 = pca$rotation[, 2])
  
  # Scale loading arrows to the score cloud
  k <- 0.8 * min(max(abs(scores$PC1)) / max(abs(load$PC1)),
                 max(abs(scores$PC2)) / max(abs(load$PC2)))
  load$x <- load$PC1 * k
  load$y <- load$PC2 * k
  
  lim_x <- max(abs(scores$PC1))
  lim_y <- max(abs(scores$PC2))
  
  if (nrow(scores) > n_biplot) {
    set.seed(seed)
    scores <- scores[sample(nrow(scores), n_biplot), ]
  }
  
  var_expl <- pca$sdev^2 / sum(pca$sdev^2) * 100
  
  ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_point(data = scores, aes(x = PC1, y = PC2),
               colour = "grey80", alpha = 0.3, size = 0.8) +
    geom_segment(data = load, aes(x = 0, y = 0, xend = x, yend = y),
                 colour = "#377EB8", linewidth = 0.4,
                 arrow = arrow(length = unit(1.5, "mm"))) +
    geom_text_repel(data = load, aes(x = x, y = y, label = var),
                    colour = "black", size = text_size / ggplot2::.pt,
                    family = plot_font, segment.size = 0.2,
                    min.segment.length = 0.1, max.overlaps = Inf) +
    scale_x_continuous(limits = c(-lim_x, lim_x) * 1.05, expand = expansion(mult = 0)) +
    scale_y_continuous(limits = c(-lim_y, lim_y) * 1.05, expand = expansion(mult = 0)) +
    labs(x = sprintf("PC1 (%.1f%%)", var_expl[1]),
         y = sprintf("PC2 (%.1f%%)", var_expl[2])) +
    theme_nature(base_size = text_size)
}


# ---- 7. Build one panel figure per biome --------------------------------------

stats_rows <- list()

for (b in biomes) {
  message("Building panel for biome: ", b)
  
  info      <- axis_info %>% filter(biome_name == b)
  b_num     <- biome_lookup$biome_num[biome_lookup$biome_name == b]
  df_biome0 <- df_sub %>% filter(biome_name == b)
  palette   <- get_palette()
  x_label   <- info$axis_label
  
  plots <- list()
  
  for (resp in responses) {
    fit       <- fit_selected(df_biome0, resp, threshold_for(b))
    a_overall <- nested_anova(fit$mod_null, fit$mod)
    adj_r2    <- summary(fit$mod)$adj.r.squared
    
    stat_text <- paste0(format_p(a_overall$p), " ", get_stars(a_overall$p),
                        ", adj. R\u00B2 = ", sprintf("%.2f", adj_r2))
    
    vertex <- if (fit$selected == "quadratic") get_vertex(fit$mod, fit$df_biome) else NULL
    
    plots[[resp]] <- make_plot(
      fit$df_biome, fit$mod, resp,
      x_label = x_label, palette = palette, vertex = vertex, text_size = text_size,
      annotations = list(stat_text = stat_text,
                         upper = direction_labels[[resp]][1],
                         lower = direction_labels[[resp]][2])
    )
    
    stats_rows[[paste(b, resp)]] <- data.frame(
      biome = b, response = resp, key_vars = info$key_vars, direction = info$direction, flipped = info$flip,
      selected_model = fit$selected, F_overall = a_overall$F,
      df_num = a_overall$df, df_denom = a_overall$res_df,
      p_overall = a_overall$p, adj_R2 = adj_r2
    )
  }
  
  p_bip <- make_biplot(b_num, info$flip, text_size = text_size)
  
  panel <- wrap_plots(plots$TAC, plots$Variance, plots$Sens, p_bip, ncol = 2, nrow = 2) +
    plot_annotation(
      title      = b,
      tag_levels = "a",
      theme = theme(
        plot.title = element_text(size = text_size, face = "bold", family = plot_font),
        plot.tag   = element_text(size = text_size, face = "bold", family = plot_font)
      )
    )
  
  fname <- paste0("Panel_", gsub("[^A-Za-z0-9]", "_", b))
  # Nature Communications: 180 mm = full page width
  ggsave_logged(file.path(output_plot, paste0(fname, ".svg")), panel,
                width = 180, height = 135, units = "mm")
  ggsave_logged(file.path(output_plot, paste0(fname, ".pdf")), panel,
                width = 180, height = 135, units = "mm", device = cairo_pdf)
}

write.csv(bind_rows(stats_rows), file.path(output_tabl, "Panel_statistics.csv"),
          row.names = FALSE)


# ---- 8. Supplementary table: PCA loadings per biome ---------------------------
# Columns: Biome | Variable | PC1 | PC2 | PC1 axis. PC1 loadings carry the same sign
# flip as the figure panels (higher PC1 = drier / hotter / more solar radiation), so
# table and biplots agree; PC2 is unchanged. The last column repeats the annotation
# from `axis_spec`. Biomes follow `biome_order`; variables keep the PCA input order.

table_show_annotation <- FALSE   # FALSE = table without the "PC1 axis" column

var_order <- c("MAT", "SR", "MAP", "GSL", "Aridity", "MDTR", "PS", "MINT")

loadings_table <- loadings_df %>%
  left_join(axis_info %>% select(biome_name, flip, annotation), by = "biome_name") %>%
  mutate(PC1 = if_else(flip, -PC1, PC1),          # same orientation as the figures
         biome_name = factor(biome_name, levels = biome_order),
         Variable   = factor(Variable, levels = var_order)) %>%
  filter(!is.na(biome_name)) %>%
  arrange(biome_name, Variable) %>%
  transmute(
    Biome       = as.character(biome_name),
    Variable    = as.character(Variable),
    PC1         = sprintf("%.2f", PC1),
    PC2         = sprintf("%.2f", PC2),
    `PC1 axis`  = annotation
  )
if (!table_show_annotation) loadings_table <- select(loadings_table, -`PC1 axis`)

# Rows of each biome: merged Biome / annotation cells, thicker line between biomes
biome_rows <- split(seq_len(nrow(loadings_table)),
                    factor(loadings_table$Biome, levels = unique(loadings_table$Biome)))
group_ends <- head(vapply(biome_rows, max, numeric(1)), -1)

ft_loadings <- flextable(loadings_table)
for (idx in biome_rows) {
  ft_loadings <- merge_at(ft_loadings, i = idx, j = "Biome")
  if (table_show_annotation) ft_loadings <- merge_at(ft_loadings, i = idx, j = "PC1 axis")
}

ft_loadings <- ft_loadings %>%
  theme_box() %>%
  font(fontname = plot_font, part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  align(align = "center", part = "all") %>%
  align(j = "Biome", align = "left", part = "body") %>%
  valign(j = "Biome", valign = "center", part = "body") %>%
  bold(part = "header") %>%
  hline(i = group_ends, border = officer::fp_border(color = "black", width = 2),
        part = "body") %>%
  autofit()

save_as_docx(ft_loadings,
             path = file.path(output_tabl, "Supplementary_Table_PCA_Loadings.docx"))
