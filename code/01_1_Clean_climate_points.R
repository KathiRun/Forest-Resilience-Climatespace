# ==============================================================================
# Clean climate points per functional biome before the PCA
#
# Description:
#   For each functional biome (grps90 = 1-12), points with implausible climate
#   values are removed by a set of threshold rules on single climate variables.
#   Rules are applied one after another; points with NA in a rule variable
#   are removed as well. The number of points removed by each rule is reported
#   and saved in a summary table. The cleaned files are the input of the PCA.
#
# Workflow:
#   1. Setup, cleaning rules and paths
#   2. Clean the points of each biome
#   3. Save the cleaning summary
#
# Inputs:
#   05_data_outputs/by_grps90/points_clim_grps90_<g>.csv   (one file per biome, from 00_2)
#
# Outputs:
#   05_data_outputs/by_grps90_cleaned/points_clim_grps90_<g>.csv   (same columns, cleaned rows)
#   04_table_outputs/Cleaning/cleaning_summary.csv   (rows removed per biome and rule)
#
# Required packages (install beforehand):
#   data.table, here
# ==============================================================================


# ---- 1. Setup ----------------------------------------------------------------

library(data.table)   # fast csv reading and writing
library(here)         # project-relative paths

# Parameters
groups_to_run <- 1:12   # biome IDs (grps90)

# Cleaning rules, applied in this order. A point is kept if `var op value` is TRUE.
cleaning_rules <- list(
  list(name = "Solar Radiation", var = "WorldClim2_SolarRadiation_AnnualMean", op = ">", value = 20),
  list(name = "Aridity Index",   var = "CHELSA_exBIO_AridityIndex",            op = "<", value = 200),
  list(name = "Diurnal Range",   var = "CHELSA_BIO_Mean_Diurnal_Range",        op = ">", value = 2)
)

# Paths
input_dir      <- here("05_data_outputs", "by_grps90")
output_dir     <- here("05_data_outputs", "by_grps90_cleaned")
output_tab_dir <- here("04_table_outputs", "Cleaning")

for (d in c(output_dir, output_tab_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}


# ---- 2. Clean the points of each biome ---------------------------------------

summary_list <- list()

for (g in groups_to_run) {

  message("Cleaning biome (grps90): ", g)

  group_file <- file.path(input_dir, paste0("points_clim_grps90_", g, ".csv"))
  if (!file.exists(group_file)) stop("Input file not found: ", group_file)

  df_group <- fread(group_file)
  n_initial <- nrow(df_group)
  message("Initial rows: ", n_initial)

  for (i in seq_along(cleaning_rules)) {
    f <- cleaning_rules[[i]]
    if (!f$var %in% names(df_group)) stop("Cleaning variable not found: ", f$var)

    n_before <- nrow(df_group)
    keep     <- match.fun(f$op)(df_group[[f$var]], f$value)
    df_group <- df_group[which(keep)]   # which() also drops NA
    n_after  <- nrow(df_group)

    removed <- n_before - n_after
    pct     <- if (n_before > 0) (removed / n_before) * 100 else 0
    message(sprintf("Step %d (%s): Removed %d rows (%.2f%%). Remaining: %d",
                    i, f$name, removed, pct, n_after))

    summary_list[[paste(g, i, sep = "_")]] <- data.table(
      Group       = g,
      Step        = i,
      Rule        = paste(f$var, f$op, f$value),
      N_before    = n_before,
      N_removed   = removed,
      Pct_removed = round(pct, 2),
      N_after     = n_after
    )
  }

  message(sprintf("Total: Removed %d of %d rows (%.2f%%)",
                  n_initial - nrow(df_group), n_initial,
                  if (n_initial > 0) (n_initial - nrow(df_group)) / n_initial * 100 else 0))

  fwrite(df_group, file.path(output_dir, paste0("points_clim_grps90_", g, ".csv")))

  # Free memory before the next biome
  rm(df_group)
  gc()
}


# ---- 3. Save the cleaning summary --------------------------------------------

cleaning_summary <- rbindlist(summary_list)
fwrite(cleaning_summary, file.path(output_tab_dir, "cleaning_summary.csv"))
