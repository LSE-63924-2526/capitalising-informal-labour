# =============================================================================
# build_outcome.R
#
# Builds the outcome variable: predicted structural income per RENABAP
# settlement and year, for 2013, 2018 and 2022.
#
# Run from the repository root.
#
# THE CHAIN.
#   income_estimates_{year}.shp   grid of 50 m cells, column `prediction`
#     -> de-standardise: ln(y) = prediction * 0.473 + 6.03
#     -> crop to the bounding box of GBA RENABAP polygons
#     -> spatial join of cells to settlement polygons by st_intersects
#     -> mean across the cells falling in each polygon
#   = renabap_income_abbate.rds, column `ln_income_mean`
#
# TWO JOIN METHODS, ONE DECISION. Cells are matched to polygons by overlap
# (st_intersects). Settlements with no overlapping cell fall back to the nearest
# cell (st_nearest_feature) and are tagged method = "nearest". That fallback is
# NOT usable: the Abbate grid does not cover the whole of GBA, so unmatched
# settlements all collapse onto a handful of boundary cells and their predicted
# income has essentially zero variance. Every downstream analysis filters to
# method == "intersects". The fallback rows are retained here only so the
# coverage loss is visible and quantifiable rather than silent.
#
# UNITS. `prediction` is standardised; `ln_income_mean` is raw log income in
# 2010 PPP-adjusted Argentine pesos. Anything reading the shapefiles directly
# rather than this file is working in standardised units and is not comparable
# without rescaling.
#
# DATA NOT INCLUDED. The Abbate replication shapefiles are published by the
# original authors (Zenodo record 15565400) and are not redistributed here.
# Download them into data/Replication_data/ before running.
#
# Produces:
#   data/renabap_income_abbate.rds   outcome, one row per settlement-year
#   data/renabap_gba_valid.rds       GBA settlement polygons, validated
#   outputs/figures/outcome_validation.png   predicted against the SAE label
# =============================================================================

suppressPackageStartupMessages({
  library(sf); library(dplyr); library(tidyr); library(purrr)
  library(ggplot2); library(stringr); library(readr)
})

# ---- Paths and switches -----------------------------------------------------
ABBATE_DIR <- "data/Replication_data"
RENABAP    <- "data/renabap.rds"              # national RENABAP polygons
OUT_INCOME <- "data/renabap_income_abbate.rds"
OUT_POLY   <- "data/renabap_gba_valid.rds"
OUT_FIG    <- "outputs/figures"

if (!dir.exists(OUT_FIG)) dir.create(OUT_FIG, recursive = TRUE)
if (!dir.exists(ABBATE_DIR))
  stop("Missing ", ABBATE_DIR, ". Download the Abbate replication data from ",
       "Zenodo record 15565400 first.")
if (!file.exists(RENABAP)) stop("Missing input: ", RENABAP)

# ---- Standardisation constants ---------------------------------------------
# From scalars_ln_pred_inc_mean_trimTrue.csv in the replication package. The
# model was trained on standardised log income; these invert that.
MEAN_SCALAR <- 6.03
SD_SCALAR   <- 0.473
PRED_COL    <- "prediction"
YEARS       <- c(2013, 2018, 2022)

COL_DARK <- "#1B3A5C"; COL_LIGHT <- "#5B9BD5"; DPI <- 300

# Sanity check on the back-transform before touching any data. A median
# standardised prediction near -0.96 should imply a monthly per-capita income of
# a few hundred 2010 pesos, which is what extreme poverty looks like on this
# scale. If this line prints something implausible, the constants are wrong.
cat(sprintf("Back-transform check: prediction -0.962 -> ARS %.0f (2010 PPP)\n",
            exp(-0.962 * SD_SCALAR + MEAN_SCALAR)))

# =============================================================================
# 1. RENABAP polygons for GBA
#
# Loaded first so its bounding box can crop the prediction grid. The national
# grid holds hundreds of thousands of cells; cropping to GBA before the join is
# the difference between minutes and hours.
# =============================================================================
renabap <- readRDS(RENABAP)
stopifnot(inherits(renabap, "sf"), "id_renabap" %in% names(renabap))

# Both spellings are matched because the source is inconsistent about the accent.
GBA_PROVS <- c("Buenos Aires", "Ciudad Autonoma de Buenos Aires",
               "Ciudad Aut\u00f3noma de Buenos Aires")

renabap_gba <- renabap |>
  filter(provincia %in% GBA_PROVS) |>
  st_transform(4326)

cat(sprintf("RENABAP polygons in GBA: %d\n", nrow(renabap_gba)))
if (nrow(renabap_gba) == 0)
  stop("No GBA polygons matched. Check the spelling of `provincia` in ", RENABAP)

renabap_gba_valid <- st_make_valid(renabap_gba)
cat(sprintf("Invalid geometries repaired: %d\n", sum(!st_is_valid(renabap_gba))))

bbox_gba <- st_bbox(renabap_gba_valid)

# =============================================================================
# 2. Load and de-standardise the prediction grid
# =============================================================================
load_year <- function(year, dir, bbox_crop) {
  shp <- list.files(dir, pattern = paste0("income_estimates_", year, "\\.shp$"),
                    full.names = TRUE, recursive = TRUE)
  if (length(shp) == 0) stop("No shapefile for year ", year, " in ", dir)
  cat(sprintf("Loading %d ", year))

  sf_yr <- st_read(shp[1], quiet = TRUE)
  stopifnot(all(c(PRED_COL, "real_value") %in% names(sf_yr)))
  if (!is.na(st_crs(sf_yr)$epsg) && st_crs(sf_yr)$epsg != 4326)
    sf_yr <- st_transform(sf_yr, 4326)

  sf_yr <- st_crop(sf_yr, bbox_crop)

  sf_yr <- sf_yr |>
    rename(pred_z = all_of(PRED_COL)) |>
    select(pred_z, real_value) |>
    mutate(
      ln_income_real  = pred_z     * SD_SCALAR + MEAN_SCALAR,
      income_real     = exp(ln_income_real),
      # real_value is the small-area-estimate label from the census, on the same
      # standardised scale. Carried through to validate the predictions against
      # ground truth for this population specifically.
      income_real_sae = exp(real_value * SD_SCALAR + MEAN_SCALAR))

  cat(sprintf("-> %d cells in the GBA window\n", nrow(sf_yr)))
  sf_yr |> mutate(year = year)
}

predictions <- map(YEARS, load_year, dir = ABBATE_DIR, bbox_crop = bbox_gba) |>
  map(st_make_valid)

# =============================================================================
# 3. Join cells to settlements
# =============================================================================
join_to_renabap <- function(abbate_sf, renabap_sf, yr) {
  cat(sprintf("Joining %d\n", yr))

  joined <- st_join(
    abbate_sf |> select(ln_income_real, income_real, income_real_sae),
    renabap_sf |> select(id_renabap),
    join = st_intersects) |>
    st_drop_geometry() |>
    filter(!is.na(id_renabap))

  matched_ids <- unique(joined$id_renabap)
  unmatched   <- renabap_sf |> filter(!id_renabap %in% matched_ids)
  cat(sprintf("  overlapping cells: %d settlements | no coverage: %d\n",
              length(matched_ids), nrow(unmatched)))

  result_primary <- joined |>
    group_by(id_renabap) |>
    summarise(ln_income_mean  = mean(ln_income_real,  na.rm = TRUE),
              ln_income_sd    = sd(ln_income_real,    na.rm = TRUE),
              income_mean     = mean(income_real,     na.rm = TRUE),
              income_sae_mean = mean(income_real_sae, na.rm = TRUE),
              n_cells         = n(),
              method          = "intersects",
              .groups         = "drop")

  # Fallback, retained but not usable. See the header note.
  result_fallback <- if (nrow(unmatched) > 0) {
    nearest_idx <- st_nearest_feature(st_centroid(unmatched), abbate_sf)
    abbate_sf |> st_drop_geometry() |>
      select(ln_income_real, income_real, income_real_sae) |>
      slice(nearest_idx) |>
      mutate(id_renabap      = unmatched$id_renabap,
             ln_income_mean  = ln_income_real,
             ln_income_sd    = NA_real_,
             income_mean     = income_real,
             income_sae_mean = income_real_sae,
             n_cells         = 1L,
             method          = "nearest") |>
      select(id_renabap, ln_income_mean, ln_income_sd, income_mean,
             income_sae_mean, n_cells, method)
  } else tibble::tibble()

  bind_rows(result_primary, result_fallback) |> mutate(year = yr)
}

renabap_income <- map2_dfr(predictions, YEARS,
                           ~ join_to_renabap(.x, renabap_gba_valid, .y))

# =============================================================================
# 4. Coverage, and why the fallback is discarded
# =============================================================================
# Coverage falls year on year as image availability shrinks: 1,099 settlements
# matched in 2013, 968 in 2018 and 849 in 2022, out of 2,114 in GBA. That decline
# is why the analysis panel is unbalanced and why the postcode panel is as small
# as it is.
cat("\nCoverage by year:\n")
renabap_income |>
  group_by(year) |>
  summarise(settlements  = n_distinct(id_renabap),
            pct_of_gba   = round(100 * n_distinct(id_renabap) / nrow(renabap_gba_valid), 1),
            n_intersects = sum(method == "intersects"),
            n_nearest    = sum(method == "nearest"),
            median_cells = median(n_cells),
            .groups = "drop") |>
  as.data.frame() |> print()

# The dispersion contrast is the argument for discarding the fallback: if the
# nearest-cell group has near-zero standard deviation, those values carry no
# information and would only add noise-free filler to the panel.
cat("\nDispersion of the outcome by join method (2013):\n")
renabap_income |>
  filter(year == 2013) |>
  group_by(method) |>
  summarise(n = n(),
            mean = round(mean(ln_income_mean), 3),
            sd   = round(sd(ln_income_mean), 3),
            .groups = "drop") |>
  as.data.frame() |> print()
cat("A near-zero SD in the nearest group is expected and is why downstream\n")
cat("analysis filters to method == 'intersects'.\n")

# =============================================================================
# 5. Validation against the census small-area label
#
# This is the validation of THIS aggregation, not of the Abbate et al. model. The
# model's own R2 at census-radio level belongs to their paper. The figure below
# asks a narrower question: how well do polygon-level means of the predictions
# track the census label for informal settlements specifically, a population the
# model was not trained on. A low value here is a measurement-error limitation
# to declare, not a failure of the model.
# =============================================================================
val <- renabap_income |>
  filter(year == 2013, method == "intersects",
         !is.na(income_sae_mean), !is.na(income_mean))

r2_val <- cor(log(val$income_mean), log(val$income_sae_mean))^2
cat(sprintf("\nValidation at settlement level, 2013: R2 = %.3f (N = %d)\n",
            r2_val, nrow(val)))

p_val <- ggplot(val, aes(log(income_sae_mean), log(income_mean))) +
  geom_point(alpha = .25, size = 1, colour = COL_LIGHT) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_smooth(method = "lm", se = TRUE, colour = COL_DARK, fill = "grey85",
              linewidth = .9) +
  annotate("label", x = min(log(val$income_sae_mean)), y = max(log(val$income_mean)),
           label = sprintf("R2 = %.3f", r2_val), hjust = 0, vjust = 1,
           size = 3.5, colour = COL_DARK, fill = "white", label.size = .3) +
  labs(title = "Aggregated predictions against the census small-area label (2013)",
       subtitle = "One point per RENABAP settlement. Dashed line is equality; solid line is the fit.",
       x = "Log small-area label income (Census 2010)",
       y = "Log predicted income",
       caption = "Validates this aggregation to settlement polygons, not the underlying model.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(face = "bold", colour = COL_DARK),
        plot.caption = element_text(hjust = 0, colour = "grey45", size = 8))
ggsave(file.path(OUT_FIG, "outcome_validation.png"), p_val,
       width = 8, height = 5.5, dpi = DPI, bg = "white")

# =============================================================================
# 6. Write
# =============================================================================
saveRDS(renabap_income,    OUT_INCOME)
saveRDS(renabap_gba_valid, OUT_POLY)
cat(sprintf("\nWritten: %s (%d rows)\n", OUT_INCOME, nrow(renabap_income)))
cat(sprintf("Written: %s (%d polygons)\n", OUT_POLY, nrow(renabap_gba_valid)))
