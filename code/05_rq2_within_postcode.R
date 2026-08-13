# =============================================================================
# rq2_within_postcode.R
#
# Within-postcode contrast: does the income gap between RENABAP settlements and
# the rest of their own postcode move with programme intensity?
#
# Run from the repository root, AFTER rq2_outputs.R.
#
# Why this exists. The main design compares postcodes to each other, so anything
# that moves a whole postcode is absorbed by the comparison. This design instead
# uses the rest of each postcode as its own counterfactual: the outcome is the
# gap between the settlements and their surrounding formal fabric, and the
# estimand is whether that gap narrowed where the programme was more intense.
# It answers a different question from the main estimate and is reported
# alongside it, not as a robustness check on it.
#
# UNITS, IMPORTANT. This script reads the `prediction` column from the Abbate
# replication shapefiles, which is the STANDARDISED prediction, z = (ln(y) -
# 6.03) / 0.473. The main analysis instead reads `ln_income_mean`, which is
# already de-standardised. A slope estimated here is therefore in standardised
# units and must be multiplied by SD_TRAIN to be comparable with the main WAS.
# Both are printed below. Reporting the standardised figure as if it were log
# income overstates the estimate by a factor of about two.
#
# DATA. The Abbate replication shapefiles read here are not redistributed in this
# repository. They are published by the original authors and should be obtained
# from their Zenodo record Place them in data/Replication_data/ before running. 
#
# Produces:
#   outputs/figures/wp_gap_dose_response.png   gap change vs dose, descriptive
#   outputs/figures/wp_plausibility.png        inside vs outside density check
#   data/rq2_within_postcode.rds               consolidated object
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(DIDHAD)
})

# Joins are done in EPSG:4326 without spherical geometry, matching the build that
# produced the main outcome file.
sf_use_s2(FALSE)

# ---- Paths ------------------------------------------------------------------
ABBATE_DIR  <- "data/Replication_data"                  # income_estimates_{year}.shp
RENABAP_RDS <- "data/renabap_gba_valid.rds"             # RENABAP polygons, sf
CP_CSV      <- "data/codigos_postales_4dig_2018.csv"    # postcode dictionary, GeoJSON column
SAT         <- "data/renabap_honest_saturation.rds"     # dose
PATH_SAVE   <- "data/rq2_within_postcode.rds"
OUT_FIG     <- "outputs/figures"
CKPT_DIR    <- "checkpoints"

YEARS <- c(2013, 2018, 2022)

# Standard deviation of log income in the ICPAG training data, the constant used
# to standardise the Abbate predictions. Converting a standardised slope to log
# income means multiplying by this.
SD_TRAIN <- 0.473

for (dir_ in c(OUT_FIG, CKPT_DIR)) if (!dir.exists(dir_)) dir.create(dir_, recursive = TRUE)
for (p in c(RENABAP_RDS, CP_CSV, SAT)) if (!file.exists(p)) stop("Missing input: ", p)
if (!dir.exists(ABBATE_DIR)) stop("Missing input directory: ", ABBATE_DIR)

COL_DARK <- "#1B3A5C"; COL_LIGHT <- "#5B9BD5"; DPI <- 300

theme_thesis <- function() theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey92", linewidth = .4),
        axis.text = element_text(colour = "grey45"),
        axis.title = element_text(colour = "grey35"),
        axis.ticks = element_blank(),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.title.position = "plot",
        plot.title = element_text(hjust = 0, face = "bold", size = 13, colour = COL_DARK),
        plot.subtitle = element_text(colour = "grey40", size = 10),
        legend.position = "bottom", plot.margin = margin(12, 16, 10, 12))

to_cp4 <- function(x) stringr::str_extract(as.character(x), "\\d{4}")

had_est <- function(res) {
  m <- res$results$resmat
  c(est = m[1,1], se = m[1,2], lb = m[1,3], ub = m[1,4], n = m[1,5], bw = m[1,6])
}

# =============================================================================
# 1. Year-invariant layers
# =============================================================================
renabap <- readRDS(RENABAP_RDS)
stopifnot(inherits(renabap, "sf"), "id_renabap" %in% names(renabap))
renabap <- renabap |> st_transform(4326) |> st_make_valid() |> select(id_renabap)

# Postcode boundaries come from a dictionary that stores geometry as GeoJSON text
# in a column, so it has to be parsed rather than read as a spatial file.
load_cp_polygons <- function(csv_path) {
  raw  <- readr::read_csv(csv_path, show_col_types = FALSE)
  geom_col <- grep("GeoJSON", names(raw), value = TRUE)[1]
  code_col <- grep("^C.digo$", names(raw), value = TRUE)[1]
  if (is.na(geom_col) || is.na(code_col))
    stop("Could not find the geometry or code column in ", csv_path)
  geom <- sf::st_sfc(lapply(raw[[geom_col]],
                            function(s) sf::st_geometry(geojsonsf::geojson_sf(s))[[1]]),
                     crs = 4326)
  sf::st_sf(cp_4dig = to_cp4(raw[[code_col]]), geometry = geom) |>
    sf::st_make_valid() |>
    dplyr::filter(!is.na(cp_4dig))
}
cp_poly <- load_cp_polygons(CP_CSV)
cat(sprintf("Postcode polygons: %d rows, %d distinct codes\n",
            nrow(cp_poly), n_distinct(cp_poly$cp_4dig)))

# =============================================================================
# 2. Tag every grid cell to a postcode and to inside/outside RENABAP
#
# Assignment is by cell centroid via st_within, matching the build that produced
# the main outcome file.
# =============================================================================
load_abbate_year <- function(year, dir) {
  shp <- list.files(dir, pattern = paste0("income_estimates.*", year, ".*\\.shp$"),
                    full.names = TRUE)
  if (length(shp) == 0) stop("No income_estimates for ", year, " in ", dir)
  df <- st_read(shp[1], quiet = TRUE) |> st_transform(4326)
  stopifnot("prediction" %in% names(df))
  df["prediction"] |> mutate(year = as.integer(year))
}

tag_year <- function(year) {
  ckpt <- file.path(CKPT_DIR, sprintf("tagged_%d.rds", year))
  if (file.exists(ckpt)) return(readRDS(ckpt))

  cells <- load_abbate_year(year, ABBATE_DIR)
  cent  <- st_centroid(cells)

  cp_hit   <- st_within(cent, cp_poly)
  cp_first <- vapply(cp_hit, function(i) if (length(i) >= 1) i[1] else NA_integer_,
                     integer(1))
  cells$cp_4dig    <- cp_poly$cp_4dig[cp_first]
  cells$is_renabap <- lengths(st_within(cent, renabap)) > 0

  out <- st_drop_geometry(cells) |> filter(!is.na(cp_4dig), !is.na(prediction))
  saveRDS(out, ckpt)
  out
}

tagged <- map_dfr(YEARS, tag_year)
cat("Cells tagged per year:\n"); print(count(tagged, year))
cat(sprintf("Share of cells inside RENABAP: %.3f\n", mean(tagged$is_renabap)))

agg <- tagged |>
  group_by(cp_4dig, year, is_renabap) |>
  summarise(mean_ln = mean(prediction, na.rm = TRUE), n_cells = n(), .groups = "drop")

# =============================================================================
# 3. Plausibility gate
#
# Run this before believing anything below. The formal fabric outside the
# settlements should show higher and less dispersed income than inside. If the
# two are indistinguishable, the model is extrapolating outside its validation
# domain and the contrast does not hold.
# =============================================================================
plaus <- agg |>
  group_by(grupo = ifelse(is_renabap, "RENABAP", "rest of postcode"), year) |>
  summarise(mean = mean(mean_ln), sd = sd(mean_ln),
            q10 = quantile(mean_ln, .1), q90 = quantile(mean_ln, .9),
            n_cp = n(), .groups = "drop")
print(plaus)

p_plaus <- ggplot(agg |> filter(year == 2022),
                  aes(mean_ln, fill = ifelse(is_renabap, "RENABAP", "Rest of postcode"))) +
  geom_density(alpha = 0.5, colour = NA) +
  scale_fill_manual(values = c("RENABAP" = COL_DARK, "Rest of postcode" = COL_LIGHT),
                    name = NULL) +
  labs(x = "Predicted log income, standardised (2022)", y = "Density",
       title = "Plausibility check: settlements versus the rest of their postcode",
       subtitle = "The formal fabric should sit higher and tighter. If not, the contrast does not hold.") +
  theme_thesis()
ggsave(file.path(OUT_FIG, "wp_plausibility.png"), p_plaus,
       width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 4. The gap as outcome
#
# A postcode enters only if it has cells on both sides. DIDHAD differences
# internally, so passing the gap in levels yields a slope on the change in gap.
# =============================================================================
gap <- agg |>
  mutate(grp = ifelse(is_renabap, "renabap", "rest")) |>
  select(cp_4dig, year, grp, mean_ln) |>
  pivot_wider(names_from = grp, values_from = mean_ln) |>
  filter(!is.na(renabap), !is.na(rest)) |>
  mutate(gap = renabap - rest)

dose <- readRDS(SAT) |> mutate(cp_4dig = to_cp4(cp_4dig)) |>
  distinct(cp_4dig, pt_saturation)
stopifnot(!any(duplicated(dose$cp_4dig)))

cov_dose <- mean(unique(gap$cp_4dig) %in% dose$cp_4dig)
cat(sprintf("Dose coverage over contrast postcodes: %.1f%%\n", 100 * cov_dose))
if (cov_dose < 0.8)
  warning("Low coverage: check the cp_4dig format in the postcode dictionary against the dose file")

build_panel <- function(gap_df, dose_df, y0, y1) {
  p <- gap_df |>
    filter(year %in% c(y0, y1)) |>
    left_join(dose_df, by = "cp_4dig") |>
    filter(!is.na(pt_saturation))
  keep <- p |> count(cp_4dig) |> filter(n == 2) |> pull(cp_4dig)
  p <- p |> filter(cp_4dig %in% keep) |>
    mutate(t = ifelse(year == y0, 1L, 2L),
           D = ifelse(year == y0, 0, pt_saturation),
           Y = gap)
  # DIDHAD 2.0.0 requires consecutive integer group ids; this is undocumented.
  p$g <- as.integer(as.factor(p$cp_4dig))
  arrange(p, g, t) |> as.data.frame()
}

check_panel <- function(p, label) {
  stopifnot(!any(is.na(p$Y)), !any(is.nan(p$Y)))
  stopifnot(all(as.integer(table(p$g)) == 2))
  cat(sprintf("[%s] postcodes = %d, rows = %d, balanced, no missing outcome\n",
              label, n_distinct(p$g), nrow(p)))
}

# =============================================================================
# 5. Estimation, 2018 to 2022, and the pre-programme placebo
# =============================================================================
panel_main <- build_panel(gap, dose, 2018, 2022)
check_panel(panel_main, "main 2018-2022")
res_main <- did_had(df = panel_main[, c("g","t","D","Y")], outcome = "Y",
                    group = "g", time = "t", treatment = "D", graph_off = TRUE)
e_main <- had_est(res_main)

panel_plac <- build_panel(gap, dose, 2013, 2018)
check_panel(panel_plac, "placebo 2013-2018")
res_plac <- did_had(df = panel_plac[, c("g","t","D","Y")], outcome = "Y",
                    group = "g", time = "t", treatment = "D", graph_off = TRUE)
e_plac <- had_est(res_plac)

cat("\n=============== Within-postcode contrast ===============\n")
cat(sprintf("Standardised units : WAS = %+.3f [%.3f, %.3f]  N = %.0f\n",
            e_main["est"], e_main["lb"], e_main["ub"], e_main["n"]))
cat(sprintf("Log income units   : WAS = %+.3f [%.3f, %.3f]  (x %.3f)\n",
            e_main["est"] * SD_TRAIN, e_main["lb"] * SD_TRAIN,
            e_main["ub"] * SD_TRAIN, SD_TRAIN))
cat(sprintf("Placebo, log units : WAS = %+.3f [%.3f, %.3f]  N = %.0f\n",
            e_plac["est"] * SD_TRAIN, e_plac["lb"] * SD_TRAIN,
            e_plac["ub"] * SD_TRAIN, e_plac["n"]))
cat("Report the log-income figure. The standardised one is not comparable\n")
cat("with the main WAS.\n")
cat("=======================================================\n")

# =============================================================================
# 6. Linearity of the gap and descriptive dose-response
# =============================================================================
desc <- gap |>
  filter(year %in% c(2018, 2022)) |>
  select(cp_4dig, year, gap) |>
  pivot_wider(names_from = year, values_from = gap, names_prefix = "gap") |>
  mutate(delta_gap = gap2022 - gap2018) |>
  left_join(dose, by = "cp_4dig") |>
  filter(!is.na(delta_gap), !is.na(pt_saturation)) |>
  as.data.frame()

if (requireNamespace("StuteTest", quietly = TRUE)) {
  cat("\nStute linearity test on the change in gap:\n")
  print(StuteTest::stute_test(df = desc, Y = "delta_gap", D = "pt_saturation",
                              order = 1, seed = 0))
} else {
  message("StuteTest not installed; skipping the linearity test on the gap.")
}

p_desc <- ggplot(desc, aes(pt_saturation, delta_gap)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_point(colour = COL_LIGHT, alpha = 0.5, size = 1.8) +
  geom_smooth(method = "loess", colour = COL_DARK, fill = COL_LIGHT,
              alpha = 0.2, se = TRUE) +
  labs(x = "PT saturation (2022)",
       y = "Change in gap, settlements minus rest (2018-2022)",
       title = "Within-postcode contrast: change in the income gap against dose",
       subtitle = sprintf("N = %d postcodes. Descriptive local regression, not the DIDHAD estimate. Standardised units.",
                          nrow(desc))) +
  theme_thesis()
ggsave(file.path(OUT_FIG, "wp_gap_dose_response.png"), p_desc,
       width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 7. Save
# =============================================================================
saveRDS(list(
  gap        = gap,
  panels     = list(main = panel_main, placebo = panel_plac),
  models     = list(main = res_main, placebo = res_plac),
  estimates  = list(main_standardised = e_main,
                    main_log_income   = e_main * c(SD_TRAIN, SD_TRAIN, SD_TRAIN,
                                                   SD_TRAIN, 1, 1),
                    placebo_standardised = e_plac),
  plausibility = plaus,
  sd_train   = SD_TRAIN),
  PATH_SAVE)

cat("\nSaved:", PATH_SAVE, "\n")
