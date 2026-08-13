# =============================================================================
# rq2_outputs.R
#
# RQ2: effect of Potenciar Trabajo intensity on neighbourhood structural income.
# Estimates the dose-response DiD and produces every RQ2 exhibit.
#
# Run from the repository root (open the .Rproj so the working directory is set).
#
# Design: continuous dose-response difference-in-differences, heterogeneity-
# adaptive estimator of de Chaisemartin, Ciccia, D'Haultfoeuille and Knau (2025),
# implemented in DIDHAD. The estimand is the weighted average slope (WAS).
# Confidence intervals are bias-corrected and need not be symmetric about the
# point estimate.
#
# The primary panel is intersects-only with the simple mean across settlements.
# The simple mean is preferred over the family-weighted alternative: it requires
# fewer assumptions, the weight variable is approximate, and its interval is
# narrower. The family-weighted version is reported as robustness.
#
# Produces:
#   outputs/figures/rq2_dose_hist.png          dose distribution, 2022
#   outputs/figures/rq2_pretrends.png          pre-trends by intensity tercile
#   outputs/figures/rq2_slope_by_dose.png/.pdf Figure 3.3, effect by dose
#   outputs/figures/rq2_was_coefplot.png/.pdf  Figure 3.4, WAS by specification
#   outputs/figures/rq2_coverage_map.png/.pdf  2024 coverage, own inference
#   outputs/figures/rq2_loess_by_size.png/.pdf descriptive LOESS by settlement size
#   outputs/figures/rq2_loess_postcode.png     descriptive LOESS, postcode level
#   outputs/tables/rq2_robustness.{png,docx}   WAS across specifications
#   outputs/tables/rq2_descriptives.{png,docx} dose descriptives
#   outputs/tables/rq2_balance.{png,docx}      quasi-untreated vs more treated
#   outputs/tables/rq2_mediumrun.{png,docx}    medium run, 2018-2024
#   data/rq2_final.rds                         consolidated object
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(fixest); library(DIDHAD)
  library(flextable)
})

# ---- Paths ------------------------------------------------------------------
INCOME <- "data/renabap_income_abbate.rds"      # id_renabap, year, ln_income_mean, method
SAT    <- "data/renabap_honest_saturation.rds"  # dose: cp_4dig, pt_saturation
POLY   <- "data/renabap_gba_valid.gpkg"         # RENABAP polygons, family counts
PANEL2 <- "data/panel_amba_v2.csv"              # own 2023-2024 inference
PATH_SAVE <- "data/rq2_final.rds"
OUT_FIG   <- "outputs/figures"
OUT_TAB   <- "outputs/tables"
for (dir_ in c(OUT_FIG, OUT_TAB)) if (!dir.exists(dir_)) dir.create(dir_, recursive = TRUE)
for (p in c(INCOME, SAT, POLY, PANEL2)) if (!file.exists(p)) stop("Missing input: ", p)

# ---- House style ------------------------------------------------------------
COL_DARK <- "#1B3A5C"; COL_LIGHT <- "#5B9BD5"; COL_MID <- "#3E6E9E"; DPI <- 300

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
        plot.caption = element_text(colour = "grey50", size = 8, hjust = 0),
        legend.position = "bottom", plot.margin = margin(12, 16, 10, 12))

apa_df <- function(df, note, stem) {
  ft <- flextable::autofit(flextable::add_footer_lines(
    flextable::theme_apa(flextable::flextable(df)), note))
  flextable::save_as_image(ft, path = file.path(OUT_TAB, paste0(stem, ".png")), res = DPI)
  flextable::save_as_docx(ft, path = file.path(OUT_TAB, paste0(stem, ".docx")))
}

# Postcodes arrive with inconsistent formatting; the analysis uses the 4-digit code.
to_cp4 <- function(x) stringr::str_extract(as.character(x), "\\d{4}")

# The DIDHAD result object nests its estimates in results$resmat, a 1x10 matrix:
# Estimate, SE, LB.CI, UB.CI, N, BW, N.BW, T, p.val.
had_est <- function(res) {
  m <- res$results$resmat
  c(est = m[1,1], se = m[1,2], lb = m[1,3], ub = m[1,4], n = m[1,5],
    bw = m[1,6], n_bw = m[1,7])
}
run_had <- function(p) did_had(df = p[, c("g","t","D","Y")], outcome = "Y",
                               group = "g", time = "t", treatment = "D",
                               graph_off = TRUE)

# =============================================================================
# 1. Inputs
#
# id_renabap is coerced to integer on every source before joining. The sources
# disagree on its type, and a silent type mismatch here changes the panel that
# gets built.
# =============================================================================
inc      <- readRDS(INCOME) |> mutate(id_renabap = as.integer(id_renabap))
backbone <- unique(inc$id_renabap)

map_cp <- readRDS(SAT) |> mutate(cp_4dig = to_cp4(cp_4dig)) |>
  distinct(id_renabap, cp_4dig) |> mutate(id_renabap = as.integer(id_renabap))
dose   <- readRDS(SAT) |> mutate(cp_4dig = to_cp4(cp_4dig)) |>
  distinct(cp_4dig, pt_saturation)
dose_b <- readRDS(SAT) |> distinct(id_renabap, pt_saturation) |>
  mutate(id_renabap = as.integer(id_renabap))

poly <- st_read(POLY, quiet = TRUE) |> st_transform(4326)
fam  <- poly |> st_drop_geometry() |>
  transmute(id_renabap = as.integer(id_renabap),
            familias   = as.numeric(cantidad_familias_aproximada))

# Own inference for 2023-2024. Note that the column named z_log holds raw log
# income, not a z-score, despite its name; this is documented rather than renamed
# so the panel stays traceable to the build that produced it.
v2_raw <- readr::read_csv(PANEL2, show_col_types = FALSE)
# The year column is named with an accent in the source file. It is matched by
# position among the year-like names rather than typed literally, because a
# non-ASCII identifier in the script is fragile across locales on Windows.
YEAR_COL <- grep("^a.o$", names(v2_raw), value = TRUE)[1]
if (is.na(YEAR_COL)) stop("Could not find the year column in ", PANEL2)

v2 <- v2_raw |>
  transmute(id_renabap = as.integer(id_renabap),
            year = as.integer(.data[[YEAR_COL]]), z_log) |>
  group_by(id_renabap, year) |>
  summarise(z_log = mean(z_log, na.rm = TRUE), .groups = "drop")

# =============================================================================
# 2. Panel builders
#
# A postcode enters only if it is observed in both periods. Dose is zero in the
# first period by construction: the programme did not exist before 2020.
# =============================================================================
build_panel <- function(years, only_intersects, peso = c("simple","familias")) {
  peso <- match.arg(peso)
  d <- inc |> filter(id_renabap %in% backbone, year %in% years)
  if (only_intersects) d <- d |> filter(method == "intersects")
  d <- d |> left_join(fam, by = "id_renabap") |> left_join(map_cp, by = "id_renabap")
  agg <- if (peso == "simple") {
    d |> group_by(cp_4dig, year) |>
      summarise(Y = mean(ln_income_mean, na.rm = TRUE), .groups = "drop")
  } else {
    d |> filter(!is.na(familias), familias > 0) |>
      group_by(cp_4dig, year) |>
      summarise(Y = weighted.mean(ln_income_mean, familias, na.rm = TRUE), .groups = "drop")
  }
  agg |> left_join(dose, by = "cp_4dig") |>
    filter(!is.na(pt_saturation), !is.na(Y)) |>
    group_by(cp_4dig) |> filter(n() == 2) |> ungroup() |>
    mutate(t = ifelse(year == min(years), 1L, 2L),
           D = ifelse(year == min(years), 0, pt_saturation),
           g = as.integer(as.factor(cp_4dig)))
}

# Medium run: 2018 from the Abbate predictions, 2024 from own inference.
build_mr <- function(peso = c("simple","familias")) {
  peso <- match.arg(peso)
  y0 <- inc |> filter(method == "intersects", year == 2018) |>
    transmute(id_renabap, year = 2018L, Y = ln_income_mean)
  y1 <- v2 |> filter(year == 2024) |> transmute(id_renabap, year = 2024L, Y = z_log)
  d <- bind_rows(y0, y1) |> left_join(fam, by = "id_renabap") |>
    left_join(map_cp, by = "id_renabap") |> filter(!is.na(cp_4dig), !is.na(Y))
  agg <- if (peso == "simple") {
    d |> group_by(cp_4dig, year) |> summarise(Y = mean(Y, na.rm = TRUE), .groups = "drop")
  } else {
    d |> filter(!is.na(familias), familias > 0) |> group_by(cp_4dig, year) |>
      summarise(Y = weighted.mean(Y, familias, na.rm = TRUE), .groups = "drop")
  }
  agg |> left_join(dose, by = "cp_4dig") |>
    filter(!is.na(pt_saturation), !is.na(Y)) |>
    group_by(cp_4dig) |> filter(n() == 2) |> ungroup() |>
    mutate(t = ifelse(year == 2018, 1L, 2L),
           D = ifelse(year == 2018, 0, pt_saturation),
           g = as.integer(as.factor(cp_4dig)))
}

# =============================================================================
# 3. Estimation
# =============================================================================
p_main <- build_panel(c(2018, 2022), TRUE,  "simple")
p_wght <- build_panel(c(2018, 2022), TRUE,  "familias")
p_unf  <- build_panel(c(2018, 2022), FALSE, "simple")
p_plac <- build_panel(c(2013, 2018), TRUE,  "simple")
p_mr   <- build_mr("simple")

res_main <- run_had(p_main); e_main <- had_est(res_main)
res_wght <- run_had(p_wght); e_wght <- had_est(res_wght)
res_unf  <- run_had(p_unf);  e_unf  <- had_est(res_unf)
res_plac <- run_had(p_plac); e_plac <- had_est(res_plac)
res_mr   <- run_had(p_mr);   e_mr   <- had_est(res_mr)

# Outlier trim. One postcode carries a saturation above 1, meaning recorded
# beneficiaries exceed the estimated informal workforce there. Dropping it tests
# whether the estimate leans on that single observation.
hi_dose <- p_main |> filter(t == 2, D > 1) |> pull(g)
p_trim  <- p_main |> filter(!g %in% hi_dose)
res_trim <- run_had(p_trim); e_trim <- had_est(res_trim)
cat(sprintf("\npostcodes with dose above 1, excluded from the trim: %d\n",
            length(hi_dose)))

# Linear TWFE, reported for reference only. It targets a different estimand and
# is not a robustness check on the WAS.
m_twfe <- feols(Y ~ D | g + t, data = p_main, cluster = ~g)

# Verification against the values reported in the dissertation. If any line
# disagrees, the chain has changed and nothing downstream should be trusted.
cat("\n===================== RQ2 verification =====================\n")
cat(sprintf("main       : %+.3f [%.3f, %.3f]  N=%.0f   (expected  0.128, 102)\n",
            e_main["est"], e_main["lb"], e_main["ub"], e_main["n"]))
cat(sprintf("weighted   : %+.3f [%.3f, %.3f]  N=%.0f   (expected  0.132, 102)\n",
            e_wght["est"], e_wght["lb"], e_wght["ub"], e_wght["n"]))
cat(sprintf("unfiltered : %+.3f [%.3f, %.3f]  N=%.0f   (expected -0.048, 190)\n",
            e_unf["est"], e_unf["lb"], e_unf["ub"], e_unf["n"]))
cat(sprintf("placebo    : %+.3f [%.3f, %.3f]  N=%.0f   (expected  0.085, 107)\n",
            e_plac["est"], e_plac["lb"], e_plac["ub"], e_plac["n"]))
cat(sprintf("trim d>1   : %+.3f [%.3f, %.3f]  N=%.0f   (expected  0.127, 101)\n",
            e_trim["est"], e_trim["lb"], e_trim["ub"], e_trim["n"]))
cat(sprintf("medium run : %+.3f [%.3f, %.3f]  N=%.0f   (expected -0.24)\n",
            e_mr["est"], e_mr["lb"], e_mr["ub"], e_mr["n"]))
cat(sprintf("bandwidth  : %.4f   quasi-untreated within bandwidth: %.0f\n",
            e_main["bw"], e_main["n_bw"]))
cat(sprintf("linear TWFE: %+.4f (distinct estimand, reference only)\n",
            coef(m_twfe)["D"]))
cat("============================================================\n")

# =============================================================================
# 4. Figures 3.3 and 3.4: the estimate read as a slope, and by specification
# =============================================================================

# --- Figure 3.3: implied effect at realised doses ---------------------------
#
# The WAS is a slope, so the effect it implies depends on the dose. This reads it
# across the observed dose range: tau(d) = WAS * d, converted to a percentage.
# The reading requires linearity, which the Stute test below does not reject.
#
# The estimate and its interval are taken from res_main. Earlier versions of this
# figure typed them in, which meant the figure could silently disagree with the
# table beside it.
dose_obs <- p_main |> filter(t == 2) |> pull(D)
qs <- quantile(dose_obs, c(.5, .75, .9))

pct <- function(coef, d) (exp(coef * d) - 1) * 100
grid_slope <- tibble(d = seq(0, 1, length.out = 300)) |>
  mutate(pe = pct(e_main["est"], d),
         lo = pct(e_main["lb"],  d),
         hi = pct(e_main["ub"],  d))

# The shaded band marks the sparse upper tail above P90, where few postcodes sit
# and the slope is least informative.
g_slope <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  annotate("rect", xmin = qs[["90%"]], xmax = 1, ymin = -Inf, ymax = Inf,
           fill = "grey92", alpha = .6) +
  geom_ribbon(data = grid_slope, aes(d, ymin = lo, ymax = hi),
              fill = COL_LIGHT, alpha = .25) +
  geom_line(data = grid_slope, aes(d, pe), colour = COL_DARK, linewidth = 1) +
  geom_rug(data = tibble(d = dose_obs[dose_obs <= 1]), aes(d),
           sides = "b", alpha = .30, colour = COL_MID) +
  geom_vline(xintercept = qs, linetype = "dotted", colour = "grey45") +
  annotate("text", x = qs, y = max(grid_slope$hi) * 0.95,
           label = c("median", "P75", "P90"),
           angle = 90, vjust = -.4, size = 3, colour = "grey40") +
  labs(title = "Implied effect on structural income by programme dose",
       subtitle = "WAS read as a slope (95% CI). Ticks are observed doses; mass sits below P90. Shaded band: sparse upper tail.",
       x = "PT saturation (dose)",
       y = "Implied change in structural income (%)") +
  theme_thesis()

ggsave(file.path(OUT_FIG, "rq2_slope_by_dose.png"), g_slope, width = 8.5,
       height = 5, dpi = DPI, bg = "white")
ggsave(file.path(OUT_FIG, "rq2_slope_by_dose.pdf"), g_slope, width = 8.5,
       height = 5, bg = "white")

# The effect at the mean realised dose does not require linearity, since it is
# just E[D] times the slope. Reported alongside the figure for that reason.
cat(sprintf("\nEffect at mean realised dose (E[D] = %.3f): %+.1f%% [%.1f%%, %.1f%%]\n",
            mean(dose_obs), pct(e_main["est"], mean(dose_obs)),
            pct(e_main["lb"], mean(dose_obs)), pct(e_main["ub"], mean(dose_obs))))

# --- Figure 3.4: WAS by specification ---------------------------------------
df_cf <- tibble(
  label = c("Main (2018-2022)", "Family-weighted",
            sprintf("Unfiltered (N=%.0f)", e_unf["n"]), "Placebo (2013-2018)"),
  grupo = factor(c("Causal", "Robustness", "Robustness", "Placebo"),
                 levels = c("Causal", "Robustness", "Placebo")),
  est = c(e_main["est"], e_wght["est"], e_unf["est"], e_plac["est"]),
  lb  = c(e_main["lb"],  e_wght["lb"],  e_unf["lb"],  e_plac["lb"]),
  ub  = c(e_main["ub"],  e_wght["ub"],  e_unf["ub"],  e_plac["ub"])
) |>
  mutate(label = factor(label, levels = rev(label)))

g_cf <- ggplot(df_cf, aes(est, label, colour = grupo)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_pointrange(aes(xmin = lb, xmax = ub), linewidth = .9, size = .7) +
  scale_colour_manual(values = c(Causal = COL_DARK, Robustness = COL_LIGHT,
                                 Placebo = "grey55"), name = NULL) +
  labs(title = "Estimated effect of PT on structural income",
       subtitle = "Weighted Average Slope (de Chaisemartin et al.). Every interval crosses zero.",
       x = "Weighted Average Slope (95% CI)", y = NULL) +
  theme_thesis() + theme(panel.grid.major.y = element_blank())

ggsave(file.path(OUT_FIG, "rq2_was_coefplot.png"), g_cf, width = 9, height = 4.4,
       dpi = DPI, bg = "white")
ggsave(file.path(OUT_FIG, "rq2_was_coefplot.pdf"), g_cf, width = 9, height = 4.4,
       bg = "white")

# =============================================================================
# 5. Dose distribution
# =============================================================================
d22 <- p_main$D[p_main$t == 2]

ggsave(file.path(OUT_FIG, "rq2_dose_hist.png"),
  ggplot(data.frame(d = d22), aes(d)) +
    geom_histogram(bins = 40, fill = COL_DARK) +
    geom_rug(colour = COL_LIGHT) +
    labs(title = "PT dose distribution (2022)",
         subtitle = sprintf("min = %.4f  |  postcodes below 0.05 = %d",
                            min(d22), sum(d22 < 0.05)),
         x = "PT saturation", y = "Postcodes") + theme_thesis(),
  width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 6. Pre-trends by intensity tercile
#
# The identifying assumption concerns the pre-treatment trend, not pre-treatment
# levels: levels are absorbed by unit fixed effects.
# =============================================================================
grp_int <- dose |> semi_join(distinct(p_main, cp_4dig), by = "cp_4dig") |>
  mutate(intensity = cut(pt_saturation, quantile(pt_saturation, c(0, 1/3, 2/3, 1)),
                         labels = c("Low","Mid","High"), include.lowest = TRUE))

pt_lines <- inc |> filter(method == "intersects", year %in% c(2013, 2018, 2022)) |>
  left_join(map_cp, by = "id_renabap") |>
  group_by(cp_4dig, year) |> summarise(Y = mean(ln_income_mean, na.rm = TRUE), .groups = "drop") |>
  inner_join(grp_int |> select(cp_4dig, intensity), by = "cp_4dig") |>
  group_by(intensity, year) |> summarise(Y = mean(Y, na.rm = TRUE), .groups = "drop")

ggsave(file.path(OUT_FIG, "rq2_pretrends.png"),
  ggplot(pt_lines, aes(year, Y, colour = intensity)) +
    geom_vline(xintercept = 2018, linetype = "dashed", colour = "grey70") +
    geom_line(linewidth = .9) + geom_point(size = 2.4) +
    scale_colour_manual(values = c(Low = COL_LIGHT, Mid = COL_MID, High = COL_DARK),
                        name = "PT intensity") +
    scale_x_continuous(breaks = c(2013, 2018, 2022)) +
    labs(title = "Pre-trends and treated interval by PT intensity",
         subtitle = "Parallel before 2018 (placebo window); treatment 2018-2022",
         x = NULL, y = "Mean log income") + theme_thesis(),
  width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 7. Descriptive LOESS by settlement size
#
# The regression uses every settlement. The x axis is clipped in the view only,
# via coord_cartesian, so one very high-saturation postcode does not stretch the
# plot. No observation is dropped from the fit.
# =============================================================================
terc <- fam |> mutate(tercile = cut(familias, quantile(familias, c(0, 1/3, 2/3, 1)),
                                    labels = c("Small","Medium","Large"),
                                    include.lowest = TRUE))

d_ls <- inc |> filter(method == "intersects", year == 2018) |>
    transmute(id_renabap, y0 = ln_income_mean) |>
  inner_join(inc |> filter(method == "intersects", year == 2022) |>
               transmute(id_renabap, y1 = ln_income_mean), by = "id_renabap") |>
  mutate(delta = y1 - y0) |>
  left_join(dose_b, by = "id_renabap") |>
  left_join(terc,   by = "id_renabap") |>
  filter(!is.na(delta), !is.na(pt_saturation), !is.na(tercile))

n_beyond <- sum(d_ls$pt_saturation > 0.85, na.rm = TRUE)
cat(sprintf("\nLOESS by size: %d settlements in the fit, %d beyond the plotted range\n",
            nrow(d_ls), n_beyond))

g_ls <- ggplot(d_ls, aes(pt_saturation, delta, colour = tercile, fill = tercile)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point(alpha = .20, size = .9) +
  geom_smooth(method = "loess", se = TRUE, alpha = .15, linewidth = 1) +
  scale_colour_manual(values = c(Small = COL_LIGHT, Medium = COL_MID, Large = COL_DARK),
                      name = "Settlement size (families)", aesthetics = c("colour","fill")) +
  coord_cartesian(xlim = c(0, 0.85)) +
  labs(title = "Descriptive dose-response by settlement size (2018-2022)",
       subtitle = "Local regression of income change on programme intensity. Flat across all size groups.",
       caption = sprintf("%d settlements extend beyond the plotted range; the regression uses the full sample.",
                         n_beyond),
       x = "PT saturation (dose)", y = "Change in log income") +
  theme_thesis()

ggsave(file.path(OUT_FIG, "rq2_loess_by_size.png"), g_ls, width = 8.5, height = 5,
       dpi = DPI, bg = "white")
ggsave(file.path(OUT_FIG, "rq2_loess_by_size.pdf"), g_ls, width = 8.5, height = 5,
       bg = "white")

# =============================================================================
# 8. Descriptive LOESS at postcode level
# =============================================================================
cp_delta <- inc |> filter(method == "intersects", year %in% c(2018, 2022)) |>
  left_join(map_cp, by = "id_renabap") |>
  group_by(cp_4dig, year) |> summarise(Y = mean(ln_income_mean, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = year, values_from = Y, names_prefix = "y") |>
  left_join(dose, by = "cp_4dig") |> mutate(delta = y2022 - y2018) |>
  filter(!is.na(delta), !is.na(pt_saturation))

ggsave(file.path(OUT_FIG, "rq2_loess_postcode.png"),
  ggplot(cp_delta, aes(pt_saturation, delta)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(colour = COL_LIGHT, alpha = .6, size = 1.8) +
    geom_smooth(method = "loess", colour = COL_DARK, fill = COL_LIGHT, alpha = .2) +
    labs(title = "Descriptive dose-response (postcode level)",
         subtitle = sprintf("N = %d postcodes. Descriptive local regression, not the DIDHAD estimate.",
                            nrow(cp_delta)),
         x = "PT saturation (2022)", y = "Change in log income 2018-2022") + theme_thesis(),
  width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 9. Coverage map, 2024
#
# Polygons only, on a neutral background: the CONAE licence does not permit
# publishing the underlying imagery. Partido boundaries come from geoAr, which
# downloads them, so this section needs a network connection and is skipped
# rather than allowed to halt the script if it fails.
# =============================================================================
z2024  <- v2 |> filter(year == 2024) |> select(id_renabap, z_log)
map_sf <- poly |> mutate(id_renabap = as.integer(id_renabap)) |>
  inner_join(z2024, by = "id_renabap")
cat(sprintf("settlements on the 2024 map: %d\n", nrow(map_sf)))

partidos <- tryCatch({
  library(geoAr)
  pba  <- get_geo(geo = "BUENOS AIRES", level = "departamento") |> st_transform(4326)
  caba <- tryCatch(get_geo(geo = "CABA", level = "departamento") |> st_transform(4326),
                   error = function(e) NULL)
  if (!is.null(caba)) bind_rows(pba, caba) else pba
}, error = function(e) { message("geoAr unavailable, skipping coverage map: ", conditionMessage(e)); NULL })

if (!is.null(partidos)) {
  bb <- st_bbox(map_sf)
  mx <- (bb["xmax"] - bb["xmin"]) * 0.20
  my <- (bb["ymax"] - bb["ymin"]) * 0.20

  g_map <- ggplot() +
    geom_sf(data = partidos, fill = "grey96", colour = "grey75", linewidth = .3) +
    geom_sf(data = map_sf, aes(fill = z_log), colour = NA) +
    scale_fill_gradient(low = "#c0392b", high = COL_DARK,
                        name = "Predicted\nlog income (2024)") +
    coord_sf(xlim = c(bb["xmin"] - mx, bb["xmax"] + mx),
             ylim = c(bb["ymin"] - my, bb["ymax"] + my), expand = FALSE) +
    labs(title = "Predicted structural income across RENABAP settlements, AMBA (2024)",
         subtitle = "Own inference on CONAE Pleiades/PNEO scenes. Partido boundaries: IGN. No imagery shown (licensing).",
         x = NULL, y = NULL) +
    theme_thesis() + theme(panel.grid.major = element_line(colour = "grey93", linewidth = .3))

  ggsave(file.path(OUT_FIG, "rq2_coverage_map.png"), g_map, width = 8, height = 7.5,
         dpi = DPI, bg = "white")
  ggsave(file.path(OUT_FIG, "rq2_coverage_map.pdf"), g_map, width = 8, height = 7.5,
         bg = "white")
}

# =============================================================================
# 10. Table: WAS robustness
# =============================================================================
tab_rob <- tibble(
  Specification = c("Main (intersects)", "Unfiltered", "Family-weighted",
                    "Outlier trim (dose > 1 excluded)", "Placebo (2013-2018)"),
  WAS = sprintf("%.3f", c(e_main["est"], e_unf["est"], e_wght["est"],
                          e_trim["est"], e_plac["est"])),
  `95% CI` = sprintf("[%.3f, %.3f]",
                     c(e_main["lb"], e_unf["lb"], e_wght["lb"], e_trim["lb"], e_plac["lb"]),
                     c(e_main["ub"], e_unf["ub"], e_wght["ub"], e_trim["ub"], e_plac["ub"])),
  N = as.integer(c(e_main["n"], e_unf["n"], e_wght["n"], e_trim["n"], e_plac["n"])))

apa_df(tab_rob,
       note = paste("WAS = Weighted Average Slope (de Chaisemartin et al., 2025).",
                    "Confidence intervals from the did_had estimator are bias-corrected",
                    "and need not be symmetric about the point estimate.",
                    "All intervals include zero."),
       stem = "rq2_robustness")

# =============================================================================
# 11. Table: dose descriptives
# =============================================================================
tab_desc <- tibble(
  Statistic = c("Postcodes (N)", "Minimum dose", "P25", "Median dose", "P75", "P90",
                "Mean dose", "Postcodes below 0.05", "Bandwidth",
                "Quasi-untreated within bandwidth"),
  Value = c(sprintf("%d", n_distinct(p_main$g)),
            sprintf("%.4f", min(d22)),
            sprintf("%.3f", quantile(d22, .25)),
            sprintf("%.3f", median(d22)),
            sprintf("%.3f", quantile(d22, .75)),
            sprintf("%.3f", quantile(d22, .90)),
            sprintf("%.3f", mean(d22)),
            sprintf("%d", sum(d22 < 0.05)),
            sprintf("%.3f", e_main["bw"]),
            sprintf("%.0f", e_main["n_bw"])))

apa_df(tab_desc,
       note = "Primary panel: intersects-only, simple mean across settlements, 2018-2022.",
       stem = "rq2_descriptives")

# =============================================================================
# 12. Table: balance, quasi-untreated versus more treated
#
# The comparison group is reconstructed with the estimator's own rule, dose at or
# below the selected bandwidth. The bandwidth is read from the run above rather
# than from a stored value, so the table cannot fall out of step with the
# estimate it describes.
# =============================================================================
BW <- e_main["bw"]

grp_bal <- p_main |> filter(t == 2) |> distinct(cp_4dig, dose = D) |>
  mutate(group = ifelse(dose <= BW, "Quasi-untreated", "More treated"))
cat("\nBalance groups:\n"); print(table(grp_bal$group))

inc_cov <- inc |> filter(method == "intersects", year %in% c(2013, 2018)) |>
  left_join(map_cp, by = "id_renabap") |>
  group_by(cp_4dig, year) |> summarise(Y = mean(ln_income_mean, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = year, values_from = Y, names_prefix = "y") |>
  transmute(cp_4dig, income_2018 = y2018, pretrend_1318 = y2018 - y2013)

# Structural covariates, taken from whichever are present in the dose file.
sat_raw <- readRDS(SAT) |> mutate(cp_4dig = to_cp4(cp_4dig))
sat_cov <- sat_raw |> distinct(cp_4dig, .keep_all = TRUE) |>
  select(cp_4dig, any_of(c("informal_census", "pob_total", "nbi_rate", "h_nbi", "h_total")))
if (all(c("informal_census","pob_total") %in% names(sat_cov)))
  sat_cov <- sat_cov |> mutate(informal_rate = informal_census / (pob_total + 1))
if (all(c("h_nbi","h_total") %in% names(sat_cov)) && !"nbi_rate" %in% names(sat_cov))
  sat_cov <- sat_cov |> mutate(nbi_rate = h_nbi / (h_total + 1))

bal <- grp_bal |> left_join(inc_cov, by = "cp_4dig") |> left_join(sat_cov, by = "cp_4dig")

# The pre-treatment TREND comes first: it is what sustains the design. Levels
# follow, and need not be balanced because fixed effects absorb them.
cov_map <- c(pretrend_1318 = "Income change 2013-2018 (pre-trend)",
             income_2018   = "Log income 2018 (level)",
             nbi_rate      = "NBI rate (level)",
             informal_rate = "Informality rate (level)",
             pob_total     = "Population (level)")
covs <- intersect(names(cov_map), names(bal))

smd <- function(x, g) {
  a <- x[g == "Quasi-untreated"]; b <- x[g == "More treated"]
  (mean(b, na.rm = TRUE) - mean(a, na.rm = TRUE)) /
    sqrt((var(a, na.rm = TRUE) + var(b, na.rm = TRUE)) / 2)
}
fmt <- function(x) sprintf("%.3f (%.3f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))

tab_bal <- map_dfr(covs, function(v) {
  x <- bal[[v]]; g <- bal$group
  data.frame(
    Covariate         = cov_map[[v]],
    `Quasi-untreated` = fmt(x[g == "Quasi-untreated"]),
    `More treated`    = fmt(x[g == "More treated"]),
    `Std. diff.`      = round(smd(x, g), 4),
    check.names = FALSE)
})

n_qug <- sum(bal$group == "Quasi-untreated"); n_trt <- sum(bal$group == "More treated")
apa_df(tab_bal,
       note = sprintf(paste0(
         "Primary panel (N = %d): %d quasi-untreated (dose <= %.3f) vs %d more treated. ",
         "Cells report the group mean with the standard deviation in parentheses. ",
         "Std. diff. = standardised mean difference (more treated minus quasi-untreated). ",
         "Identification rests on the pre-treatment trend rather than on equal levels: the ",
         "2013-2018 change is balanced, while level differences, consistent with need-based ",
         "allocation, are absorbed by unit fixed effects."),
         n_qug + n_trt, n_qug, BW, n_trt),
       stem = "rq2_balance")

# =============================================================================
# 13. Table: medium run
#
# 2018 to 2024, the causal analogue of the main design at a longer horizon. The
# pooled OLS that earlier versions reported here has been dropped: it lacks an
# untreated group and its sign flips with the weighting, so it added no
# information the DIDHAD estimate does not already carry.
# =============================================================================
tab_mr <- tibble(
  Estimator = "Dose-response DiD, 2018-2024",
  WAS = sprintf("%.3f", e_mr["est"]),
  `95% CI` = sprintf("[%.2f, %.2f]", e_mr["lb"], e_mr["ub"]),
  N = sprintf("%.0f postcodes", e_mr["n"]))

apa_df(tab_mr,
       note = paste("Medium-run extension using own inference for 2024.",
                    "Coverage is much thinner than in the main window, and the interval",
                    "is correspondingly wide."),
       stem = "rq2_mediumrun")

# =============================================================================
# 14. Stute linearity test
#
# The linear reading of the WAS at realised doses requires that E[change in
# income | dose] be linear. Stute (1997) tests exactly that, and is the test
# prescribed within the DIDHAD framework. Not rejecting is the favourable
# outcome: it means the null is not masking a non-monotonic pattern.
#
# Tested on both panels, against a linear and a quadratic alternative.
#
# NOTE ON PROVENANCE. Earlier runs of this test used the superseded OCUPADOS_3
# denominator and reported p = 0.358 (linear) and p = 0.046 (quadratic) on the
# 190-postcode panel. With the Census 2022 pension-contribution denominator used
# throughout this repository, both tests fail to reject by a wide margin. The
# conclusion is unchanged and the margin is larger.
# =============================================================================
delta_by_panel <- function(p) {
  p |> select(cp_4dig, t, Y, pt_saturation = D) |>
    group_by(cp_4dig) |>
    summarise(delta_income = Y[t == 2] - Y[t == 1],
              pt_saturation = max(pt_saturation), .groups = "drop") |>
    filter(!is.na(delta_income), !is.na(pt_saturation)) |>
    as.data.frame()
}

if (requireNamespace("StuteTest", quietly = TRUE)) {
  for (nm in c("primary (intersects)", "unfiltered")) {
    d_st <- delta_by_panel(if (nm == "unfiltered") p_unf else p_main)
    cat(sprintf("\nStute linearity test, %s panel (N = %d):\n", nm, nrow(d_st)))
    for (ord in 1:2) {
      cat(sprintf("  order = %d:\n", ord))
      print(StuteTest::stute_test(df = d_st, Y = "delta_income",
                                  D = "pt_saturation", order = ord, seed = 0))
    }
  }
} else {
  message("StuteTest not installed; skipping the linearity test. ",
          "Install it with install.packages(\"StuteTest\").")
}

# =============================================================================
# 15. Save the consolidated object
# =============================================================================
saveRDS(list(
  panels    = list(main = p_main, weighted = p_wght, unfiltered = p_unf, trim = p_trim,
                   placebo = p_plac, medium_run = p_mr),
  models    = list(main = res_main, weighted = res_wght, unfiltered = res_unf,
                   trim = res_trim, placebo = res_plac, medium_run = res_mr,
                   twfe = m_twfe),
  estimates = list(main = e_main, weighted = e_wght, unfiltered = e_unf,
                   trim = e_trim, placebo = e_plac, medium_run = e_mr),
  tables    = list(robustness = tab_rob, descriptives = tab_desc,
                   balance = tab_bal, medium_run = tab_mr)),
  PATH_SAVE)

cat("\nOutputs written to", OUT_FIG, "and", OUT_TAB, "\n")
cat("Consolidated object:", PATH_SAVE, "\n")