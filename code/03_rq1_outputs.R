# =============================================================================
# rq1_outputs.R
#
# RQ1: allocation of Potenciar Trabajo across the 134 partidos of Buenos Aires
# Province. Estimates the assignment models and produces every RQ1 exhibit.
#
# Run from the repository root (open the .Rproj so the working directory is set).
# All paths below are relative to that root.
#
# Standard errors are heteroskedasticity-robust throughout: the design is a
# cross-section with one observation per district.
#
# Produces:
#   outputs/tables/rq1_tableA.{png,docx}          main specifications (1)-(5)
#   outputs/tables/rq1_tableB.{png,docx}          robustness
#   outputs/tables/rq1_table_departure.{png,docx} Table 3.2a
#   outputs/figures/rq1_fig31_departure.png       Figure 3.1, 45-degree panels
#   outputs/figures/rq1_fig32a_funnel.png         Figure 3.2a, funnel
#   outputs/figures/rq1_fig32b_coefplot.png       Figure 3.2b, coefficient plot
#   data/rq1_final.rds                            consolidated object
# =============================================================================

library(fixest); library(modelsummary); library(flextable)
library(ggplot2); library(broom); library(dplyr); library(stringi); library(scales)
library(tibble); library(patchwork)

# ---- Paths ------------------------------------------------------------------
PATH_REG     <- "data/rq1_regresion_asignacion.rds"
PATH_RAND    <- "data/randazzo_2017_senador.rds"
PATH_COOPS   <- "data/cooperativas_deep_geo_final.rds"
PATH_RENATEP <- "data/renatep_pba_partido.rds"
PATH_SAVE    <- "data/rq1_final.rds"
OUT_FIG      <- "outputs/figures"
OUT_TAB      <- "outputs/tables"
for (d in c(OUT_FIG, OUT_TAB)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# ---- District-name harmonisation -------------------------------------------
# Cooperative and electoral sources spell partido names inconsistently. These
# aliases map every variant onto the key used in the regression frame.
norm <- function(x) toupper(stri_trans_general(x, "Latin-ASCII")) |> trimws()
aliases <- c(
  "CANUELAS"                           = "CAA'UELAS",
  "CORONEL DE MARINA LEONARDO ROSALES" = "CORONEL DE MARINA L. ROSALES",
  "CORONEL ROSALES"                    = "CORONEL DE MARINA L. ROSALES",
  "GENERAL JUAN MADARIAGA"             = "GENERAL MADARIAGA",
  "NUEVE DE JULIO"                     = "9 DE JULIO",
  "GONZALES CHAVES"                    = "ADOLFO GONZALES CHAVES",
  "CORONEL BRANDSEN"                   = "BRANDSEN",
  "DE LA COSTA"                        = "LA COSTA",
  "JOSE CLEMENTE PAZ"                  = "JOSE C. PAZ")
fix_key <- function(k) ifelse(k %in% names(aliases), aliases[k], k)
clean_coop_muni <- function(x) { x <- norm(x); x <- sub("\\s*\\(.*\\)\\s*$", "", x); trimws(x) }

# ---- House style ------------------------------------------------------------
COL_DARK <- "#1B3A5C"; COL_LIGHT <- "#5B9BD5"; DPI <- 300
STARS <- c("*" = .05, "**" = .01, "***" = .001)
CM <- c(
  "log_dens_coops_pre" = "Log cooperative density (pre-2019)",
  "log_dens_coops_pe"  = "Log cooperative density (pre-2016)",
  "log(coops_pre + 1)" = "Log cooperatives (count, pre-2019)",
  "nbi_pct"            = "NBI (%)",
  "log_pop"            = "Log population",
  "pct_fdt_2019"       = "FdT vote share 2019",
  "margen_fdt_2019"    = "FdT margin 2019",
  "fdt_perdio_2019"    = "FdT lost 2019",
  "randazzo_2017"      = "Randazzo/FJ vote 2017",
  "tasa_informal"      = "Informality rate 2022",
  "(Intercept)"        = "Constant")
NOTE_SE <- "Heteroskedasticity-robust standard errors in parentheses."

make_apa <- function(models, note, stem) {
  ft <- modelsummary(models, coef_map = CM, gof_map = c("nobs","r.squared"),
                     stars = STARS, notes = note, output = "flextable")
  ft <- flextable::autofit(flextable::theme_apa(ft))
  flextable::save_as_image(ft, path = file.path(OUT_TAB, paste0(stem, ".png")), res = DPI)
  flextable::save_as_docx(ft, path = file.path(OUT_TAB, paste0(stem, ".docx")))
  ft
}

theme_econ <- function() theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey91", linewidth = .3),
    axis.line   = element_line(colour = "grey65", linewidth = .35),
    axis.ticks  = element_line(colour = "grey80", linewidth = .3),
    axis.ticks.length = unit(2.5, "pt"),
    plot.title  = element_text(face = "bold", size = 12, colour = COL_DARK),
    axis.title  = element_text(colour = "grey35", size = 10),
    axis.text   = element_text(colour = "grey45", size = 9),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(10, 14, 8, 10))

# =============================================================================
# 1. Load and assemble the estimation frame
# =============================================================================
obj  <- readRDS(PATH_REG); df <- obj$df
rand <- readRDS(PATH_RAND)
coops_raw <- tibble::as_tibble(readRDS(PATH_COOPS))

# Randazzo 2017: an electoral control orthogonal to the 2019 FdT measures.
df <- df |>
  left_join(rand |> select(key, randazzo_2017), by = "key") |>
  mutate(randazzo_2017 = coalesce(randazzo_2017, 0))

# Cooperatives registered before the December 2016 Social Emergency Law. Used as
# an anti-anticipation check: these cannot have formed in response to PT.
pe <- coops_raw |>
  filter(pre_emergency, norm(provincia) == "BUENOS AIRES") |>
  mutate(key = fix_key(clean_coop_muni(partido_depto)),
         key = ifelse(key == "LEZAMA", "CHASCOMUS", key)) |>
  count(key, name = "n_pe")

df <- df |>
  left_join(pe, by = "key") |>
  mutate(n_pe = coalesce(n_pe, 0L),
         log_dens_coops_pe = log(n_pe / poblacion * 1e5 + 1))

# Halt before generating anything if the frame is not what the analysis assumes.
# N = 134: Lezama is folded into Chascomus, since the pre-treatment data predate
# the administrative separation.
stopifnot(nrow(df) == 134,
          all(df$pt > 0),
          sum(is.na(df$randazzo_2017)) == 0,
          sum(df$n_pe) > 1000,
          length(setdiff(pe$key, df$key)) == 0)
cat(sprintf("df: %d partidos | coops pre-2019: %d | pre-2016: %d\n",
            nrow(df), sum(df$coops_pre), sum(df$n_pe)))

# =============================================================================
# 2. Models
# =============================================================================
FDT <- "pct_fdt_2019 + margen_fdt_2019 + fdt_perdio_2019"
f <- function(rhs, data = df) feols(as.formula(paste("log_pt_pc ~", rhs)),
                                    data = data, vcov = "hetero")

m_base <- f("log_dens_coops_pre")
m1     <- f("log_dens_coops_pre + nbi_pct + log_pop")
m2     <- f("log_dens_coops_pre + nbi_pct + log_pop + pct_fdt_2019")
m3     <- f("log_dens_coops_pre + nbi_pct + log_pop + pct_fdt_2019 + margen_fdt_2019")
m4     <- f(paste("log_dens_coops_pre + nbi_pct + log_pop +", FDT))
m4b    <- f(paste("log_dens_coops_pre + nbi_pct + log_pop +", FDT, "+ tasa_informal"))
m4_rand    <- f(paste("log_dens_coops_pre + nbi_pct + log_pop +", FDT, "+ randazzo_2017"))
m4_rand_nc <- f(paste("log_dens_coops_pre + nbi_pct + log_pop +", FDT, "+ randazzo_2017"),
                data = df |> filter(key != "CHIVILCOY"))
m4_pe  <- f(paste("log_dens_coops_pe + nbi_pct + log_pop +", FDT))
m4_counts <- feols(as.formula(paste("log(pt) ~ log(coops_pre + 1) + nbi_pct + log_pop +", FDT)),
                   data = df, vcov = "hetero")

models <- list(m_base = m_base, m1 = m1, m2 = m2, m3 = m3, m4 = m4, m4b = m4b,
               m4_rand = m4_rand, m4_rand_nc = m4_rand_nc,
               m4_pe = m4_pe, m4_counts = m4_counts)

cat("\n-- Anti-anticipation: cooperatives pre-2019 vs pre-2016 --\n")
print(etable(m4, m4_pe, headers = c("pre-PT 2019","pre-emerg 2016"),
             keep = "coops|nbi", digits = 3))
cat("\n-- Randazzo, with and without Chivilcoy --\n")
print(etable(m4_rand, m4_rand_nc, headers = c("Me4+Rand","without Chivilcoy"),
             keep = "randazzo", digits = 3))

# =============================================================================
# 3. Tables
# =============================================================================
make_apa(list("(1)"=m_base,"(2)"=m1,"(3)"=m2,"(4)"=m3,"(5)"=m4),
         note = NOTE_SE, stem = "rq1_tableA")

make_apa(list("A (Me4)"=m4, "B (+ inform.)"=m4b, "C (+ Randazzo)"=m4_rand,
              "D (pre-2016)"=m4_pe, "E (counts)"=m4_counts),
         note = c(NOTE_SE,
                  "C: Randazzo 2017 - independent electoral null, orthogonal to coops.",
                  "D: cooperatives registered before Dec-2016 Social Emergency Law (anti-anticipation).",
                  "E: outcome in counts, population as free control."),
         stem = "rq1_tableB")

# =============================================================================
# 4. Departure from need (Table 3.2a)
#
# Departure = 1 - share of the dispersion in log PT that covaries with the log
# need base. Computed for two definitions of need.
# =============================================================================
d_dep <- df |> filter(pt > 0, informal > 0, nbi_pct > 0, poblacion > 0)
y <- log(d_dep$pt); V <- var(y)
disc_inf <- 1 - cov(log(d_dep$informal), y) / V
disc_nbi <- 1 - cov(log(d_dep$nbi_pct / 100 * d_dep$poblacion), y) / V
cat(sprintf("\nDeparture from need | N = %d | informality: %.3f | NBI: %.3f\n",
            nrow(d_dep), disc_inf, disc_nbi))

departure <- data.frame(
  `Need definition` = c("Census informality (target population)",
                        "Unsatisfied basic needs (NBI)"),
  `Share tracking need` = sprintf("%.0f%%", 100 * c(1 - disc_inf, 1 - disc_nbi)),
  `Departure from need` = sprintf("%.0f%%", 100 * c(disc_inf, disc_nbi)),
  check.names = FALSE)

ft_dep <- flextable::flextable(departure) |>
  flextable::theme_apa() |>
  flextable::add_footer_lines(sprintf(
    "N = %d districts. Departure = 1 - share of PT dispersion covarying with the need base.",
    nrow(d_dep))) |>
  flextable::autofit()
flextable::save_as_image(ft_dep, path = file.path(OUT_TAB, "rq1_table_departure.png"), res = DPI)
flextable::save_as_docx(ft_dep, path = file.path(OUT_TAB, "rq1_table_departure.docx"))

# =============================================================================
# 5. Figure 3.1: departure from proportional allocation
#
# Each district's share of PT beneficiaries against its share of need. The
# 45-degree line is proportional allocation; dispersion around it is the
# departure quantified in Table 3.2a. Panel titles read the computed departure
# figures rather than restating them, so figure and table cannot diverge.
# =============================================================================
d45 <- df |>
  mutate(pop_nbi = nbi_pct / 100 * poblacion,
         sh_pt   = pt / sum(pt),
         sh_inf  = informal / sum(informal),
         sh_nbi  = pop_nbi / sum(pop_nbi))

top <- max(c(d45$sh_pt, d45$sh_inf, d45$sh_nbi)) * 1.03

panel_45 <- function(xvar, xlab, title) {
  ggplot(d45, aes(.data[[xvar]], sh_pt)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey55", linewidth = .5) +
    geom_point(colour = COL_DARK, alpha = .5, size = 1.7, stroke = 0) +
    annotate("text", x = top * 0.82, y = top * 0.79, label = "45\u00b0: proportional",
             colour = "grey55", size = 2.7, hjust = 0, fontface = "italic") +
    coord_cartesian(xlim = c(0, top), ylim = c(0, top), expand = FALSE) +
    scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0.01, 0.04))) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                       expand = expansion(mult = c(0.01, 0.04))) +
    labs(title = title, x = xlab, y = "Share of PT beneficiaries") +
    theme_econ()
}

pA <- panel_45("sh_inf", "Share of informal workers",
               sprintf("A. Need: informality (%.0f%% departure)", 100 * disc_inf))
pB <- panel_45("sh_nbi", "Share of NBI population",
               sprintf("B. Need: unsatisfied basic needs (%.0f%% departure)", 100 * disc_nbi))

fig31 <- (pA | pB) +
  plot_annotation(
    title = "Departure from proportional allocation across 134 districts",
    caption = "Each point is a district. The dashed 45-degree line is allocation proportional to need; dispersion around it is discretionary.",
    theme = theme(
      plot.title   = element_text(face = "bold", size = 13, colour = COL_DARK),
      plot.caption = element_text(colour = "grey45", size = 8.5, hjust = 0,
                                  margin = margin(t = 8))))

ggsave(file.path(OUT_FIG, "rq1_fig31_departure.png"), fig31,
       width = 11, height = 5.2, dpi = DPI, bg = "white")

# =============================================================================
# 6. Figure 3.2a: the popular-economy funnel
#
# Descriptive only. RENATEP is an administrative registry endogenous to PT:
# registration grew because of the programme, so this illustrates scale, it does
# not identify anything.
# =============================================================================
espurios <- c("Ciudad de Buenos Aires","El Soberbio","Jacinto Arauz",
              "Las Rosas","Los Molles","Posadas","San Javier")

renatep_total <- readRDS(PATH_RENATEP) |>
  tibble::as_tibble() |>
  filter(provincia == "Buenos Aires", !municipio %in% espurios) |>
  summarise(r = sum(renatep, na.rm = TRUE)) |>
  pull(r)

n_informal <- sum(df$informal)
n_pt       <- sum(df$pt)

funnel <- tibble::tibble(
  stage = factor(c("Informal workers","RENATEP registered","PT beneficiaries"),
                 levels = c("Informal workers","RENATEP registered","PT beneficiaries")),
  n = c(n_informal, renatep_total, n_pt)) |>
  mutate(rate = n / lag(n),
         lbl = scales::comma(n, accuracy = 1),
         rate_lbl = ifelse(is.na(rate), NA, sprintf("%.0f%%", rate * 100)))

cat(sprintf("\nFunnel | informal: %s | RENATEP: %s | PT: %s\n",
            scales::comma(n_informal), scales::comma(renatep_total), scales::comma(n_pt)))
cat(sprintf("Attrition | informal->RENATEP %.0f%% | RENATEP->PT %.0f%%\n",
            funnel$rate[2] * 100, funnel$rate[3] * 100))

p_funnel <- ggplot(funnel, aes(stage, n)) +
  geom_col(width = 0.62, fill = COL_DARK) +
  geom_text(aes(label = lbl), vjust = -0.6, colour = COL_DARK, fontface = "bold", size = 4.3) +
  geom_text(aes(label = rate_lbl), vjust = 1.8, colour = "white", size = 4, na.rm = TRUE) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = NULL,
       title = "The popular-economy funnel in Buenos Aires Province",
       caption = "RENATEP is an administrative registry endogenous to PT; the funnel is descriptive, not causal.") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.4),
        axis.text.x = element_text(colour = "grey25", face = "bold"),
        axis.text.y = element_text(colour = "grey45"),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title.position = "plot",
        plot.title = element_text(hjust = 0, face = "bold", size = 15, colour = COL_DARK),
        plot.caption = element_text(hjust = 0, colour = "grey45", size = 9, margin = margin(t = 10)),
        plot.margin = margin(16, 20, 12, 12))
ggsave(file.path(OUT_FIG, "rq1_fig32a_funnel.png"), p_funnel,
       width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 7. Figure 3.2b: coefficient plot
# =============================================================================
coef_df <- broom::tidy(m4_rand, conf.int = TRUE) |>
  filter(term != "(Intercept)") |>
  mutate(label = ifelse(is.na(CM[term]), term, CM[term]),
         sig = ifelse(conf.low > 0 | conf.high < 0, "Bounded from zero", "Crosses zero"))

p_coef <- ggplot(coef_df, aes(estimate, reorder(label, estimate), colour = sig)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.5, linetype = "dashed") +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), linewidth = 0.7, size = 0.55, fatten = 3) +
  scale_colour_manual(values = c("Bounded from zero" = COL_DARK, "Crosses zero" = COL_LIGHT),
                      name = NULL) +
  labs(x = "Coefficient (95% CI)", y = NULL,
       title = "Determinants of PT intensity (per capita, log)") +
  theme_minimal(base_size = 13) +
  theme(panel.grid.major = element_line(colour = "grey92", linewidth = 0.4),
        panel.grid.minor = element_blank(),
        axis.text = element_text(colour = "grey45"), axis.title = element_text(colour = "grey35"),
        axis.ticks = element_blank(),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        legend.position = "bottom", legend.text = element_text(colour = "grey35"),
        plot.title.position = "panel",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 15, colour = COL_DARK),
        plot.margin = margin(16, 20, 12, 12))
ggsave(file.path(OUT_FIG, "rq1_fig32b_coefplot.png"), p_coef,
       width = 8, height = 5, dpi = DPI, bg = "white")

# =============================================================================
# 8. Save the consolidated object
# =============================================================================
saveRDS(list(df = df, funnel = funnel, departure = departure, models = models),
        PATH_SAVE)
cat("\nOutputs written to", OUT_FIG, "and", OUT_TAB, "\n")

# =============================================================================
# 9. Diagnostics
#
# Console output only, no files. Three questions:
#   (a) are the three FdT measures jointly significant, and are they separately
#       identified?
#   (b) does cooperative density move across specifications?
#   (c) what magnitude does each coefficient imply over its interquartile range?
#
# Coefficients are read from the fitted models rather than typed in, so these
# numbers cannot drift away from the tables above.
# =============================================================================
FDT_VARS <- c("pct_fdt_2019", "margen_fdt_2019", "fdt_perdio_2019")

# (a) Joint Wald test, built by hand on the model's robust vcov.
b <- coef(m4); Vb <- vcov(m4)
stopifnot(all(FDT_VARS %in% names(b)))
idx <- match(FDT_VARS, names(b))
R   <- matrix(0, nrow = length(idx), ncol = length(b)); R[cbind(seq_along(idx), idx)] <- 1
Rb  <- R %*% b
RVR <- R %*% Vb %*% t(R)

W   <- as.numeric(t(Rb) %*% solve(RVR) %*% Rb)   # chi2(3)
q   <- length(idx); k <- length(b); n <- nobs(m4)
Fst <- W / q
cat("\n=== Joint test: the three FdT measures are zero (robust SE) ===\n")
cat(sprintf("chi2(%d) = %.3f   p = %.4f\n", q, W, pchisq(W, df = q, lower.tail = FALSE)))
cat(sprintf("F(%d,%d) = %.3f   p = %.4f\n", q, n - k, Fst,
            pf(Fst, df1 = q, df2 = n - k, lower.tail = FALSE)))

cat("\n-- Cross-check against fixest::wald --\n")
try(print(fixest::wald(m4, keep = "pct_fdt_2019|margen_fdt_2019|fdt_perdio_2019")),
    silent = TRUE)

# Correlations and VIFs: joint significance without separate identification is
# what collinearity looks like, so both are needed to read the test.
cat("\n=== Correlations among the electoral measures ===\n")
print(round(cor(df[, FDT_VARS], use = "complete.obs"), 3))

cat("\n=== VIF within the full specification ===\n")
RHS <- c("log_dens_coops_pre", "nbi_pct", "log_pop", FDT_VARS)
for (v in FDT_VARS) {
  fml <- as.formula(paste(v, "~", paste(setdiff(RHS, v), collapse = " + ")))
  r2  <- summary(lm(fml, data = df))$r.squared
  cat(sprintf("%-18s R2 = %.3f   VIF = %6.2f\n", v, r2, 1 / (1 - r2)))
}

# The standard error on vote share between column (3) and column (5).
cat("\n=== pct_fdt_2019: column (3) vs column (5) ===\n")
s2 <- summary(m2)$coeftable; s4 <- summary(m4)$coeftable
row <- "pct_fdt_2019"
cat(sprintf("(3) vote share only : b = %.4f  SE = %.4f  p = %.4f\n",
            s2[row,1], s2[row,2], s2[row,4]))
cat(sprintf("(5) full FdT        : b = %.4f  SE = %.4f  p = %.4f\n",
            s4[row,1], s4[row,2], s4[row,4]))
cat(sprintf("SE inflation factor: %.1fx\n", s4[row,2] / s2[row,2]))

# (b) Stability of cooperative density.
cat("\n=== log_dens_coops_pre across specifications ===\n")
for (nm in c("m1","m2","m3","m4")) {
  s <- summary(models[[nm]])$coeftable
  cat(sprintf("%-4s b = %.4f  SE = %.4f  p = %.5f\n",
              nm, s["log_dens_coops_pre",1], s["log_dens_coops_pre",2],
              s["log_dens_coops_pre",4]))
}

# (c) Implied magnitude over the interquartile range of each regressor.
cat("\n=== Implied effect over the interquartile range ===\n")
cat("Scale of pct_fdt_2019 (percentage points or proportion?):\n")
print(summary(df$pct_fdt_2019))
cat("\nWhat the FdT vote level is confounded with:\n")
print(round(cor(df[, c("pct_fdt_2019","nbi_pct","log_dens_coops_pre","log_pop")],
                use = "complete.obs"), 3))

s3 <- summary(m2)$coeftable
iqr_eff <- function(var, b) {
  i <- diff(quantile(df[[var]], c(.25, .75), na.rm = TRUE))
  cat(sprintf("%-22s IQR = %6.3f | %.3f log pts | %+5.1f%%\n",
              var, i, b * i, 100 * (exp(b * i) - 1)))
}
cat("\n")
iqr_eff("log_dens_coops_pre", s4["log_dens_coops_pre", 1])
iqr_eff("nbi_pct",            s4["nbi_pct", 1])
iqr_eff("pct_fdt_2019",       s3["pct_fdt_2019", 1])   # from column (3)
iqr_eff("log_pop",            s4["log_pop", 1])

cat("\nDone.\n")