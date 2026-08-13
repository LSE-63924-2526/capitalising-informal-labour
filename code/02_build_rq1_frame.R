# =============================================================================
# build_rq1_frame.R
#
# Builds the estimation frame for RQ1: one row per partido of Buenos Aires
# Province, with Potenciar Trabajo beneficiaries, cooperative density, structural
# need and electoral results.
#
# NOT EXECUTABLE FROM THIS REPOSITORY. Two inputs cannot be redistributed: the
# individual-level PT register, obtained through a freedom-of-information request
# under Ley 27.275, and the 2022 Census layers, which are third-party. The product
# is published as data/rq1_regresion_asignacion.rds. Paths are those of the
# original working tree.
#
# WHAT THIS SCRIPT DOES AND DOES NOT DO. It assembles the frame. It does not
# estimate anything: the models, tables and figures are in rq1_outputs.R, which
# re-estimates from the frame this script saves. Keeping them apart means the
# specification can be changed without rebuilding the data, and the data cannot be
# silently altered while chasing a specification.
#
# THE DEPENDENT VARIABLE is beneficiaries per capita, in logs, not saturation.
# Saturation would put informality in the denominator of the outcome, and
# informality is a regressor in the robustness specification; it cannot be on both
# sides. Population is the neutral scaling choice.
#
# WHY COOPERATIVES ARE COUNTED BEFORE 2019. Cooperative density is the
# organisational-capacity regressor. If cooperatives registered after the
# programme began were counted, the regressor would partly measure the response to
# treatment rather than the pre-existing capacity that shaped allocation. The
# cutoff used here is registration before 5 December 2019; rq1_outputs.R also
# reports a stricter pre-2016 cutoff, before the Social Emergency Law, as an
# anti-anticipation check.
#
# WHY 134 AND NOT 135 DISTRICTS. Lezama separated from Chascomus administratively
# after the pre-treatment data were collected, so it is folded back in. The fold is
# applied to the census base and to the electoral file, since both can carry it
# separately.
#
# TWO JOIN KEYS, DELIBERATELY. Census sources carry a department code and are
# joined on it, which is exact. Cooperative, beneficiary and electoral sources
# carry only names, so they are joined on a normalised name after an explicit
# alias table. Joining the census sources by name as well would introduce
# avoidable error.
#
# Produces:
#   data/rq1_regresion_asignacion.rds   list with one element, df
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(sf); library(stringi); library(readxl)
})

# ---- Paths as used in the original working tree -----------------------------
INF       <- "data/Censos/informalidad_2022_radiocensal.csv"
PADRON_1  <- "data/Potenciar_Trabajo/NOMINA PT PARTE 1 SIN DUPLICADOS.xlsx"
PADRON_2  <- "data/Potenciar_Trabajo/NOMINA PT PARTE 2 SIN DUPLICADOS.xlsx"
COOPS_RDS <- "data/inaes/cooperativas_deep_geo_final.rds"
FDT_RDS   <- "data/Electoral_data/fdt_2019.rds"
NBI_RDS   <- "data/Censos/radios_nbi_2022.rds"
POB_SHP   <- "data/Censos/Censo_2022_poblaciones/Censo 2022 - Radios - Todos.shp"
OUT       <- "data/rq1_regresion_asignacion.rds"

# ---- Name harmonisation -----------------------------------------------------
# One alias table, used everywhere. The sources spell the same district
# differently, and one entry is not a spelling variant at all: CANUELAS maps to a
# mojibake string, which is what the census export contains after a character
# encoding failure upstream. It is matched as found rather than repaired, because
# repairing it would require re-exporting the source.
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

# Cooperative records append a qualifier in brackets to some district names.
clean_coop_muni <- function(x) {
  x <- norm(x)
  x <- sub("\\s*\\(.*\\)\\s*$", "", x)
  trimws(x)
}

# Province 06 is Buenos Aires in the national department coding.
PBA <- "06"

# =============================================================================
# 1. Census base: informality, population, unsatisfied basic needs
#
# All three joined on the department code, which is exact. Lezama is folded into
# Chascomus here; where the fold merges two rows, the department code retained is
# that of the larger of the two.
# =============================================================================
inf <- read_csv(INF, show_col_types = FALSE) |>
  filter(substr(cod_depto, 1, 2) == PBA) |>
  group_by(cod_depto, Departamento) |>
  summarise(informal = sum(ocupados_informales, na.rm = TRUE), .groups = "drop") |>
  mutate(key = norm(Departamento),
         key = ifelse(key == "LEZAMA", "CHASCOMUS", key)) |>
  group_by(key) |>
  summarise(cod_depto = cod_depto[which.max(informal)],
            informal  = sum(informal), .groups = "drop")

# The department code is the first five characters of the census radio code.
pob <- st_read(POB_SHP, quiet = TRUE) |>
  st_drop_geometry() |>
  mutate(cod_depto = substr(REDCODE, 1, 5)) |>
  filter(substr(cod_depto, 1, 2) == PBA) |>
  group_by(cod_depto) |>
  summarise(poblacion = sum(RADIOS_POB, na.rm = TRUE), .groups = "drop")

nbi <- readRDS(NBI_RDS) |>
  (\(d) if (inherits(d, "sf")) st_drop_geometry(d) else d)() |>
  mutate(cod_depto = substr(REDCODE, 1, 5)) |>
  filter(substr(cod_depto, 1, 2) == PBA) |>
  group_by(cod_depto) |>
  summarise(nbi_pct = 100 * sum(H_NBI, na.rm = TRUE) / sum(H_TOTAL, na.rm = TRUE),
            .groups = "drop")

base <- inf |> left_join(pob, by = "cod_depto") |> left_join(nbi, by = "cod_depto")

# Buenos Aires Province holds about 17.5 million people. If the aggregation has
# gone wrong, this is where it shows.
stopifnot(sum(base$poblacion, na.rm = TRUE) > 1.6e7)
cat(sprintf("Census base: %d districts | population %s\n",
            nrow(base), format(sum(base$poblacion), big.mark = ",")))

# =============================================================================
# 2. Name-joined regressors
# =============================================================================

# Beneficiaries by municipality, counted from the register.
#
# One row per person, keeping the most recent enrolment: a person can appear more
# than once, and it is the latest enrolment that establishes where they were
# living. Note that the postcode-level dose in build_dose.R deduplicates the same
# register differently, taking the first record encountered rather than the most
# recent. The two aggregations therefore need not agree beneficiary by
# beneficiary. That is a documented difference, not an oversight: this frame asks
# which district a person belonged to, and the dose asks how many people a
# postcode contained.
#
# Records with no municipality are dropped rather than recovered. Unlike the
# postcode case there is nothing coarser to fall back on.
pt_all <- bind_rows(read_excel(PADRON_1), read_excel(PADRON_2))

pt <- pt_all |>
  filter(!is.na(Municipio), !Municipio %in% c("NULL", "")) |>
  arrange(idPersona, desc(MesAlta)) |>
  group_by(idPersona) |>
  slice(1) |>
  ungroup() |>
  filter(Provincia == "BUENOS AIRES") |>
  count(Municipio, name = "pt") |>
  mutate(key = fix_key(norm(Municipio))) |>
  select(key, pt)

cat(sprintf("beneficiaries in the province: %s across %d municipalities\n",
            format(sum(pt$pt), big.mark = ","), nrow(pt)))

# Municipality names that do not resolve to a district in the census base. These
# are usually spelling variants or encoding damage, and each one is a district
# whose beneficiaries would be lost.
unmatched_pt <- setdiff(pt$key, base$key)
if (length(unmatched_pt) > 0) {
  cat("Register municipalities with no match in the census base:\n")
  print(sort(unmatched_pt))
}

# Cooperatives registered before the programme. The pre_pt flag is set in the
# cooperative file itself, at a 5 December 2019 cutoff.
coops <- readRDS(COOPS_RDS) |>
  filter(pre_pt, norm(provincia) == "BUENOS AIRES") |>
  mutate(key = fix_key(clean_coop_muni(partido_depto))) |>
  count(key, name = "coops_pre")

# Every cooperative district must resolve to a district in the base. If this
# fails, a name variant is missing from the alias table and cooperatives are being
# silently dropped.
unmatched_coops <- setdiff(coops$key, base$key)
if (length(unmatched_coops) > 0) {
  cat("Cooperative districts with no match in the census base:\n")
  print(unmatched_coops)
}
stopifnot(length(unmatched_coops) == 0)

# Electoral results, 2019. Districts reporting more than one row are collapsed by
# votes-weighted mean, so a large circuit does not count the same as a small one.
# The defeat indicator is a majority rule over the rows being collapsed.
fdt <- readRDS(FDT_RDS) |>
  mutate(key = fix_key(norm(dept_clean)),
         key = ifelse(key == "LEZAMA", "CHASCOMUS", key)) |>
  group_by(key) |>
  summarise(pct_fdt_2019    = weighted.mean(pct_fdt_2019, votos_totales),
            margen_fdt_2019 = weighted.mean(margen_fdt_2019, votos_totales),
            fdt_perdio_2019 = as.integer(mean(fdt_perdio_2019) >= 0.5),
            .groups = "drop")

# =============================================================================
# 3. Assemble
#
# Districts absent from the beneficiary or cooperative files are genuine zeros,
# not missing values: no record means none were counted there. Electoral coverage
# is different, and is required to be complete.
# =============================================================================
df <- base |>
  left_join(pt,    by = "key") |>
  left_join(coops, by = "key") |>
  left_join(fdt,   by = "key") |>
  mutate(
    pt        = coalesce(pt, 0L),
    coops_pre = coalesce(coops_pre, 0L),
    pt_pc     = pt / poblacion,
    # The small constant admits districts with no beneficiaries into the log
    # outcome instead of dropping them.
    log_pt_pc = log(pt_pc + 1e-6),
    log_pop   = log(poblacion),
    # Cooperatives per 100,000 inhabitants, in logs.
    log_dens_coops_pre = log(coops_pre / poblacion * 1e5 + 1),
    tasa_informal      = informal / poblacion)

cat(sprintf("districts with electoral data: %d | with cooperatives: %d\n",
            sum(!is.na(df$pct_fdt_2019)), sum(df$coops_pre > 0)))

stopifnot(sum(is.na(df$pct_fdt_2019)) == 0)

# The count that every table in the dissertation reports.
stopifnot(nrow(df) == 134)
cat("districts: 134\n")

# =============================================================================
# 4. Save
#
# Saved as a list with a df element, which is the shape rq1_outputs.R expects.
# Note on standard errors: an earlier version of this script estimated the models
# here with standard errors clustered on the district. In a cross-section with one
# observation per district every cluster holds a single observation, so that adds
# nothing; rq1_outputs.R uses heteroskedasticity-robust standard errors instead,
# and those are what the dissertation reports.
# =============================================================================
saveRDS(list(df = df), OUT)
cat(sprintf("\nWritten: %s\n", OUT))
