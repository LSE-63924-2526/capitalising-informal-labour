# =============================================================================
# build_dose.R
#
# Builds the treatment intensity variable: Potenciar Trabajo saturation by
# 4-digit postcode, mapped onto RENABAP settlements.
#
#   pt_saturation = n_pt / (informal_census + 1)
#
# recorded beneficiaries divided by the estimated informal workforce living in
# that postcode. A rate rather than a count, so postcodes of very different sizes
# are comparable.
#
# NOT EXECUTABLE FROM THIS REPOSITORY. Two of its inputs cannot be
# redistributed: the individual-level PT register, obtained through a
# freedom-of-information request under Ley 27.275, whose personal-data exception
# applies to the individual rows; and the 2022 Census radio layer and informality
# export, which are third-party. The product is published instead, as
# data/renabap_honest_saturation.rds. This script is the record of how it was
# built. Paths are those of the original working tree.
#
# THE DENOMINATOR, AND WHY IT CHANGED
# An earlier version used OCUPADOS_3 from a census population table. That was
# wrong: OCUPADOS_3 is an occupational category (salaried employees), not a
# measure of informality. Two things gave it away. It partitions total employment
# alongside the other occupational category columns, which an informality measure
# does not. And the dose it produced correlated 0.989 with total population,
# meaning it tracked settlement size rather than informality.
#
# The denominator here is built instead from pension contributions in the 2022
# Census: variable DESCAPOR, category "No le descuentan ni aporta" (neither
# deducted from nor contributing), which is the standard definition of labour
# informality in Argentine official statistics. It reproduces the published
# national rate of roughly 44 per cent, which is the validation gate below.
#
# Substituting the correct denominator moved the primary estimate from 0.188 to
# 0.128. The dose variants correlate between 0.933 and 0.989 and the null result
# holds under all of them, so no conclusion rests on this choice. It is
# documented because the reader should not have to take that on trust.
#
# WHAT IS NOT USED AS A DENOMINATOR
# RENATEP registration. People registered in RENATEP in order to access the
# programme, so the register grew because of it; using it here would put
# treatment on both sides of the ratio. It appears in the analysis as a
# descriptive reach measure only.
#
# THE MANUAL LINK
# The radio-level informality table was exported from the 2022 Census through
# Redatam, which has no scriptable interface, so that step cannot be reproduced
# by code. What was requested: variable DESCAPOR, category "No le descuentan ni
# aporta", counted by census radio, with total employed persons per radio for the
# rate. The export has one row per radio: REDCODE, ocupados_informales,
# total_ocupados.
#
# Produces:
#   data/postcode_honest_panel.rds        one row per postcode
#   data/renabap_honest_saturation.rds    one row per settlement, dose attached
#   data/pt_agg_reported_only.rds         numerator without recovery, for robustness
# =============================================================================

suppressPackageStartupMessages({
  library(sf); library(tidyverse); library(geojsonsf); library(readxl)
})

sf_use_s2(FALSE)

# ---- Paths as used in the original working tree -----------------------------
CP_CSV       <- "data/Georef_files/Codigos postales (4 digitos) (2018).csv"
RADIOS_NBI   <- "data/Censos/radios_nbi_2022.rds"
INFORMAL     <- "data/Censos/informalidad_2022_radiocensal.csv"
PADRON_1     <- "data/Potenciar_Trabajo/NOMINA PT PARTE 1 SIN DUPLICADOS.xlsx"
PADRON_2     <- "data/Potenciar_Trabajo/NOMINA PT PARTE 2 SIN DUPLICADOS.xlsx"
COOPS        <- "data/inaes/cooperativas_geo.rds"
RENABAP      <- "data/RENABAP/renabap.rds"

OUT_PANEL    <- "data/postcode_honest_panel.rds"
OUT_SAT      <- "data/renabap_honest_saturation.rds"
OUT_REPORTED <- "data/pt_agg_reported_only.rds"

# ---- Postcode recovery parameters -------------------------------------------
# Some beneficiary records carry a municipality but no postcode. Where a
# municipality sends an overwhelming share of its recorded beneficiaries to a
# single postcode, the blanks are assigned to it. The two thresholds were
# calibrated separately: the dominant postcode must account for at least
# REC_UMBRAL of the municipality's recorded beneficiaries, and the municipality
# must have at least REC_PISO of them, so the share is not computed off a handful
# of records. Recovered rows are tagged, and a numerator using only reported
# postcodes is saved separately so the effect of the recovery can be checked.
REC_UMBRAL <- 0.70
REC_PISO   <- 30

clean_txt <- function(x) toupper(trimws(iconv(as.character(x), to = "ASCII//TRANSLIT")))

# =============================================================================
# 1. Postcode boundaries
#
# There is no open official spatial layer of Argentine postcodes. The source is a
# reconstructed dictionary holding each boundary as GeoJSON text in a CSV column,
# so it is parsed rather than read as a spatial file.
# =============================================================================
cat("Loading postcode polygons\n")
cp_map_raw  <- read.csv(CP_CSV)
geo_col  <- grep("GeoJSON|Geometr", names(cp_map_raw), value = TRUE)[1]
code_col <- grep("^C.digo$|Codigo", names(cp_map_raw), value = TRUE)[1]
cp_polygons <- geojson_sf(cp_map_raw[[geo_col]])
cp_polygons$cp_4dig <- as.character(cp_map_raw[[code_col]])
cp_polygons <- st_transform(cp_polygons, 4326)
st_crs(cp_polygons) <- 4326

# =============================================================================
# 2. Census radios: informality, unsatisfied basic needs, population
# =============================================================================
cat("Loading census radios\n")
radios_nbi <- readRDS(RADIOS_NBI) |> st_transform(4326)

informal <- read_csv(INFORMAL, show_col_types = FALSE) |>
  mutate(REDCODE = as.character(REDCODE)) |>
  transmute(REDCODE,
            ocupados_informales = as.numeric(ocupados_informales),
            total_ocupados      = as.numeric(total_ocupados))

# First validation gate. If this is not near 44 per cent, the wrong census
# variable or the wrong category has been pulled and nothing below is usable.
cat(sprintf("National informality rate: %.1f%% (expected about 44%%)\n",
            100 * sum(informal$ocupados_informales, na.rm = TRUE) /
                  sum(informal$total_ocupados, na.rm = TRUE)))

radios_full <- radios_nbi |>
  mutate(REDCODE = as.character(REDCODE)) |>
  left_join(informal, by = "REDCODE")

# =============================================================================
# 3. Radios to postcodes, then aggregate
#
# RAW COUNTS are summed, never rates averaged: averaging radio-level rates would
# weight a radio of fifty workers the same as one of five thousand.
# =============================================================================
cat("Assigning radios to postcodes\n")
radio_pts     <- st_centroid(radios_full)
radio_cp_join <- st_join(radio_pts, cp_polygons |> select(cp_4dig)) |>
  st_drop_geometry()

cp_census <- radio_cp_join |>
  filter(!is.na(cp_4dig)) |>
  group_by(cp_4dig) |>
  summarise(informal_census = sum(ocupados_informales, na.rm = TRUE),
            total_ocupados  = sum(total_ocupados,      na.rm = TRUE),
            h_total         = sum(H_TOTAL,    na.rm = TRUE),
            h_nbi           = sum(H_NBI,      na.rm = TRUE),
            pob_total       = sum(RADIOS_POB, na.rm = TRUE),
            .groups = "drop") |>
  mutate(nbi_rate = h_nbi / (h_total + 1))

# Second validation gate. The implied informality rate per postcode should sit in
# a plausible band; values outside roughly 20 to 60 per cent would mean the
# radio-to-postcode assignment has gone wrong.
cat("Implied informality rate per postcode:\n")
print(summary(cp_census$informal_census / (cp_census$total_ocupados + 1)))

# =============================================================================
# 4. The numerator: beneficiaries per postcode
#
# The register arrives in two spreadsheets and is deduplicated on person id
# before anything else, because the same person can appear in both.
#
# Postcode formats are inconsistent in the register: four digits, or eight with a
# province letter and a three-digit suffix, or fewer than four with the leading
# zero dropped. All are normalised to the four-digit code.
# =============================================================================
cat("Loading the PT register\n")
pt <- bind_rows(read_excel(PADRON_1), read_excel(PADRON_2)) |>
  distinct(idPersona, .keep_all = TRUE)

pt <- pt |>
  mutate(cp_raw  = as.character(CodigoPostal),
         cp_4dig = case_when(
           is.na(cp_raw) | cp_raw == "NA" | cp_raw == "" ~ NA_character_,
           nchar(cp_raw) == 4 ~ cp_raw,
           nchar(cp_raw) == 8 ~ substr(cp_raw, 2, 5),
           nchar(cp_raw) <  4 ~ sprintf("%04d", suppressWarnings(as.integer(cp_raw))),
           TRUE               ~ substr(cp_raw, 1, 4)),
         prov = clean_txt(Provincia),
         muni = clean_txt(Municipio))

# Municipality to dominant postcode, learned only from records that reported one.
muni_map <- pt |>
  filter(!is.na(cp_4dig)) |>
  count(prov, muni, cp_4dig, name = "n") |>
  group_by(prov, muni) |>
  mutate(n_muni = sum(n), share = n / n_muni) |>
  slice_max(share, n = 1, with_ties = FALSE) |>
  ungroup() |>
  filter(share >= REC_UMBRAL, n_muni >= REC_PISO) |>
  select(prov, muni, cp_dominante = cp_4dig)

pt <- pt |>
  left_join(muni_map, by = c("prov", "muni")) |>
  mutate(source = case_when(!is.na(cp_4dig)                       ~ "reported",
                            is.na(cp_4dig) & !is.na(cp_dominante) ~ "recovered_muni",
                            TRUE                                  ~ "dropped"),
         cp_4dig = coalesce(cp_4dig, cp_dominante))

cat(sprintf("Postcode recovery (threshold %.2f, floor %d):\n", REC_UMBRAL, REC_PISO))
print(as.data.frame(count(pt, source)))

pt_agg <- pt |>
  filter(!is.na(cp_4dig)) |>
  group_by(cp_4dig) |>
  summarise(n_pt          = n(),
            n_pt_reported = sum(source == "reported"),
            .groups = "drop")

# =============================================================================
# 5. Cooperatives: organisational density
#
# Geocoded points, so assigned to postcodes by containment rather than by name.
# =============================================================================
cat("Aggregating cooperatives\n")
coop_cp_join <- readRDS(COOPS) |>
  filter(!is.na(lat), !is.na(lon)) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_join(cp_polygons |> select(cp_4dig)) |>
  st_drop_geometry() |>
  filter(!is.na(cp_4dig)) |>
  group_by(cp_4dig) |>
  summarise(n_coops = n(), .groups = "drop")

# =============================================================================
# 6. The postcode panel
#
# Census-based, so every postcode with population appears even if it received no
# beneficiaries. Those become genuine zeros rather than missing values, which
# matters: a postcode with no beneficiaries is untreated, not unobserved.
# =============================================================================
postcode_panel <- cp_census |>
  left_join(pt_agg,       by = "cp_4dig") |>
  left_join(coop_cp_join, by = "cp_4dig") |>
  mutate(n_pt          = coalesce(as.numeric(n_pt), 0),
         n_pt_reported = coalesce(as.numeric(n_pt_reported), 0),
         n_coops       = coalesce(as.numeric(n_coops), 0),
         # The +1 guards against division by zero where the recorded informal
         # workforce is very small.
         pt_saturation          = n_pt          / (informal_census + 1),
         pt_saturation_reported = n_pt_reported / (informal_census + 1)) |>
  distinct(cp_4dig, .keep_all = TRUE)

cat(sprintf("\nPostcodes: %d | beneficiaries assigned: %s | reported only: %s\n",
            nrow(postcode_panel),
            format(sum(postcode_panel$n_pt), big.mark = ","),
            format(sum(postcode_panel$n_pt_reported), big.mark = ",")))
cat("Dose distribution:\n"); print(summary(postcode_panel$pt_saturation))

# Postcodes above 1 record more beneficiaries than estimated informal workers.
# Not necessarily an error: the register and the census count different
# populations at different moments, and participation was not restricted to those
# the census classified as informally employed. They are retained, and an
# outlier-trim robustness check excluding them is reported in the impact
# analysis.
cat(sprintf("Postcodes with a dose above 1: %d\n",
            sum(postcode_panel$pt_saturation > 1, na.rm = TRUE)))

# =============================================================================
# 7. Attach the postcode dose to settlements
#
# By settlement centroid. Settlements whose centroid falls outside every postcode
# boundary are assigned the nearest postcode centroid: the postcode layer is
# reconstructed and unofficial, so gaps between polygons are expected, and a
# settlement has a postal address regardless. This step determines which
# postcodes end up in the analysis panel.
# =============================================================================
cat("\nAttaching postcode metrics to settlements\n")
renabap_pts <- readRDS(RENABAP) |> st_transform(4326) |> st_centroid()

# Dissolved by code: one postcode can arrive as several polygons.
cp_clean <- cp_polygons |> st_make_valid() |>
  group_by(cp_4dig) |> summarise(geometry = st_union(geometry), .groups = "drop")

renabap_cp_map <- st_join(renabap_pts, cp_clean |> select(cp_4dig)) |>
  st_drop_geometry() |>
  select(id_renabap, cp_4dig)

missing_cp <- renabap_cp_map |> filter(is.na(cp_4dig)) |> pull(id_renabap)
if (length(missing_cp) > 0) {
  cat(sprintf("Settlements assigned by nearest postcode: %d\n", length(missing_cp)))
  nearest_idx <- st_nearest_feature(
    renabap_pts |> filter(id_renabap %in% missing_cp),
    st_centroid(cp_clean))
  renabap_cp_map$cp_4dig[renabap_cp_map$id_renabap %in% missing_cp] <-
    cp_clean$cp_4dig[nearest_idx]
}

renabap_saturation <- renabap_cp_map |>
  left_join(as_tibble(postcode_panel), by = "cp_4dig") |>
  distinct(id_renabap, .keep_all = TRUE) |>
  as_tibble()

# =============================================================================
# 8. Integrity checks
#
# Four things, in order of how much damage each would do if it went unnoticed.
# =============================================================================
cat("\n--- Integrity ---\n")

# (a) Where beneficiaries were lost, and how.
#
# There are two distinct leaks, and only one of them is obvious. The first is a
# blank postcode: the case_when above sends those to NA, they are counted, and the
# municipality recovery is what addresses them. The second is a MALFORMED
# postcode, containing letters or symbols. The final branch of that case_when
# takes the first four characters of whatever it is given, so a malformed entry
# produces a plausible-looking code that survives the filter and then matches no
# real postcode. That is a silent loss, and it is not included in the count of
# blanks. Both are quantified here rather than left implicit.
valid_codes <- unique(as.character(cp_map_raw[[code_col]]))
valid_cp4   <- unique(stringr::str_extract(valid_codes, "\\d{4}"))

leak <- pt |>
  mutate(state = case_when(
    source == "dropped"                ~ "no postcode, not recoverable",
    source == "recovered_muni"         ~ "blank, recovered via municipality",
    !cp_4dig %in% valid_cp4            ~ "malformed, matches no real postcode",
    TRUE                               ~ "reported and valid")) |>
  count(state, name = "beneficiaries") |>
  mutate(share = sprintf("%.1f%%", 100 * beneficiaries / sum(beneficiaries)))
print(as.data.frame(leak))

n_malformed <- sum(!pt$cp_4dig %in% valid_cp4 & !is.na(pt$cp_4dig))
if (n_malformed > 0)
  cat(sprintf("NOTE: %s beneficiaries carry a postcode that matches no real code.\n",
              format(n_malformed, big.mark = ",")))

# (b) Is the numerator broadcast or summed?
#
# n_pt is a postcode-level count attached to each settlement in that postcode, so
# it must be identical across the settlements of a postcode. If it were summed
# instead, every settlement would contribute its whole postcode's total and the
# numerator would inflate by a factor of however many settlements share a code.
# An earlier imputed version of this variable failed exactly here, reaching tens
# of millions of beneficiaries against a true figure near 1.2 million.
n_pt_per_cp <- renabap_saturation |>
  group_by(cp_4dig) |>
  summarise(k = n_distinct(n_pt), .groups = "drop")
stopifnot(max(n_pt_per_cp$k, na.rm = TRUE) == 1)
cat("n_pt constant within postcode (broadcast, not summed): yes\n")

cat(sprintf("total beneficiaries at postcode level: %s (expect roughly 1.2 million)\n",
            format(sum(postcode_panel$n_pt, na.rm = TRUE), big.mark = ",")))

# (c) Is the loss geographically biased?
#
# This is what decided against statistical imputation of the missing postcodes. If
# records without a postcode were concentrated in the poorest districts, dropping
# them would bias the dose downwards precisely where treatment was heaviest. The
# breakdown by province is printed so the concentration is visible.
cat("\nRecords without a usable postcode, by province (top 10):\n")
pt |>
  filter(source == "dropped") |>
  count(prov, name = "n") |>
  arrange(desc(n)) |>
  head(10) |>
  as.data.frame() |>
  print()

# (d) Structure.
cat("\n")
cat(sprintf("settlements: %d | distinct postcodes: %d\n",
            nrow(renabap_saturation), n_distinct(renabap_saturation$cp_4dig)))
cat(sprintf("settlements whose postcode received no beneficiaries: %d\n",
            sum(renabap_saturation$n_pt == 0, na.rm = TRUE)))

# The dose is a postcode-level quantity, so it must be constant within a
# postcode. If it is not, a join has duplicated something.
stopifnot(
  renabap_saturation |> filter(!is.na(pt_saturation)) |>
    group_by(cp_4dig) |>
    summarise(k = n_distinct(round(pt_saturation, 9)), .groups = "drop") |>
    pull(k) |> max() == 1)
cat("dose constant within postcode: yes\n")

# One row per settlement, no duplication from the postcode join.
stopifnot(!any(duplicated(renabap_saturation$id_renabap)))
cat("one row per settlement: yes\n")

# =============================================================================
# 9. Write
# =============================================================================
saveRDS(as_tibble(postcode_panel), OUT_PANEL)
saveRDS(renabap_saturation,        OUT_SAT)
saveRDS(postcode_panel |>
          select(cp_4dig, n_pt = n_pt_reported, informal_census,
                 pt_saturation = pt_saturation_reported),
        OUT_REPORTED)

cat(sprintf("\nWritten: %s (%d postcodes)\n", OUT_PANEL, nrow(postcode_panel)))
cat(sprintf("Written: %s (%d settlements)\n", OUT_SAT, nrow(renabap_saturation)))
cat(sprintf("Written: %s (numerator without recovery)\n", OUT_REPORTED))