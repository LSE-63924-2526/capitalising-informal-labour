# =============================================================================
# 07_fig_worked_example.R
#
# Figure 2.1: how the dataset is put together, shown on one area.
#
# Three panels over the same frame. The first is programme intensity by postcode,
# which is the treatment. The second is the RENABAP settlements with their
# predicted income, which is the outcome. The third overlays them, which is what
# the analysis actually looks at: whether income inside the settlements moves with
# the intensity of the postcode around them.
#
# The area shown is around Quilmes, chosen because it has both high programme
# intensity and dense settlement coverage, so all three layers are visible at once.
#
# NOT EXECUTABLE FROM THIS REPOSITORY. It needs the postcode boundary dictionary,
# which is a third-party file and is not redistributed. Everything else it reads is
# in data/.
#
# Produces: outputs/figures/fig21_worked_example.png
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(sf); library(geojsonsf); library(patchwork)
})

sf_use_s2(FALSE)

POLY   <- "data/renabap_gba_valid.gpkg"
PANEL2 <- "data/panel_amba_v2.csv"
SAT    <- "data/renabap_honest_saturation.rds"
CP_CSV <- "data/Georef_files/Codigos postales (4 digitos) (2018).csv"
OUT_FIG <- "outputs/figures"

COL_DARK <- "#1B3A5C"; DPI <- 300
if (!dir.exists(OUT_FIG)) dir.create(OUT_FIG, recursive = TRUE)

# =============================================================================
# 1. Settlements and their predicted income
# =============================================================================
poly <- st_read(POLY, quiet = TRUE) |> st_transform(4326) |> st_make_valid() |>
  mutate(id_renabap = as.integer(id_renabap))

v2_raw   <- readr::read_csv(PANEL2, show_col_types = FALSE)
YEAR_COL <- grep("^a.o$", names(v2_raw), value = TRUE)[1]

inc23 <- v2_raw |>
  filter(.data[[YEAR_COL]] == 2023) |>
  group_by(id_renabap = as.integer(id_renabap)) |>
  summarise(z_log = mean(z_log, na.rm = TRUE), .groups = "drop")

# =============================================================================
# 2. Define the frame
#
# The frame is set from the Quilmes settlements, but every settlement whose
# centroid falls inside it is drawn, regardless of which district it belongs to.
# Clipping to one district would cut settlements in half at an administrative
# boundary that means nothing to the analysis.
#
# Filtering is done on centroid coordinates rather than with st_filter, because a
# few polygons in the source layer have geometry defects that make the spatial
# predicate fail outright.
# =============================================================================
q_seed <- poly |> filter(grepl("quilmes", departamento, ignore.case = TRUE))
bb0 <- st_bbox(q_seed)
mx0 <- (bb0["xmax"] - bb0["xmin"]) * .10
my0 <- (bb0["ymax"] - bb0["ymin"]) * .10

ctr_b <- suppressWarnings(st_coordinates(st_centroid(poly)))
in_frame <- ctr_b[,1] >= bb0["xmin"] - mx0 & ctr_b[,1] <= bb0["xmax"] + mx0 &
            ctr_b[,2] >= bb0["ymin"] - my0 & ctr_b[,2] <= bb0["ymax"] + my0
in_frame[is.na(in_frame)] <- FALSE

q_ren <- poly[in_frame, ] |> left_join(inc23, by = "id_renabap")
cat(sprintf("settlements in frame: %d | with 2023 income: %d\n",
            nrow(q_ren), sum(!is.na(q_ren$z_log))))

# Final frame is the extent of what is actually drawn.
bb <- st_bbox(q_ren)
mx <- (bb["xmax"] - bb["xmin"]) * .06
my <- (bb["ymax"] - bb["ymin"]) * .06

# =============================================================================
# 3. Postcodes and their programme intensity
#
# Boundaries parsed from GeoJSON text held in a CSV column, the same way the dose
# builder does it. Column names are matched by pattern because the source file
# uses accented headers.
# =============================================================================
cp_raw   <- read.csv(CP_CSV)
geo_col  <- grep("GeoJSON|Geometr", names(cp_raw), value = TRUE)[1]
code_col <- grep("^C.digo$|Codigo", names(cp_raw), value = TRUE)[1]

cp_sf <- geojson_sf(cp_raw[[geo_col]])
cp_sf$cp_4dig <- as.character(cp_raw[[code_col]])
cp_sf <- st_transform(cp_sf, 4326) |> st_make_valid()
cp_sf <- cp_sf[!st_is_empty(cp_sf), ]

sat <- readRDS(SAT) |>
  mutate(cp_4dig = stringr::str_extract(as.character(cp_4dig), "\\d{4}")) |>
  distinct(cp_4dig, pt_saturation)

ctr_cp <- suppressWarnings(st_coordinates(st_centroid(cp_sf)))
cp_in <- ctr_cp[,1] >= bb["xmin"] - mx & ctr_cp[,1] <= bb["xmax"] + mx &
         ctr_cp[,2] >= bb["ymin"] - my & ctr_cp[,2] <= bb["ymax"] + my
cp_in[is.na(cp_in)] <- FALSE

cp_q <- cp_sf[cp_in, ] |> left_join(sat, by = "cp_4dig")
cat(sprintf("postcodes in frame: %d\n", nrow(cp_q)))

# =============================================================================
# 4. The three panels
#
# All three share one frame and one income scale, so the panels are comparable
# side by side rather than each stretched to its own range.
# =============================================================================
base_theme <- function() theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 11, colour = COL_DARK, hjust = .5),
        legend.position = "bottom",
        legend.key.height = unit(.3, "cm"), legend.key.width = unit(.9, "cm"),
        legend.title = element_text(size = 8), legend.text = element_text(size = 7),
        plot.background = element_rect(fill = "white", colour = NA))

frame_it <- function(p) p + coord_sf(xlim = c(bb["xmin"] - mx, bb["xmax"] + mx),
                                     ylim = c(bb["ymin"] - my, bb["ymax"] + my),
                                     expand = FALSE)

inc_lims <- range(q_ren$z_log, na.rm = TRUE)

p1 <- frame_it(ggplot() +
  geom_sf(data = cp_q, aes(fill = pt_saturation), colour = "white", linewidth = .25) +
  scale_fill_gradient(low = "grey92", high = COL_DARK, name = "PT saturation",
                      na.value = "grey96") +
  ggtitle("1. Programme intensity by postcode")) + base_theme()

p2 <- frame_it(ggplot() +
  geom_sf(data = cp_q, fill = NA, colour = "grey75", linewidth = .25) +
  geom_sf(data = q_ren, aes(fill = z_log), colour = NA) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Income 2023 (log)",
                       limits = inc_lims, na.value = "grey80") +
  ggtitle("2. Settlements and predicted income")) + base_theme()

p3 <- frame_it(ggplot() +
  geom_sf(data = cp_q, aes(alpha = pt_saturation), fill = COL_DARK,
          colour = "white", linewidth = .2) +
  scale_alpha(range = c(0.06, 0.42), guide = "none") +
  geom_sf(data = q_ren, aes(fill = z_log), colour = NA) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Income 2023 (log)",
                       limits = inc_lims, na.value = "grey80") +
  ggtitle("3. Combined")) + base_theme()

fig <- (p1 | p2 | p3) +
  plot_annotation(
    title = "Dataset construction, illustrated on one area",
    caption = paste("Postcodes carry the treatment; settlements carry the outcome.",
                    "The analysis asks whether the second moves with the first."),
    theme = theme(
      plot.title = element_text(face = "bold", size = 13, colour = COL_DARK),
      plot.caption = element_text(colour = "grey45", size = 8.5, hjust = 0,
                                  margin = margin(t = 8))))

ggsave(file.path(OUT_FIG, "fig21_worked_example.png"), fig,
       width = 13, height = 5, dpi = DPI, bg = "white")
cat("Written:", file.path(OUT_FIG, "fig21_worked_example.png"), "\n")
