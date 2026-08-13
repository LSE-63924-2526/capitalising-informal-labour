"""
06_build_medium_run_panel.py

Builds the medium-run outcome: predicted structural income per RENABAP settlement
for 2023 and 2024, from own inference on CONAE imagery.

NOT EXECUTABLE FROM THIS REPOSITORY. It needs three things that cannot be
redistributed: the CONAE scenes, whose licence forbids cloud storage; the trained
EfficientNetV2-S weights, which exceed GitHub's file limit and belong to Abbate et
al.; and the RENABAP polygon layer in GeoPackage form. The product it writes,
panel_amba_v2.csv, is published in data/ instead. This file is the record of how
that panel was produced, and the scene manifest below is what someone with a CONAE
agreement would need in order to request exactly the same imagery.

WHY THIS EXISTS. The main analysis ends in 2022, because that is the last year
Abbate et al. published predictions for. The programme ran until 2024. Running the
same model on newer CONAE scenes extends the outcome to 2023 and 2024 and allows a
longer-horizon estimate. Coverage is much thinner than in the main window, so the
medium-run interval is correspondingly wide.

UNITS. The model emits a standardised prediction, z. The pipeline de-standardises
it in the same step, z_log = z * 0.473 + 6.03, so the column named `z_log` in the
published panel holds RAW LOG INCOME, not a z-score, despite its name. It is
therefore directly comparable with `ln_income_mean` from the 2013-2022 build. The
name is kept as it was written rather than corrected, so the panel stays traceable
to the run that produced it.

Grid spacing is 0.00045 degrees, about 50 m, matching the resolution of the
published predictions.

The heavy lifting is in pipeline_abbate_v2.py: tiling, reprojection, band
normalisation, batched inference, and the aggregation to settlements. This file is
only the driver: it holds the scene list and loops.

Writes: panel_amba_v2.csv, one row per settlement-scene, plus one GeoPackage of
inferred grid points per scene.
"""

import os
import pandas as pd
import geopandas as gpd
from pipeline_abbate_v2 import cargar_modelo, procesar_escena, RES_PAN_PNEO

# =========================================================================
# Configuration
# =========================================================================
MODEL_DIR    = r"data/Abbate/EfficientNetV2S_Trained_Model_Weights"
RENABAP_PATH = r"data/RENABAP/renabap_gba_valid.gpkg"
OUT_DIR      = r"outputs/medium_run"
PANEL_NAME   = "panel_amba_v2.csv"

# Imagery root. The folder name uses a hyphen in "Pleiades-PNEO"; an earlier
# version of this driver used "Pleiades y PNEO" and resolved no scenes at all.
BASE_IMG = r"data/CONAE/Imagenes_extraidas/Pleiades-PNEO/AMBA"

# =========================================================================
# SCENE MANIFEST
#
# Fifteen CONAE Pleiades/PNEO scenes. This is the list to hand to CONAE to obtain
# the same imagery: the identifiers are theirs, not ours.
#
# 2024 is the post-dismantlement year and 2023 the last year of the programme, so
# the two together bracket its end. PN197 arrives in UTM rather than geographic
# coordinates and PN196 comes as fourteen separate tiles; both are handled in the
# pipeline and neither was present in the first version of this driver.
# =========================================================================
ESCENAS = {
    # ---- 2024: after the programme was dismantled ----
    "PN179":     {"base": os.path.join(BASE_IMG, r"2024/000194936_1_2_STD_A_EXPN179"), "anio": 2024},
    "PN198":     {"base": os.path.join(BASE_IMG, r"2024/PN198_AMBA_03_2024_04231411606659/000244804_1_1_STD_A"), "anio": 2024},
    "PN200":     {"base": os.path.join(BASE_IMG, r"2024/PN200_AMBA_05_2024/e44b1166-72fb-4384-b492-c15f738b47e8_NONE_STD_A"), "anio": 2024},
    "060266":    {"base": os.path.join(BASE_IMG, r"2024/060266_BuenosAires_ExaltacionDeLaCruz_2024/000189744_1_4_STD_A"), "anio": 2024},
    "rep_nubes": {"base": os.path.join(BASE_IMG, r"2024/AMBA_rep_nubes_02424005404172/000064999_1_1_STD_A"), "anio": 2024},
    "PN185":     {"base": os.path.join(BASE_IMG, r"2024/PN185_Aeroparque_BsAs_2024/000212649_1_1_STD_A"), "anio": 2024},
    "PN197":     {"base": os.path.join(BASE_IMG, r"2024/PN197_AMBA_02_2024"), "anio": 2024},
    "PN196":     {"base": os.path.join(BASE_IMG, r"2024/PN196_000244442_1_1_STD_A"), "anio": 2024},

    # ---- 2023: programme still active, final year ----
    "PN047":     {"base": os.path.join(BASE_IMG, r"2023/000123478_1_1_STD_A_PN047"), "anio": 2023},
    "PN041":     {"base": os.path.join(BASE_IMG, r"2023/000123466_1_1_STD_A_PN041"), "anio": 2023},
    "PN040":     {"base": os.path.join(BASE_IMG, r"2023/000122434_1_1_STD_A_PN040"), "anio": 2023},
    "PN124":     {"base": os.path.join(BASE_IMG, r"2023/000158339_1_2_STD_A_PN124"), "anio": 2023},
    "PN036":     {"base": os.path.join(BASE_IMG, r"2023/000113289_1_1_STD_A_PN036"), "anio": 2023},
    "PN035":     {"base": os.path.join(BASE_IMG, r"2023/000113287_1_1_STD_A_PN035"), "anio": 2023},
    "PN025":     {"base": os.path.join(BASE_IMG, r"2023/000100426_1_1_STD_A_EXPN025"), "anio": 2023},
}


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    print("Loading model...")
    infer = cargar_modelo(MODEL_DIR)

    print("Loading RENABAP polygons...")
    renabap = gpd.read_file(RENABAP_PATH)
    if renabap.crs is None or renabap.crs.to_epsg() != 4326:
        renabap = renabap.to_crs(4326)
    print(f"  settlements: {len(renabap)}\n")

    outcomes = []
    fallidas = []
    panel_path = os.path.join(OUT_DIR, PANEL_NAME)

    # Incremental saving. Inference over a scene takes tens of minutes, so the
    # panel is rewritten after each one and already-processed scenes are skipped
    # on a re-run. Without this, one crash costs the whole batch.
    ya_hechas = set()
    if os.path.exists(panel_path):
        prev = pd.read_csv(panel_path)
        outcomes.append(prev)
        ya_hechas = set(prev["escena"].unique())
        print(f"Resuming: {len(prev)} rows already present, "
              f"scenes done: {sorted(ya_hechas)}\n")

    for nombre, cfg in ESCENAS.items():
        if nombre in ya_hechas:
            print(f"=== {nombre} already processed, skipping ===\n")
            continue
        res_pan = cfg.get("res_pan", RES_PAN_PNEO)
        try:
            outcome, celdas = procesar_escena(
                infer, cfg["base"], renabap, año=cfg["anio"],
                nombre=nombre, res_pan=res_pan)
            if outcome is None:
                fallidas.append(nombre)
                continue
            outcomes.append(outcome)
            # The inferred grid points are kept per scene, so validation maps can
            # be drawn later without re-running inference.
            celdas.to_file(
                os.path.join(OUT_DIR, f"celdas_{nombre}_{cfg['anio']}_v2.gpkg"),
                driver="GPKG")
            pd.concat(outcomes, ignore_index=True).to_csv(panel_path, index=False)
            print(f"  panel updated ({sum(len(o) for o in outcomes)} rows)\n")
        except Exception as e:
            print(f"  ERROR in {nombre}: {e}\n")
            fallidas.append(nombre)

    if not outcomes:
        print("No scene processed successfully.")
        return

    panel = pd.concat(outcomes, ignore_index=True)
    panel.to_csv(panel_path, index=False)

    # Coverage report. A settlement can appear in more than one scene, since
    # scenes overlap; the R side averages over scenes when building the panel, so
    # these counts are of settlement-scene rows, not of settlements.
    print("=" * 55)
    print(f"FINAL PANEL: {len(panel)} settlement-scene rows")
    print(f"  distinct settlements: {panel['id_renabap'].nunique()}")
    print(f"  scenes processed: {len(outcomes)}")
    if fallidas:
        print(f"  scenes that failed or returned nothing: {fallidas}")
    print("\n  Rows per year:")
    print(panel.groupby("año").size().to_string())
    print("\n  Distinct settlements per year:")
    print(panel.groupby("año")["id_renabap"].nunique().to_string())
    reps = panel.groupby("id_renabap")["año"].nunique()
    print(f"\n  Settlements observed in both years: {(reps > 1).sum()}")
    print(f"\n  Written to: {panel_path}")
    return panel


if __name__ == "__main__":
    main()