# Capitalising Informal Labour

Code and materials for my MSc Applied Social Data Science Capstone at LSE:
Capitalising Informal Labour – A Quasi-Experimental Evaluation of Argentina's
Potenciar Trabajo Programme Using Satellite Imagery (2013–2024).

This repo includes the scripts for building the dataset, estimating the allocation
and impact models, and generating the outputs used in the final study. Scripts in
`code/` run in numeric order.

## What the data look like

The unit of observation is a RENABAP settlement; the unit of analysis is the
4-digit postcode containing it. Programme intensity is measured at postcode level,
the finest geography at which the beneficiary register records addresses. Income is
predicted per settlement and then averaged to the postcode.

| File | Contents |
|---|---|
| `renabap_income_abbate.rds` | Outcome. One row per settlement and year (2013, 2018, 2022). `ln_income_mean` is mean predicted log income across the 50 m cells inside the settlement; `method` records whether it had cells of its own. Analysis uses `method == "intersects"` only. |
| `renabap_honest_saturation.rds` | Treatment. One row per settlement, with its postcode, the beneficiaries recorded there, the estimated informal workforce, and `pt_saturation` as the ratio. Constant across settlements sharing a postcode. |
| `panel_amba_v2.csv` | Outcome extended to 2023 and 2024 from own inference, one row per settlement and scene. `z_log` holds raw log income, not a z-score, despite its name. |
| `rq1_regresion_asignacion.rds` | District-level frame: 134 partidos of Buenos Aires Province, with beneficiaries, cooperative density, unsatisfied basic needs, population and 2019 electoral results. |
| `renabap_gba_valid.rds` / `.gpkg` | Settlement polygons, same layer in both formats. The GeoPackage is read by the Python pipeline, the RDS by the R scripts written against it. |
| `renabap.rds` | National RENABAP settlement polygons, the source layer from which the GBA subset is built. Published by the Secretaría de Integración Socio Urbana. |

### A worked example

Postcodes carry the treatment, settlements carry the outcome, and the analysis asks
whether the second moves with the first:

![Worked example](data/quilmes_image.png)

## What is not included

The satellite imagery is not here: the CONAE licence does not permit
redistribution. Imagery can be requested from CONAE
(https://www.argentina.gob.ar/ciencia/conae).

The satellite-derived income predictions used to build the outcome are published by
Abbate et al. (2026) on Zenodo, together with the trained model weights, which
exceed GitHub's file limit. Download them into `data/Replication_data/` to run
`00_build_outcome.R`. `06_build_medium_run_panel.py` needs the weights and the CONAE
scenes; its scene manifest lists the fifteen scenes used, which is what a request
to CONAE would need in order to reproduce the same imagery.

The individual-level Potenciar Trabajo register, obtained through a freedom of
information request, is not here. The aggregated version at postcode level is in
`data/`.

Postcode boundaries were taken from Mapa Poblaciones (CONICET) and are not
redistributed here; the layer is available at https://mapa.poblaciones.org. Note
that it is a reconstructed, unofficial layer: the number of postcodes in the
analysis panel depends on it.

The 2022 Census layers are third-party. `01_build_dose.R` and
`02_build_rq1_frame.R` therefore document how their inputs were built rather than
rebuilding them; the products they describe are in `data/`.