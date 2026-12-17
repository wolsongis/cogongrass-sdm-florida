# Cogongrass Habitat Suitability in Florida

Random Forest species distribution model for invasive cogongrass (*Imperata cylindrica*) across Florida, evaluated with nested spatial cross-validation.

![Suitability map](figures/suitability_map.png)

## Question

Which environmental and anthropogenic factors best explain where cogongrass occurs in Florida, and where is habitat most suitable for further spread?

## Data

| Layer | Source | Resolution |
|---|---|---|
| Occurrences | GBIF, human observations (see `outputs/gbif_citation.txt` for DOI) | Points |
| Bioclimatic variables (bio1 to bio19) | WorldClim 2.1 | 30 arc-sec (~1 km) |
| Elevation, slope, northness, eastness, flow accumulation | SRTM 30 arc-sec | ~1 km |
| Distance to roads | US Census TIGER primary and secondary roads | ~1 km |
| Land cover | Annual NLCD 2021 (Collection 1), MRLC | 30 m, majority class per ~1 km cell |

## Methods

| Step | Approach |
|---|---|
| Occurrence cleaning | Coordinate uncertainty ≤ 1 km, CoordinateCleaner tests, clipped to Florida |
| Spatial thinning | One presence per ~1 km cell |
| Modeling domain | Presences and background both restricted to NLCD classes 21, 41 to 43, 52, 71, 81, 82, 90, 95 |
| Background points | Random, 2x presences, presence cells excluded |
| Collinearity | `usdm::vifcor`, threshold \|r\| = 0.7 |
| Model | Random Forest (`ranger`) via `mlr3` |
| Tuning | Random search, 100 evaluations, inner 5-fold spatial CV (`spcv_coords`) |
| Evaluation | Outer 5-fold spatial CV (nested), AUC |

## Results

Results below are from the original course analysis, described in the [course report](docs/GeoAI_Final_Report.pdf) (GIS4123C, Spring 2026). That run used non-nested spatial CV, without spatial thinning, and with pseudo-absences restricted to vegetated land cover only. The scripts in `R/` implement the revised pipeline described under Methods; results will be updated after rerunning it.

| Metric | Original run |
|---|---|
| Spatial CV AUC | 0.771 |
| Occurrence records | 1,138 |
| Final predictors | 12 |
| Top predictors | Land cover, isothermality (bio3), mean diurnal range (bio2), annual precipitation (bio12) |

![Variable importance](figures/variable_importance.png)

## Limitations

- **Observer bias.** Human observation records cluster near roads and populated areas. Part of the road-distance effect likely reflects where people look, not only where cogongrass establishes (road rights-of-way are also a known spread pathway).
- **Presence-background design.** Suitability values are relative, not probabilities of occurrence.
- **Roads layer** includes primary and secondary roads only; local roads are not represented.
- **Resolution.** ~1 km cells generalize fine-scale habitat such as forest edges and utility corridors.

## Reproducing

1. Install packages:
   ```r
   install.packages(c("rgbif", "CoordinateCleaner", "geodata", "terra", "sf",
                      "tigris", "ggplot2", "usdm", "mlr3", "mlr3learners",
                      "mlr3spatiotempcv", "mlr3tuning", "paradox", "ranger"))
   ```
2. Add GBIF credentials to `~/.Renviron` (`GBIF_USER`, `GBIF_PWD`, `GBIF_EMAIL`).
3. Download Annual NLCD 2021 land cover for Florida from [MRLC](https://www.mrlc.gov/data) and save it as `data/nlcd/Annual_NLCD_LndCov_2021_CU_C1V1.tif`.
4. Run the scripts in order from the project root:

| Script | Output |
|---|---|
| `R/01_occurrences.R` | Cleaned occurrences, occurrence map, GBIF citation |
| `R/02_predictors.R` | `outputs/predictors.tif` |
| `R/03_model.R` | Nested CV metrics, final model, variable importance |
| `R/04_predict_map.R` | `outputs/suitability.tif`, figures |

Nested CV fits about 2,500 models; enabling `future::plan("multisession")` in `03_model.R` reduces run time.

## Author

William Olson, B.S. Natural Resource Conservation (GIS), University of Florida
