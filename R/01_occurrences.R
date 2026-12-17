# 01_occurrences.R
# Download, clean, and map cogongrass (Imperata cylindrica) occurrences in Florida.
#
# Requires GBIF credentials stored in ~/.Renviron (never in this script):
#   GBIF_USER=your_username
#   GBIF_PWD=your_password
#   GBIF_EMAIL=your_email

library(rgbif)
library(CoordinateCleaner)
library(geodata)
library(terra)
library(sf)
library(ggplot2)

dir.create("data",    showWarnings = FALSE)
dir.create("outputs", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ---- 1. Florida boundary --------------------------------------------------
florida <- gadm(country = "USA", level = 1, path = "data")
florida <- florida[florida$NAME_1 == "Florida", ]
writeVector(florida, "outputs/florida.gpkg", overwrite = TRUE)

# ---- 2. GBIF download (citable, with DOI) ---------------------------------
taxon_key <- name_backbone(name = "Imperata cylindrica")$usageKey

dl_key <- occ_download(
  pred("taxonKey", taxon_key),
  pred("country", "US"),
  pred("stateProvince", "Florida"),
  pred("hasCoordinate", TRUE),
  pred("hasGeospatialIssue", FALSE),
  pred("basisOfRecord", "HUMAN_OBSERVATION"),
  format = "SIMPLE_CSV"
)
occ_download_wait(dl_key)

dl  <- occ_download_get(dl_key, path = "data", overwrite = TRUE)
occ <- occ_download_import(dl)

# Record the citation for the README
writeLines(gbif_citation(occ_download_meta(dl_key))$download,
           "outputs/gbif_citation.txt")

# ---- 3. Clean records -----------------------------------------------------
occ <- occ[!is.na(occ$decimalLongitude) & !is.na(occ$decimalLatitude), ]

# Drop imprecise records (keep missing uncertainty, drop > 1 km)
occ <- occ[is.na(occ$coordinateUncertaintyInMeters) |
           occ$coordinateUncertaintyInMeters <= 1000, ]

# Flag common georeferencing errors
occ <- clean_coordinates(
  occ,
  lon     = "decimalLongitude",
  lat     = "decimalLatitude",
  species = "species",
  tests   = c("capitals", "centroids", "equal", "institutions",
              "zeros", "duplicates"),
  value   = "clean"
)

cogon <- occ[, c("decimalLongitude", "decimalLatitude", "year")]
names(cogon) <- c("x", "y", "year")

# Keep only points inside the Florida boundary
pts   <- vect(cogon, geom = c("x", "y"), crs = "EPSG:4326")
cogon <- cogon[relate(pts, florida, "intersects")[, 1], ]

write.csv(cogon, "outputs/occurrences_clean.csv", row.names = FALSE)
cat("Clean occurrence records:", nrow(cogon), "\n")

# ---- 4. Occurrence map ----------------------------------------------------
p <- ggplot() +
  geom_sf(data = st_as_sf(florida), fill = "gray92", colour = "gray50") +
  geom_point(data = cogon, aes(x, y), colour = "firebrick",
             size = 0.7, alpha = 0.6) +
  labs(title = "Cogongrass occurrences in Florida (GBIF, cleaned)",
       x = NULL, y = NULL) +
  theme_minimal()

ggsave("figures/occurrences.png", p, width = 7, height = 7, dpi = 300)
