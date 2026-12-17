# 02_predictors.R
# Build the predictor stack: WorldClim bioclim, SRTM terrain,
# distance to primary/secondary roads, and NLCD land cover (~1 km grid).
#
# NLCD input: Annual NLCD Land Cover 2021 (Collection 1), downloaded from
# https://www.mrlc.gov/data and saved to the path below.

library(geodata)
library(terra)
library(sf)
library(tigris)

options(tigris_use_cache = TRUE)

nlcd_path <- "data/nlcd/Annual_NLCD_LndCov_2021_CU_C1V1.tif"

florida <- vect("outputs/florida.gpkg")

# ---- 1. WorldClim bioclimatic variables (30 arc-sec) ---------------------
# Two tiles are needed to cover the full state
bio_south <- worldclim_tile(var = "bio", lon = -83, lat = 27, res = 0.5, path = "data")
bio_north <- worldclim_tile(var = "bio", lon = -83, lat = 31, res = 0.5, path = "data")
bioclim   <- merge(bio_south, bio_north)
bioclim   <- crop(bioclim, florida) |> mask(florida)
names(bioclim) <- paste0("bio", 1:19)

template <- bioclim[[1]]

# ---- 2. Terrain from SRTM elevation ---------------------------------------
elev <- elevation_30s(country = "USA", path = "data")
elev <- crop(elev, florida) |> mask(florida)

slope   <- terrain(elev, v = "slope",  unit = "degrees")
aspect  <- terrain(elev, v = "aspect", unit = "radians")
flowdir <- terrain(elev, v = "flowdir")
flowacc <- log10(flowAccumulation(flowdir) + 1)

# Aspect is circular, so split it into linear components
northness <- cos(aspect)
eastness  <- sin(aspect)

terrain_stack <- c(elev, slope, northness, eastness, flowacc)
names(terrain_stack) <- c("elev", "slope", "northness", "eastness", "log_flowacc")
terrain_stack <- resample(terrain_stack, template, method = "bilinear")

# ---- 3. Distance to roads (computed in a planar CRS, meters) -------------
planar_crs <- "EPSG:32617"  # UTM 17N

fl_roads      <- primary_secondary_roads(state = "FL")
roads_proj    <- vect(st_transform(fl_roads, planar_crs))
template_proj <- project(template, planar_crs)

roads_rast    <- rasterize(roads_proj, template_proj, field = 1)
road_dist     <- distance(roads_rast)
road_dist     <- project(road_dist, template) |> mask(florida)
names(road_dist) <- "road_dist_m"

# ---- 4. NLCD land cover (majority class per ~1 km cell) ------------------
nlcd <- rast(nlcd_path)
nlcd <- crop(nlcd, project(florida, crs(nlcd)))
nlcd <- project(nlcd, template, method = "mode")  # 'mode' keeps categories
nlcd <- mask(nlcd, florida)
names(nlcd) <- "landcover"

# ---- 5. Stack and save ----------------------------------------------------
predictors <- c(bioclim, terrain_stack, road_dist, nlcd)
writeRaster(predictors, "outputs/predictors.tif", overwrite = TRUE)

print(predictors)
