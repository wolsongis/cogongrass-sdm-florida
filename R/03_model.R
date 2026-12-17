# 03_model.R
# Spatial thinning, background sampling, collinearity screening, and a
# Random Forest model tuned and evaluated with nested spatial cross-validation.

library(terra)
library(usdm)
library(mlr3)
library(mlr3learners)
library(mlr3spatiotempcv)
library(mlr3tuning)
library(paradox)
library(ranger)

set.seed(42)

predictors <- rast("outputs/predictors.tif")
cogon      <- read.csv("outputs/occurrences_clean.csv")

# Land cover classes that define the modeling domain. Presences and background
# points are both restricted to these classes so that land cover cannot
# separate the two groups by design.
#   21 developed open space (includes road rights-of-way)
#   41-43 forest, 52 shrub, 71 grassland, 81-82 agriculture, 90/95 wetlands
domain_classes <- c(21, 41, 42, 43, 52, 71, 81, 82, 90, 95)

domain <- ifel(predictors$landcover %in% domain_classes, 1, NA)

# ---- 1. Presences: thin to one record per raster cell ---------------------
pres_cells <- cellFromXY(domain, as.matrix(cogon[, c("x", "y")]))
pres_cells <- unique(pres_cells[!is.na(pres_cells)])
pres_cells <- pres_cells[!is.na(domain[pres_cells][, 1])]

cat("Presence cells after thinning and domain filter:", length(pres_cells), "\n")

# ---- 2. Background points: 2x presences, excluding presence cells --------
bg_mask <- domain
bg_mask[pres_cells] <- NA

bg_pts   <- spatSample(bg_mask, size = length(pres_cells) * 2,
                       method = "random", na.rm = TRUE, as.points = TRUE)
bg_cells <- cellFromXY(domain, crds(bg_pts))

# ---- 3. Build model data frame -------------------------------------------
make_df <- function(cells, label) {
  df <- as.data.frame(predictors[cells])
  df <- cbind(xyFromCell(predictors, cells), df)
  df$presence <- label
  df
}

model_df <- rbind(make_df(pres_cells, 1), make_df(bg_cells, 0))
model_df <- model_df[complete.cases(model_df), ]
model_df$presence  <- factor(model_df$presence, levels = c(0, 1))
model_df$landcover <- factor(model_df$landcover, levels = domain_classes)

print(table(model_df$presence))

# ---- 4. Collinearity screening (numeric predictors, |r| > 0.7) -----------
numeric_cols <- setdiff(names(predictors), "landcover")
v1 <- vifcor(model_df[, numeric_cols], th = 0.7)
print(v1)

selected_vars <- c(as.character(v1@results$Variables), "landcover")
model_df <- model_df[, c("x", "y", selected_vars, "presence")]

# ---- 5. Spatial task and learner -----------------------------------------
task <- as_task_classif_st(
  model_df,
  target             = "presence",
  positive           = "1",
  coordinate_names   = c("x", "y"),
  coords_as_features = FALSE,
  crs                = "EPSG:4326"
)

learner <- lrn("classif.ranger", predict_type = "prob",
               importance = "permutation", num.trees = 500)

search_space <- ps(
  mtry            = p_int(lower = 1, upper = length(selected_vars)),
  min.node.size   = p_int(lower = 1, upper = 10),
  sample.fraction = p_dbl(lower = 0.2, upper = 0.9)
)

at <- auto_tuner(
  tuner        = tnr("random_search"),
  learner      = learner,
  resampling   = rsmp("spcv_coords", folds = 5),   # inner loop: tuning
  measure      = msr("classif.auc"),
  terminator   = trm("evals", n_evals = 100),
  search_space = search_space
)

# ---- 6. Nested spatial CV: unbiased performance estimate ------------------
# Optional speed-up: future::plan("multisession")
outer <- rsmp("spcv_coords", folds = 5)            # outer loop: evaluation
rr    <- resample(task, at, outer, store_models = FALSE)

fold_auc <- rr$score(msr("classif.auc"))$classif.auc
metrics  <- data.frame(
  metric = c("spatial_cv_auc_mean", "spatial_cv_auc_sd",
             "n_presence", "n_background"),
  value  = c(mean(fold_auc), sd(fold_auc),
             sum(model_df$presence == 1), sum(model_df$presence == 0))
)
print(metrics)
write.csv(metrics, "outputs/metrics.csv", row.names = FALSE)

# ---- 7. Final model on all data ------------------------------------------
at$train(task)
print(at$tuning_result)

importance <- at$learner$model$variable.importance
importance <- data.frame(variable = names(importance), importance = importance)
importance <- importance[order(-importance$importance), ]
write.csv(importance, "outputs/variable_importance.csv", row.names = FALSE)

saveRDS(list(model          = at$learner,
             selected_vars  = selected_vars,
             domain_classes = domain_classes),
        "outputs/final_model.rds")
