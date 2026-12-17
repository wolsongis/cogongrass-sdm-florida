# 04_predict_map.R
# Predict habitat suitability across Florida and export figures.

library(terra)
library(sf)
library(ggplot2)

predictors <- rast("outputs/predictors.tif")
florida    <- vect("outputs/florida.gpkg")
fit        <- readRDS("outputs/final_model.rds")
importance <- read.csv("outputs/variable_importance.csv")

lc_levels <- as.character(fit$domain_classes)
pred_stack <- predictors[[fit$selected_vars]]

# Cells outside the modeling domain (water, dense urban, barren) return NA
predict_fun <- function(model, newdata, ...) {
  newdata <- as.data.frame(newdata)
  newdata$landcover <- factor(newdata$landcover, levels = lc_levels)
  p  <- rep(NA_real_, nrow(newdata))
  ok <- complete.cases(newdata)
  if (any(ok)) p[ok] <- model$predict_newdata(newdata[ok, ])$prob[, "1"]
  p
}

suitability <- predict(pred_stack, fit$model, fun = predict_fun, na.rm = TRUE)
names(suitability) <- "suitability"
writeRaster(suitability, "outputs/suitability.tif", overwrite = TRUE)

# ---- Suitability map ------------------------------------------------------
png("figures/suitability_map.png", width = 2100, height = 2100, res = 300)
plot(suitability, main = "Cogongrass habitat suitability, Florida",
     col = hcl.colors(100, "RdYlGn", rev = TRUE), range = c(0, 1))
lines(florida, col = "gray30")
dev.off()

# ---- Variable importance --------------------------------------------------
p <- ggplot(importance, aes(x = reorder(variable, importance), y = importance)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(title = "Variable importance (permutation)",
       x = NULL, y = "Mean decrease in accuracy") +
  theme_minimal()

ggsave("figures/variable_importance.png", p, width = 6, height = 5, dpi = 300)
