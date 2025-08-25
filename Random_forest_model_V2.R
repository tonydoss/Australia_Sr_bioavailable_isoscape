# ================================================
# Sr Isoscape Modelling – Optimised Script with Caching
# ================================================

# --- Load Required Libraries ---####
suppressPackageStartupMessages({
  library(tidyverse)
  library(terra)
  library(sf)
  library(randomForest)
  library(ranger)
  library(caret)
  library(VSURF)
  library(parallel)
  library(doParallel)
  library(readxl)
  library(rnaturalearth)
  library(viridis)
  library(pbapply)
  library(raster)
  library(rnaturalearthdata)
  library(ggplot2)
  library(patchwork)
  library(glue)
  library(pdp)
  library(rlang)
  library(Metrics)
  library(furrr)
})

# Preparing the data ####
# ------------------------------------------------------------------
# Raster layers and their descriptions
# ------------------------------------------------------------------

# 87Sr/86Sr Model (Bataille et al. 2020)
# rm1        : Global median bedrock model 87Sr/86Sr
# srsrq1    : Global Q1 (25th percentile) bedrock model 87Sr/86Sr
# srsrq3    : Global Q3 (75th percentile) bedrock model 87Sr/86Sr

# Geological Age from GLiM (Hartmann & Moosdorf 2012; Bataille et al. 2020)
# meanage_geol : Global mean geological age (Myr)
# minage_geol  : Global minimum geological age (Myr)
# maxage_geol  : Global maximum geological age (Myr)

# Terrane Age (Mooney et al. 1988)
# age       : Global mean terrane age (Myr)

# Unconsolidated Sediments (Börker et al., 2018)
# GUM       : Global unconsolidated sediment type mask

# Geophysical and Topographic Covariates
# bouger    : Global Bouguer gravity anomaly (Balmino et al., 2012)
# elevation : Global elevation in metres (Jarvis et al., 2008)
#
# Climate Variables (Harris et al., 2020; Trabucco & Zomer, 2019)
# mat       : Mean annual temperature (°C)
# map       : Mean annual precipitation (mm/yr)
# ai        : Aridity Index = MAP / MAE
# pet       : Mean annual potential evapotranspiration (mm/day)

# Atmospheric Deposition (Chien et al., 2016; Brahney et al., 2015)
# dust      : Dust deposition (g/m²/year)
# salt      : Sea salt aerosol deposition (g/m²/year)
# distance  : Distance to coastline or transport simulation proxy
# volc      : Volcanic S deposition (kg/m²/s)
# fire      : Black carbon from biomass burning (kg/m²/s)
# foss      : Black carbon from fossil fuels (kg/m²/s)

# Soil Properties (Hengl et al., 2021; SoilGrids, 5–15 cm depth)
# clay      : Clay fraction (%)
# ph        : Soil pH (H2O) ×10 transformed to standard scale
# cec       : Cation exchange capacity (cmol+/kg)
# bulk      : Bulk density (g/cm³)
# ocs       : Organic carbon content (%)
## --- Load Raster Stack ---####
raster_dir <- "C:/Users/Anthony/OneDrive - University of Wollongong/R/Sr isoscape workshop/Day 1/RF_isoscape_V2/Projected_rasters/"
raster_files <- c(
  rm1 = "rm1_reproj.tif", srsrq1 = "srsrq1.tif", srsrq3 = "srsrq3.tif",
  meanage_geol = "agemean.tif", minage_geol = "agemin.tif", maxage_geol = "agemax.tif",
  age = "basement_age_reproj.tif", GUM = "gum_mask3.tif", bouger = "bouger_reproj.tif",
  elevation = "elevation_reproj.tif", mat = "mat_reproj.tif", map = "map_reproj.tif",
  ai = "r.ai.tif", pet = "r.pet.tif", dust = "dust_dep_reproj.tif",
  salt = "seasalt_dep_reproj.tif", distance = "r.distance1.tif",
  volc = "volc_dep_reproj.tif", fire = "fire_dep_reproj.tif",
  foss = "fossilfuels_dep_reproj.tif", clay = "r.clay.tif",
  ph = "r.ph10.tif", cec = "r.cec.tif", bulk = "r.bulk.tif", ocs = "r.ocs.tif"
)
raster_list <- map(raster_files, ~ terra::rast(file.path(raster_dir, .x)))
names(raster_list) <- names(raster_files)
list2env(raster_list, .GlobalEnv)

## --- Load and Prepare Training Data ---####
sr_orig <- read_excel("Bioavailable_Sr_database_20240201.xlsx", sheet = "IsoBank_cleanish") %>%
  filter(if_all(c(Latitude, Longitude, X87Sr_86Sr), ~ !is.na(.))) %>%
  as.data.frame()

sr_proj <- st_as_sf(sr_orig, coords = c("Longitude", "Latitude"), crs = 4326) %>%
  st_transform("+proj=eck4 +lon_0=0 +x_0=0 +y_0=0 +ellps=WGS84 +units=m +no_defs")
plot(sr_proj$X87Sr_86Sr)

## --- Extract Covariates ---####
# source("Extract_function.R")
# covariate_matrix <- map_dfc(names(raster_list), ~ setNames(extract_nearest_non_na(sr_proj, raster_list[[.x]]), .x))
# coords <- st_coordinates(sr_proj)
# sr_data <- bind_cols(sr_orig[, c("Latitude", "Longitude", "X87Sr_86Sr")], as.data.frame(coords), covariate_matrix) %>%
#   filter(X87Sr_86Sr != 0) %>%
#   drop_na()
# # Save table into directory for future use
# write.table(sr_data,"sr_data.txt",sep="\t",col.names=T,row.names=F,quote=F)

#If you want to bypass the time-consuming "Extract Covariates" Step, 
#you can directly run the following line to load the table.
sr_data<-read.table("sr_data.txt",sep="\t",h=T)

## --- Aggregate by Location ---####
sr_agg <- sr_data %>%
  group_by(Latitude, Longitude) %>%
  summarise(across(X87Sr_86Sr:last_col(), \(x) median(x, na.rm = TRUE)), .groups = "drop")

# --- Correlation Filtering ---####
cor_matrix <- cor(dplyr::select(sr_agg, -Latitude, -Longitude, -X87Sr_86Sr))
high_cor_vars <- findCorrelation(cor_matrix, cutoff = 0.9, names = TRUE)
sr_agg_filtered <- sr_agg %>%
  dplyr::select(-Latitude, -Longitude, -X, -Y, -meanage_geol, -rm1) %>%
  drop_na()

# --- Variable Selection with VSURF ---####
set.seed(1)
x_vars <- dplyr::select(sr_agg_filtered, -X87Sr_86Sr)

vsurf_result <- VSURF(
  x = x_vars,
  y = sr_agg_filtered$X87Sr_86Sr,
  # mtry = max(floor(ncol(sr_agg_filtered)/3), 1),
  mtry = max(floor(ncol(x_vars)/3), 1),
  ntree.thres = 1000,
  ntree.interp = 1000,
  ntree.pred = 1000,
  nfor.thres = 20,
  nfor.interp = 10,
  nfor.pred = 10,
  nsd = 2,
  nmin = 1,
  nmj = 1,
  RFimplem = "ranger",
  parallel = TRUE,
  # ncores = detectCores() - 1,
  ncores = max(1, detectCores() - 1),
  clusterType = "PSOCK"
)

selected_vars <- names(x_vars)[vsurf_result$varselect.pred]
# Display the selected variables by the VSURF algorithm
selected_vars

plot(vsurf_result)

# --- Model Training with caret ---####
train_data <- dplyr::select(sr_agg_filtered, X87Sr_86Sr, all_of(selected_vars))

fit_control <- trainControl(# Specify the resampling method for model evaluation
  method = "repeatedcv",  # 10-fold Crossvalidation
  # Number of folds in cross-validation
  number = 10,
  # Number of times to repeat the cross-validation process
  repeats = 5,  # Repeated ten times
  # Set to FALSE to suppress training progress output
  verboseIter = FALSE,
  # Specify the type of summary to be returned
  returnResamp = "final",
  # Save predictions for all models during resampling
  savePredictions = "all",
  # Allow parallel computation (if a parallel backend is registered)
  allowParallel = TRUE
)

# Set up parallel backend
cl <- makePSOCKcluster(parallel::detectCores() - 1)
registerDoParallel(cl)

# best_mtry <- tuneRF(train_data[, -1], train_data$X87Sr_86Sr, ntree = 3000, stepFactor = 1, improve = 1e-7)[1]
# mtry <- best_mtry[1]  # Extract the best mtry value
best_mtry <- tuneRF(
  x = train_data[, -1],
  y = train_data$X87Sr_86Sr,
  ntreeTry = 500,
  stepFactor = 1.5,
  improve = 0.01,
  trace = TRUE,
  doBest = FALSE
)

# Get best mtry from the row with minimum OOB error
mtry <- best_mtry[which.min(best_mtry[, 2]), 1]

# Create a tuning grid for the random forest model with the selected mtry value
# tunegrid <- expand.grid(.mtry = mtry)
tunegrid <- expand.grid(.mtry = mtry, .splitrule = "variance", .min.node.size = 1)

# rf_model <- train(
#   X87Sr_86Sr ~ ., data = train_data, ntree=3000, method = "rf",
#   importance = T, tuneLength = 1,
#   number = 10,    # or however many folds you want
#   tuneGrid=tunegrid,trControl= fit_control
# )
rf_model <- train(
  X87Sr_86Sr ~ ., 
  data = train_data, 
  method = "ranger",
  trControl = fit_control,
  tuneGrid = tunegrid,
  importance = "impurity",   # or "permutation"
  num.trees = 3000
)

# Now stop parallel backend
stopCluster(cl)
registerDoSEQ()

save(rf_model, file = "RF_all.RData")
print(rf_model)


# Extract observed vs predicted data
obs_vs_pred <- rf_model$pred[, c("obs", "pred")]
# Save predicted vs observed values to CSV
write.csv(obs_vs_pred, file = "Output//predicted_vs_observed.csv", row.names = FALSE)

# Model Performance ####
# Load your predicted vs observed data
df <- obs_vs_pred
# # Check column names
# names(df)
# Assuming columns are named 'pred' and 'obs'
# Remove rows with missing values (if any)
df_clean <- df[!is.na(df$pred) & !is.na(df$obs), ]
# Calculate R²
# r2_value <- cor(df_clean$obs, df_clean$pred)^2
r2_value <- round(rf_model$results$Rsquared, 3)
# Calculate RMSE
rmse_val <- rmse(df_clean$obs, df_clean$pred)
# Calculate MAE
mae_val <- mae(df_clean$obs, df_clean$pred)

# Print results
cat("R²:", round(r2_value, 3), "\n")
cat("RMSE:", round(rmse_val, 5), "\n")
cat("MAE:", round(mae_val, 5), "\n")


# Plot Cross-Validation Results ####
## Create a ggplot scatter plot with regression line####
plot_gg <- ggplot(rf_model$pred, aes(x = pred, y = obs)) +
  geom_point(shape = 15, size = 0.4) +
  geom_smooth(method = "lm", se = FALSE, color = "blue") +
  # xlim(c(0.703, 0.8)) +
  # ylim(c(0.703, 0.8)) +
  labs(x = "87Sr/86Srmod", y = "87Sr/86Srobs") +
  plot_annotation(
    title = glue("R² = {r2_value}")
  ) +
  theme_minimal()

print(plot_gg)

# Save to PDF
ggsave("Output/plot_obs_vs_pred.pdf", plot = plot_gg, width = 8, height = 6, units = "in")

p1 <- ggplot(rf_model$pred, aes(x = obs, y = pred)) +
  geom_bin_2d(binwidth = 0.0005) +
  geom_abline(slope = 1, intercept = 0, linetype = 3) +
  geom_smooth(method = "lm", colour = "black") +
  scale_fill_viridis_c(option = "magma", direction = -1, trans = "sqrt") +
  xlim(c(0.703, 0.8)) +
  ylim(c(0.703, 0.8)) +
  labs(fill = "Count") +
  xlab("87Sr/86Srobs") +
  ylab("87Sr/86Srmod")

p2 <- ggplot(rf_model$pred, aes(x = obs, y = pred - obs)) +
  geom_bin_2d(binwidth = 0.0005, show.legend = FALSE) +
  scale_fill_viridis_c(option = "magma", direction = -1, trans = "sqrt") +
  xlab("87Sr/86Srobs") +
  ylab("Residuals")

cv_folds <- rf_model$control$number

p3 <- p1 / p2 + plot_annotation(
  title = glue("Model performance from {cv_folds}-fold cross-validation (R² = {r2_value})")
)

print(p3)
# Save to PDF
ggsave("Output/plot_residuals.pdf", plot = p3, width = 8, height = 10, units = "in")

# Plot Feature Importance and Partial Dependence ####
## Compute the variable importance using caret ####
var_imp <- varImp(rf_model, scale = TRUE)

# Convert the results into a data frame
imp_df <- as.data.frame(var_imp$importance)

# Create the importance plot
imp<-ggplot(imp_df, aes(x = reorder(rownames(imp_df), Overall), y = Overall)) +
  geom_bar(stat = "identity", fill = "lightblue", color = "black") +
  coord_flip() +  # Flip the axes for better readability
  labs(x = "Predictor Variables", y = "Importance", title = "Variable Importance Plot") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14),
        plot.title = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 10), 
        axis.text.y = element_text(size = 10))

plot(imp)
# Save to PDF
ggsave("Output/plot_importance.pdf", plot = imp, width = 7, height = 5, units = "in")

## Generate partial dependence data for all predictors ####
# Raise memory limit
options(future.globals.maxSize = 2 * 1024^3)  # 2 GB

# Extract just the model to reduce global size
model_final <- rf_model$finalModel

# Custom prediction function
ranger_pred <- function(object, newdata) {
  as.numeric(predict(object, data = newdata)$predictions)
}

# Use future for outer parallelism
plan(multisession, workers = max(1, parallel::detectCores() - 1))

# Run PDP generation in parallel over predictors
partial_data_list <- future_map(
  selected_vars,
  function(predictor) {
    library(ranger)
    partial(
      object = model_final,
      pred.var = predictor,
      pred.fun = ranger_pred,
      train = train_data,
      grid.resolution = 50, 
      parallel = FALSE,     
      progress = "text"
    )
  },
  .options = furrr_options(seed = TRUE)
)

# Name each list element by the predictor variable
names(partial_data_list) <- selected_vars
# Create ggplot for each partial dependence plot (PDP) and histogram
plots <- lapply(names(partial_data_list), function(predictor) {
  partial_data <- partial_data_list[[predictor]]
  x_data <- train_data[[predictor]]
  
  pdp_plot <- ggplot() +
    geom_line(data = partial_data, aes(x = !!sym(predictor), y = yhat), color = "blue", linewidth = 1.2) +
    geom_point(data = partial_data, aes(x = !!sym(predictor), y = yhat), color = "blue", size = 2) +
    scale_y_continuous(limits = c(0.715, 0.730)) +
    labs(x = NULL, y = "Predicted Value") +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 10),
      plot.title = element_blank(),
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.title.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  x_data <- na.omit(train_data[[predictor]])
  
  hist_plot <- ggplot() +
    geom_histogram(data = data.frame(x = x_data), 
                   aes(x = x, y = after_stat(density)), 
                   bins = 30, fill = "lightblue", color = "darkblue", alpha = 0.5) +
    scale_x_continuous() +
    labs(x = predictor, y = "Density") +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 10),
      plot.title = element_blank(),
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 8),
      axis.ticks.x = element_blank()
    )
  
  list(pdp_plot = pdp_plot, hist_plot = hist_plot)
})

# Combine both plots (PDP and histogram) into a single plot with aligned x-axes
combined_plots <- lapply(plots, function(p) {
  p$pdp_plot + p$hist_plot + plot_layout(ncol = 1, heights = c(2, 1))
})

# Combine all plots into a single layout (adjust ncol to 3 or any number for better arrangement)
final_plot <- wrap_plots(combined_plots, ncol = 3)

print(final_plot)
# Save to PDF
ggsave("Output/partial_dependence_plots_and_histograms.pdf", plot = final_plot, width = 7, height = 10, units = "in")

# --- Predict Across Australia ---####
ref_crs <- terra::crs(raster_list$ai)
# reproj_dir <- "Projected_rasters/reprojected/"
# dir.create(reproj_dir, showWarnings = FALSE, recursive = TRUE)
reproj_dir <- raster_dir

project_with_cache <- function(name, rast_obj, ref_crs) {
  out_path <- file.path(reproj_dir, paste0(name, "_reproj.tif"))
  if (file.exists(out_path)) {
    message("Loading cached: ", name)
    terra::rast(out_path)
  } else {
    message("Projecting and saving: ", name)
    r_proj <- terra::project(rast_obj, ref_crs)
    terra::writeRaster(r_proj, out_path, overwrite = TRUE)
    r_proj
  }
}

aligned_list <- pblapply(
  names(raster_list[selected_vars]),
  function(nm) project_with_cache(nm, raster_list[[nm]], ref_crs)
)
names(aligned_list) <- names(raster_list[selected_vars])
predictors <- terra::rast(aligned_list)
names(predictors) <- names(aligned_list)

bbox_vec <- ne_countries(scale = "medium", returnclass = "sf") %>%
  filter(admin == "Australia") %>%
  st_transform(crs = terra::crs(predictors)) %>%
  st_bbox()

# Convert to terra extent using names
aus_extent <- terra::ext(bbox_vec["xmin"], bbox_vec["xmax"], bbox_vec["ymin"], bbox_vec["ymax"])

predictors_crop <- crop(predictors, aus_extent)

prediction <- predict(predictors_crop, rf_model, na.rm = TRUE)
plot(prediction)

# Reproject to Australian Albers (EPSG:3577)
r_proj <- project(prediction, "EPSG:3577")

# Get Australia boundary
aus <- ne_countries(scale = "medium", country = "Australia", returnclass = "sf")
aus_proj <- st_transform(aus, crs(r_proj))

# Crop and mask raster to Australia
r_crop <- crop(r_proj, vect(aus_proj))
r_masked <- mask(r_crop, vect(aus_proj))
r_aus <- trim(r_masked)  # <-- This removes all-NA margins

# Plot
plot(r_aus, col = viridis(100), ylim = c(-5e6, Inf))

# Save plot as PNG
png("Output/isoscape_global.png", width = 800, height = 600)
plot(r_aus, col = viridis(100), ylim = c(-5e6, Inf))
dev.off()

# Create "Output" folder if it doesn't exist
if (!dir.exists("Output")) dir.create("Output")
# Save
writeRaster(r_aus, "Output\\rf_all_pred_V2.tif", overwrite = TRUE)

# --- Quantile RF for Uncertainty (terra-native) ---####
## --- Train Quantile Regression Forest for Uncertainty Estimation ---####
qrf_model <- ranger(
  X87Sr_86Sr ~ ., 
  data = train_data, 
  quantreg = TRUE, 
  num.trees = 100,
  # mtry = best_mtry  # Reuse tuned value
  mtry = mtry  # Reuse tuned value
)

## --- Generate Uncertainty Raster ---####
px_df <- as.data.frame(predictors_crop, xy = FALSE, na.rm = FALSE)
complete_idx <- which(complete.cases(px_df))
chunks <- split(complete_idx, ceiling(seq_along(complete_idx) / 100000))

uncertainty_vector <- rep(NA, nrow(px_df))

# Create a function to process each chunk
compute_uncertainty <- function(chunk) {
  d <- px_df[chunk, , drop = FALSE]
  q_lo <- predict(qrf_model, data = d, type = "quantiles", quantiles = 0.159)$predictions
  q_hi <- predict(qrf_model, data = d, type = "quantiles", quantiles = 0.841)$predictions
  (q_hi - q_lo) / 2
}

# Set up parallel backend
n_cores <- detectCores() - 1
cl <- makeCluster(n_cores)
clusterExport(cl, varlist = c("px_df", "qrf_model", "compute_uncertainty"))
clusterEvalQ(cl, library(ranger))

# Run in parallel
uncertainty_chunks <- pblapply(chunks, compute_uncertainty, cl = cl)
stopCluster(cl)

# Combine results
uncertainty_vector[complete_idx] <- unlist(uncertainty_chunks)

# Create a new SpatRaster using the original template
se_raster <- predictors_crop[[1]]  # Use any layer just to get dimensions/extent
values(se_raster) <- uncertainty_vector

# Reproject to Australian Albers (EPSG:3577)
rsd_proj <- project(se_raster, "EPSG:3577")

aus_proj <- st_transform(aus, crs(rsd_proj))

# Crop and mask raster to Australia
r_crop <- crop(rsd_proj, vect(aus_proj))
r_masked <- mask(r_crop, vect(aus_proj))
rsd_aus <- trim(r_masked)  # <-- This removes all-NA margins

# Plot
plot(rsd_aus, col = viridis(100), ylim = c(-5e6, Inf))

# Save plot as PNG
png("Output/isoscape_sd_global.png", width = 800, height = 600)
plot(rsd_aus, col = viridis(100), ylim = c(-5e6, Inf))
dev.off()

# Save
writeRaster(rsd_aus, "Output\\rf_all_sd_V2.tif", overwrite = TRUE)
