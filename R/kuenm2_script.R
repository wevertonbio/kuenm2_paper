################################################################################
#                                                                              #
# KUENM2 - An R package for detailed calibration and construction of ENM #     #
#                                                                              #
# Authors:   Weverton Trindade    (wevertonf1993@gmail.com)                    #
#            Luis F. Arias-Giraldo (lfarias.giraldo@gmail.com)                 #
#            Luis Osorio-Olvera (luismurao@gmail.com)                          #
#            A. Townsend Peterson (town@ku.edu)                                #
#            Marlon E. Cobos       (manubio13@gmail.com)                       #
#                                                                              #
################################################################################


# Install package from Github
# remotes::install_github("marlonecobos/kuenm2")

# Install package from CRAN
# install.packages("kuenm2")

# Website
browseURL("https://marlonecobos.github.io/kuenm2/index.html")

#Load packages
library(kuenm2)
library(terra)


# Optional packages (for spatial visualization)
library(RuHere)
library(mapview)
library(profvis)


#Set working directory (OPTIONAL)
getwd() #Working directory
my_dir <- "my_project"
dir.create(my_dir) #Create a directory

# Create folder to save figures
figure_path <- file.path(my_dir, "Figures")
dir.create(figure_path)

#### Import data ####

# Dataframe with occurrences (longitude and latitude)
data(occ_data, package = "kuenm2") #Data example
head(occ_data)
str(occ_data)

# Visualize occurrences in a interactive map
pts <- spatialize(occ_data, long = "x", lat = "y")
plot(pts)

#Raster with environmental variables
var <- terra::rast(system.file("extdata", "Current_variables.tif",
                               package = "kuenm2")) #Data example
plot(var)

# Variables were masked using this calibration area:
ca <- terra::vect(system.file("extdata", "m.gpkg",
                               package = "kuenm2"))
plot(ca)
plot(pts, add = TRUE)

# Remove cell duplicates
# Excluding records that are not exact coordinate duplicates but are located
# within the same pixel.
occ_unique <- remove_cell_duplicates(data = occ_data, x = "x", y = "y",
                                     raster_layer = var)

#### Prepare data for model calibration ####
# Check number of not na cells
global(var, fun="notNA")

#Prepare data for maxnet model
?prepare_data
sp_swd <- prepare_data(algorithm = "maxnet", #Algorithm: maxnet or glm
                       occ = occ_unique, #Dataframe with occurrences
                       species = "Araucaria angustifolia", #Name of the species (OPTIONAL)
                       x = "x", y = "y", #Column names with long and lat
                       raster_variables = var, #SpatRaster of variables
                       min_number = 2,
                       categorical_variables = "SoilType",
                       n_background = 1500, #Number of backgrounds
                       features = c("l", "q", "lq", "lp", "qp", "lqp"), #Feature classes
                       r_multiplier = c(0.1, 0.5, 1, 2, 3)) #Regularization parameters for maxnet
sp_swd
#Calibration data (Sample with data - SWD)
head(sp_swd$calibration_data)
#Candidate models
head(sp_swd$formula_grid)
#Number of candidate models
nrow(sp_swd$formula_grid)

#### Distribution of data for models ####
# Explore spatial distribution
# Create color-blind friendly pallete
cb <- c("#D55E00", "#56B4E9", "#009E73", "#F0E442")
pbg <- explore_partition_geo(data = sp_swd, raster_variables = var[[1]],
                             custom_partition_palette = cb)
# Plot exploration results in geography
terra::plot(pbg)
# Save plot
png(filename = file.path(figure_path, "2. Partition_geo.png"), res = 600,
    units = "in", height = 3.5, width = 7)
terra::plot(
  pbg, nr = 1,
  mar = c(8, 1.5, 2, 0.5),
  plg = list(x = "bottom",
             horiz = FALSE,
             nudge = c(0, -10.5),
             cex = 1.45,
             size = c(1.5, 1)))
dev.off()
#### Explore variable distribution for occurrence and background points ####
?explore_calibration_hist
calib_data <- explore_calibration_hist(data = sp_swd, #Output of prepare_data
                                       include_m = TRUE, #Include entire area?
                                       raster_variables = var) #A SpatRaster of variables)

#Plot
plot_calibration_hist(calib_data,
                      variables = c("bio_1", "bio_12", "SoilType"),
                      lines = FALSE)

# Save plot
png(filename = file.path(figure_path, "2. Histograms.png"),
    res = 600, units = "in", height = 3, width = 7)
par(cex.lab = 1.2,   # axis titles
    cex.axis = 1)  # tick labels
plot_calibration_hist(calib_data,
                      variables = c("bio_1", "bio_12", "SoilType"),
                      lines = FALSE,
                      mfrow = c(1, 3),
                      show_legend = TRUE,
                      legend_position = "right",
                      legend_offset = 0.6)
dev.off()


#### Similarity assessment in partitions ####
# Run extrapolation risk analysis
mop_partition <- explore_partition_extrapolation(data = sp_swd,
                                                 include_test_background = TRUE)
# Simple plot in geographic space
plot_explore_partition(explore_partition = mop_partition, space = "G",
                       type_of_plot = "simple")
# Simple plot in environmental space
plot_explore_partition(explore_partition = mop_partition, space = "E",
                       type_of_plot = "distance",
                       variables = c("bio_7", "bio_15"))

# Save plots
# png(filename = file.path(figure_path, "3.1. Partition_extrapolation_G.png"), res = 600,
#     units = "in", height = 3.5, width = 8)
# plot_explore_partition(explore_partition = mop_partition, space = "G",
#                        type_of_plot = "simple", size_text_legend = 1.7)
# dev.off()

png(filename = file.path(figure_path, "2. Partition_extrapolation_E.png"), res = 600,
    units = "in", height = 3.5, width = 7)
plot_explore_partition(explore_partition = mop_partition, space = "E",
                       type_of_plot = "distance",
                       variables = c("bio_7", "bio_15"),
                       size_text_legend = 1.2,
                       legend.margin = 0.3,
                       legend_bar_spacing = 1.3)
dev.off()



#### Calibrate maxnet models ####
?calibration

# Testing for concave curves
browseURL("https://marlonecobos.github.io/kuenm2/articles/model_calibration.html#concave-curves")

m <- calibration(data = sp_swd, # prepare_data output
                 error_considered = c(10, 15), # values (in %) used to calculate the omission rate.
                 omission_rate = 10, #Omission rate used to select the best models
                 parallel = TRUE, #Run candidate models in parallel?
                 ncores = 10, #Number of cores for parallel processing
                 remove_concave = TRUE, #Whether to test and remove concave curves
                 progress_bar = TRUE) #Whether to show a progress bar
m

# Check time processing and memory usage
time_calibration <- profvis(calibration(data = sp_swd, # prepare_data output
                                        error_considered = c(10, 15), # values (in %) used to calculate the omission rate.
                                        omission_rate = 10, #Omission rate used to select the best models
                                        parallel = TRUE, #Run candidate models in parallel?
                                        ncores = 10, #Number of cores for parallel processing
                                        remove_concave = TRUE, #Whether to test and remove concave curves
                                        progress_bar = TRUE)) #Whether to show a progress bar)
time_calibration


#### Training partition effects ####
# What happens when a particular partition is removed?
# ID of models that were selected
m$selected_models$ID

# Response curves for model 313
partition_response_curves(calibration_results = m,
                          modelID = m$selected_models$ID[1])

# Save calibration data
saveRDS(m, file.path(my_dir, "calibration_data.rds"))
# Load calibration data
m <- readRDS(file.path(my_dir, "calibration_data.rds"))

# Save summary of results
write.csv(m$calibration_results$Summary,
          file.path(my_dir, "calibration_summary.csv"))

#### Fit selected models ####
?kuenm2::fit_selected
m
# Fit
fm <- fit_selected(calibration_results = m, #calibration output
                   n_replicates = 4, #Number of replicates
                   replicate_method = "kfolds") #Replicate type
fm

# Save fitted_model
saveRDS(fm, file.path(my_dir, "fitted_model.rds"))
# Load calibration data
fm <- readRDS(file.path(my_dir, "fitted_model.rds"))

# See names of selected models
names(fm$Models)

# See models inside Model
names(fm$Models$Model_645)

# Get omission error used to select models and calculate the theshold values
fm$omission_rate

# See Thresholds
fm$thresholds

#### Predict selected models for a single scenario ####
?kuenm2::predict_selected
p <- predict_selected(models = fm, #output of fit_selected
                      new_variables = var) # SpatRaster of variables for predicting


#Plot replicates
# Plot replicates
plot(p[[1]]$Replicates)

# Plot consensus between replicates
plot(p[[1]]$Model_consensus)

# Plot consensus between models
plot(p$General_consensus)

# Save general consensus
png(filename = file.path(figure_path, "3. Predictions.png"), res = 600,
    units = "in", height = 5, width = 4.8, pointsize = 8)
plot(p$General_consensus)
dev.off()

#### Binarize predictions ####
# Get omission error used to select models and calculate the thesholds
fm$omission_rate

# Get thresholds
thr <- fm$thresholds$consensus
thr

# Binarize models (mean)
plot(p$General_consensus$mean)
mean_bin <- (p$General_consensus$mean >= thr$mean) * 1
plot(mean_bin)
plot(pts, add = TRUE)
#plot(new_pts, col = "white", add = TRUE)

# Save
png(filename = file.path(figure_path, "3. Binary Predictions.png"), res = 600,
    units = "in", height = 4, width = 4)
plot(mean_bin)
dev.off()


#### Variable response curves ####
# All response curves
all_response_curves(fm)

# Save plot of response curves
png(filename = file.path(figure_path, "3. All_response_curves.png"), res = 600,
    units = "in", height = 2.75, width = 7)
all_response_curves(fm, mfrow = c(1, 3))
dev.off()


# All response curves for model (GAM for variability across replicates)
all_response_curves(fm, modelID = "Model_645", show_variability = TRUE)

# All response curves for model  (add lines for variability across replicates)
all_response_curves(fm, modelID = "Model_645", show_variability = TRUE,
                    show_lines = TRUE)

# Increase area of extrapolation
all_response_curves(fm, extrapolation_factor = 2)

#### Two-Way interaction response plot ####
?kuenm2::bivariate_response

#Response curves (products)
bivariate_response(models = fm, #output of fit_selected
                   modelID = "Model_645", #Which model?
                   variable1 = "bio_1", #Variable in x-axys
                   variable2 = "bio_7") #VAriable in y-axis
bivariate_response(models = fm, #output of fit_selected
                   modelID = "Model_645", #Which model?
                   variable1 = "bio_1", #Variable in x-axys
                   variable2 = "bio_12") #VAriable in y-axis
bivariate_response(models = fm, #output of fit_selected
                   modelID = "Model_645", #Which model?
                   variable1 = "bio_7", #Variable in x-axys
                   variable2 = "bio_12") #VAriable in y-axis


# Save plot of response curves
png(file.path(figure_path, "3. Bivariate response.png"),
    res = 600, units = "in", height = 2.5, width = 7)
layout(matrix(1:4, nrow = 1), widths = c(1, 1, 1, 0.45))
pares <- list(
  c("bio_1", "bio_12"),
  c("bio_1", "bio_7"),
  c("bio_7", "bio_12")
)
for (par_vars in pares) {
  par(mar = c(4, 4, 2, 1))
  bivariate_response(
    models = fm, modelID = "Model_645",
    variable1 = par_vars[1], variable2 = par_vars[2],
    add_bar = FALSE
  )
}
# Shared bar
cores <- hcl.colors(10, "Blue-Yellow")
limites <- seq(0, 1, length.out = 11)
par(mar = c(4, 0, 2, 3))
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))
for (i in seq_along(cores)) {
  rect(0.15, limites[i], 0.45, limites[i + 1],
       col = cores[i], border = NA)
}
rect(0.15, 0, 0.45, 1, border = "black")
axis(4, at = seq(0, 1, 0.2), pos = 0.45, las = 1)
mtext("Suitability", side = 3, line = 0, cex = 0.65)
dev.off()



#### Variable importance ####
?kuenm2::variable_importance
# We can use the var_importance() function to evaluate the relative contribution
# of each variable:
imp_maxnet <- variable_importance(models = fm) #output of fit_selected
# Plot using enmpa package
enmpa::plot_importance(imp_maxnet)

# Save plot of variable importance
png(filename = file.path(figure_path, "3. Variable_importance.png"), res = 600,
    units = "in", height = 4, width = 4)
enmpa::plot_importance(imp_maxnet)
dev.off()

#### Evaluation with independent data ####
# Import independent records (from Neotropic Tree)
data("new_occ", package = "kuenm2")

# See data structure
head(new_occ)

# Check distribution
new_pts <- RuHere::spatialize(new_occ, long = "x", lat = "y")
# mapview(ca, col.regions = "gray", alpha.regions = 0.9, layer.name = "Calibration area") +
#   mapview(pts, col.regions = "forestgreen", alpha.regions = 1, layer.name = "Presence records") +
#   mapview(new_pts, col.regions = "firebrick", alpha.regions = 1, layer.name = "Independent data")

plot(ca)
plot(pts, add = TRUE, col = "#009E73")
plot(new_pts, add = TRUE, col = "#D55E00")

# Extract variables to occurrences
new_data <- extract_occurrence_variables(occ = new_occ, x = "x", y = "y",
                                         raster_variables = var)
head(new_data)

# Evaluate models with independent data
res_ind <- independent_evaluation(fitted_models = fm, new_data = new_data)
# Check results
res_ind$evaluation
# All selected models have significant pROC values, but show higher omission rates
# than expected based on the 10% omission threshold used for calibration

# Any records outside the calibration range?
res_ind$predictions$continuous

# Map predictions
new_pts$predictions <- round(res_ind$predictions$continuous$General_consensus.mean, 3)
mapview(new_pts, zcol = "predictions")

# Check if predictions are classified as suitable
new_pts$suitable <- ifelse(new_pts$predictions >= fm$thresholds$consensus$median,
                           "Suitable", "Unsuitable")
# Map
mapviewOptions(legend.pos = "bottomright")
mapview(ca, col.regions = "gray", alpha.regions = 0.9, layer.name = "Calibration area") +
  mapview(pts, col.regions = "forestgreen", alpha.regions = 1,
          layer.name = "Presence records", cex = 3) +
  mapview(new_pts, zcol = "suitable",
          col.regions = c("#56B4E9", "#D55E00"),
          alpha.regions = 1, layer.name = "Independent data",
          cex = 3)


# Save the data:
saveRDS(fm,
        file.path(my_dir, "fitted_models.rds"))

# Import data
fm <- readRDS(file.path(my_dir, "fitted_models.rds"))


#### Detecting changes in predictions ####
# To compare predictions between two single scenarios representing different time periods
# (e.g., present vs. future)

# Read layers representing future conditions
future_var <- terra::rast(system.file("extdata",
                                      "wc2.1_10m_bioc_ACCESS-CM2_ssp126_2081-2100.tif",
                                      package = "kuenm2"))

# Plot future layers
terra::plot(future_var)

# renaming layers to match names of variables used to fit the model
names(future_var) <- sub("bio0", "bio", names(future_var))
names(future_var) <- sub("bio", "bio_", names(future_var))
names(var)
names(future_var)

# Predict under future environmental conditions
p_future <- predict_selected(models = fm,
                             new_variables = future_var,
                             progress_bar = FALSE)

# Plot consensus (mean)
terra::plot(c(p$General_consensus$mean,
              p_future$General_consensus$mean),
            main = c("Present", "Future (SSP 585, 2081-2100)"))

# Compute changes between scenarios
p_changes <- prediction_changes(current_predictions = p$General_consensus$mean, #Spatraster with current predictions
                                new_predictions = p_future$General_consensus$mean, #Spatraster with future (or past) predictions
                                fitted_models = fm, #fitted_model (used to extract thresholds)
                                predicted_to = "future") #Direction of predictions
# Plot result
terra::plot(p_changes)

#### Project Models to Multiple Scenarios ####
# We have a lot of GCMs...
browseURL("https://www.worldclim.org/data/cmip6/cmip6_clim2.5m.html")


#### Organize and structure future climate variables from WorldClim ####

# Set the input directory containing the raw future climate variables.
# For this example, the data is located in the "inst/extdata" folder.
in_dir <- system.file("extdata", package = "kuenm2")
list.files(in_dir, pattern = "wc2") #Raw variables downloades from WorldClim

# Create a "_variables" folder in your directory to save results
out_dir_future <- file.path("Future_variables")
dir.create(out_dir_future)

#Use this function to Organize and rename the future climate data, structuring it by year and GCM
?organize_future_worldclim
organize_future_worldclim(input_dir = in_dir, #path to the folder containing the variables
                          output_dir = out_dir_future, #folder where the organized data will be saved
                          overwrite = TRUE, static_variables = var$SoilType)
#Check the folder
list.dirs(out_dir_future)
fs::dir_tree(out_dir_future) #Requires fs package

#### Preparation of data for model projections ####
#We already have the variables of the future organized with organize_future_worldclim
#We also need the raw variables of the present in a folder
# Let's save the present variables (var) in a folder
out_dir_current <- "Current_raw"
dir.create(out_dir_current)
# Save current variables in this directory
writeRaster(var, file.path(out_dir_current, "Variables.tif"), overwrite = T)


#Now, we can prepare projections data using fitted models to check variables
?prepare_projection
pr <- prepare_projection(models = fm, #output of fit_selected
                         present_dir = out_dir_current, #Where the current variable is saved?
                         future_dir = out_dir_future, #Where future variables are saved? (nested)
                         future_period = c("2081-2100"), #Periods
                         future_pscen = c("ssp126", "ssp585"), #Socioeconomic pathways
                         future_gcm = c("ACCESS-CM2", "MIROC6"), #GCMS
                         past_dir = NULL, #Where past variables are saved?
                         past_period = NULL, #Periods of past (LGM, MID, etc)
                         past_gcm = NULL) #Past GCMS
pr

#Create folder to save projection results
out_dir <- file.path(my_dir, "Projection_results/Future")
dir.create(out_dir, recursive = TRUE)

#### Project selected models for multiple scenarios ####
?project_selected
ps <- project_selected(models = fm, #output of fit_selected
                      projection_data = pr, #output of prepare_proj
                      out_dir = out_dir,  #Where to save projections?
                      write_replicates = TRUE,  #write the projections for each replicate?
                      overwrite = TRUE)
#Writing replicates is useful if you want to check the variance coming from differente replicates

#See object
ps
#See files
list.files(out_dir, recursive = TRUE)
fs::dir_tree(out_dir)

#Import some projections
res_present <- rast("my_project/Projection_results/Future/Present/Present/General_consensus.tif")
res_future <- rast("my_project/Projection_results/Future/Future/2081-2100/ssp585/MIROC6/General_consensus.tif")
par(mfrow = c(1,2)) #Grid of plot
plot(res_present$mean, main = "Present")
plot(res_future$mean, main = "2081-2100 - SSP85 - MIROC 6")
dev.off()

#### Compute areas of contraction, expansion and stability between scenarios ####
?projection_changes
changes <- projection_changes(model_projections = ps, #output of project_selected
                              write_results = FALSE, #write the raster files containing the computed changes?
                              return_raster = TRUE) #return a list containing all the SpatRasters with the computed changes

# Setting colors
changes_col <- colors_for_changes(changes)

#See results
plot(changes_col$Binarized) #SpatRaster with the binarized models for each GCM
plot(changes_col$Results_by_gcm) #SpatRaster with the computed changes for each GCM
plot(changes_col$Results_by_change$`Future_2081-2100_ssp126`) #List containing the SpatRaster with each computed change for each GCM
plot(changes_col$Summary_changes) #SpatRaster with the general summary

# Save summary changes
png(filename = file.path(figure_path, "4. Summary_changes_future.png"), res = 600,
    units = "in", height = 5.5, width = 7)
plot(changes_col$Summary_changes, #SpatRaster with the general summary
     nr = 1,
     mar = c(8, 1.5, 2, 0.5),
     plg = list(
       x = "bottom", horiz = FALSE,
       nudge = c(0, -9),
       cex = 1.45,
       size = c(1.5, 1))
     )
dev.off()

# Save supplementar figures
png(filename = file.path(figure_path, "SX - Changes binarized.png"), res = 600,
    units = "in", height = 7, width = 7)
plot(changes_col$Binarized, #SpatRaster with the general summary
     nr = 2,
     mar = c(2.0, 1.2, 1.6, 0.8),
     cex.main = 0.8,
     plg = list(
       x = "bottom", horiz = FALSE,
       nudge = c(0, -5),
       cex = 1.45,
       size = c(1.5, 1)
     ))
dev.off()

png(filename = file.path(figure_path, "SX - Changes by gcm.png"), res = 600,
    units = "in", height = 10.6, width = 7.2)
plot(changes_col$Results_by_gcm, # SpatRaster with the general summary
     nr = 2,
     mar = c(1.2, 3.0, 1.2, 0.4),
     cex.main = 0.8,
     plg = list(
       x = "bottom", horiz = FALSE,
       nudge = c(0, -6),
       cex = 1.45,
       size = c(1.5, 1)
     ))
dev.off()


png(filename = file.path(figure_path, "SX - Results by change_Future_2081-2100_ssp126.png"), res = 600,
    units = "in", height = 4, width = 10.5)
# Reorder
a <- changes_col$Results_by_change$`Future_2081-2100_ssp126`
a <- a[[c("Stable unsuitable", "Loss", "Stable suitable" )]]
plot(a, #SpatRaster with the general summary
     nr = 1,
     mar = c(1.1, 0.8, 1.2, 0.4),
     cex.main = 0.8,
     plg = list(
       x = "bottom", horiz = FALSE,
       nudge = c(3, -0.35),
       cex = 1.45,
       size = c(1.5, 1)
))
dev.off()

png(filename = file.path(figure_path, "SX - Results by change_Future_2081-2100_ssp585.png"), res = 600,
    units = "in", height = 4, width = 10.5)
# Reorder
a <- changes_col$Results_by_change$`Future_2081-2100_ssp585`
a <- a[[c("Stable unsuitable", "Loss", "Stable suitable" )]]
plot(a, #SpatRaster with the general summary
     nr = 1,
     mar = c(1.1, 0.8, 1.2, 0.4),
     cex.main = 0.8,
     plg = list(
       x = "bottom", horiz = FALSE,
       nudge = c(3, -0.35),
       cex = 1.45,
       size = c(1.5, 1)
     ))
dev.off()

#### Binarize changes based on the agreement among GCMs ####
?binarize_changes
# Areas of suitability (stable suitable + gain)
future_suitable <- binarize_changes(changes_projections = changes_col,
                                    outcome = "suitable",
                                    n_gcms = 2)
plot(future_suitable)

# Areas of gain
future_gain <- binarize_changes(changes_projections = changes_col,
                                outcome = "gain",
                                n_gcms = 2)
plot(future_gain)

# Areas of loss
future_loss <- binarize_changes(changes_projections = changes_col,
                                outcome = "loss",
                                n_gcms = 2)
plot(future_loss)

# Areas of stability
future_stable <- binarize_changes(changes_projections = changes_col,
                                outcome = "stable-suitable",
                                n_gcms = 2)
plot(future_stable)

#### Exploring Model Uncertainty and Variability ####

#### Prediction variance coming from distinct sources in ENMs ####
?projection_variability
v <- projection_variability(model_projections = ps, #output of project_selected
                            consensus = "mean",
                            write_files = FALSE, #write the raster files containing the computed variance?
                            return_rasters = TRUE) #return a list containing all the SpatRasters with the computed variance

# Variability for the present
terra::plot(v$Present, range = c(0, 0.015))

# Variability for Future_2081-2100_ssp126
terra::plot(v$`Future_2081-2100_ssp126`, range = c(0, 0.12))

# Variability for Future_2081-2100_ssp585
terra::plot(v$`Future_2081-2100_ssp585`, range = c(0, 0.12))

# Save one of the variability results
v_to_plot <- c(v$Present$from_replicates,
               v$`Future_2081-2100_ssp585`$from_replicates,
               v$`Future_2081-2100_ssp585`$from_gcms)
names(v_to_plot) <- c("Present (from replicates)",
                      "Future (from replicates)",
                      "Future (from GCMs)")
plot(v_to_plot)
png(filename = file.path(figure_path, "5. Variability_Future_2081-2100_ssp585.png"), res = 600,
    units = "in", height = 2.8, width = 8)
terra::plot(v_to_plot,
            #range = c(0, 0.12),
            nr = 1)
dev.off()

#### Analysis of extrapolation risks using the MOP metric ####
?projection_mop

# maximum annual mean temperature (bio_1) in our model’s calibration data
max(fm$calibration_data$bio_1)

# Import variables from the 2081-2100 period (SSP585, GCM MIROC6)
future_ACCESS_CM2 <- rast(file.path(out_dir_future,
                                    "2081-2100/ssp585/ACCESS-CM2/Variables.tif"))

# Range of values in bio_1
terra::minmax(future_ACCESS_CM2$bio_1)

# Plot
terra::plot(future_ACCESS_CM2$bio_1,
            breaks = c(-Inf, 22.53, Inf))  # Highlight regions with values above 22.53ºC

#Create folder to save MOP results
out_dir_mop <- file.path(my_dir, "MOP_results")
dir.create(out_dir_mop, recursive = TRUE)

# MOP
kmop <- projection_mop(data = fm, projection_data = pr,
                       na_in_range = FALSE,
                       subset_variables = TRUE,
                       calculate_distance = TRUE,
                       where_distance = "all",
                       out_dir = out_dir_mop,
                       type = "detailed",
                       overwrite = TRUE,
                       progress_bar = TRUE)
kmop

# Import results from MOP runs
mop_ssp585_2100 <- import_results(projection = kmop,
                                  future_period = "2081-2100",
                                  future_pscen = "ssp585")

# See types of results
names(mop_ssp585_2100)

# Distances
# Large distance values indicate greater dissimilarity from training conditions, highlighting areas with high extrapolation risk
terra::plot(mop_ssp585_2100$distances)

# Basic
# areas where at least one environmental variable is outside training conditions.
terra::plot(mop_ssp585_2100$basic)

# Simple
# number of environmental variables in the projected area that outside training
# conditions
terra::plot(mop_ssp585_2100$simple)

# Detailed
# Non-analogous conditions towards high values in the ACCESS-CM2 scenario
terra::plot(mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_ACCESS-CM2`)

# Combined
terra::plot(mop_ssp585_2100$towards_low_combined)
terra::plot(mop_ssp585_2100$towards_high_combined)

# Save plots mops
mop_to_save <- c(mop_ssp585_2100$distances$`Future_2081-2100_ssp585_ACCESS-CM2`,
                 mop_ssp585_2100$towards_low_combined$`Future_2081-2100_ssp585_ACCESS-CM2`,
                 mop_ssp585_2100$towards_high_combined$`Future_2081-2100_ssp585_ACCESS-CM2`)
names(mop_to_save) <- c("Distance", "Towards low", "Towards high")
plot(mop_to_save)

png(filename = file.path(figure_path, "5. Mop_distance.png"), res = 600,
    units = "in", height = 3, width = 10.5, pointsize = 14)
terra::plot(mop_to_save, nr = 1)
dev.off()


# However, when examining the response curves, we find that the only variable
# showing real extrapolation is bio_1 (towards low values)
all_response_curves(fm)

# Supplementary figures of MOP
# 2100 - SSP 126
mop_ssp126_2100 <- import_results(projection = kmop,
                                  future_period = "2081-2100",
                                  future_pscen = "ssp126")
ms3 <- list(
  "Distance (ACCESS-CM2)" = mop_ssp126_2100$distances$`Future_2081-2100_ssp126_ACCESS-CM2`,
  "Distance (MIROC6)" = mop_ssp126_2100$distances$`Future_2081-2100_ssp126_MIROC6`,
  "Basic (ACCESS-CM2)" = mop_ssp126_2100$basic$`Future_2081-2100_ssp126_ACCESS-CM2`,
  "Basic (MIROC6)" = mop_ssp126_2100$basic$`Future_2081-2100_ssp126_MIROC6`,
  "simple (ACCESS-CM2)" = mop_ssp126_2100$simple$`Future_2081-2100_ssp126_ACCESS-CM2`,
  "simple (MIROC6)" = mop_ssp126_2100$simple$`Future_2081-2100_ssp126_MIROC6`,
  "Towards low end\n(ACCESS-CM2 - bio_12) " = mop_ssp126_2100$towards_low_end$`Future_2081-2100_ssp126_ACCESS-CM2`$bio_12,
  "Towards high end\n(ACCESS-CM2 - bio_1) " = mop_ssp126_2100$towards_high_end$`Future_2081-2100_ssp126_ACCESS-CM2`$bio_1,
  "Towards high end\n(ACCESS-CM2 - bio_7) " = mop_ssp126_2100$towards_high_end$`Future_2081-2100_ssp126_ACCESS-CM2`$bio_7,
  "Towards high end\n(ACCESS-CM2 - bio_12) " = mop_ssp126_2100$towards_high_end$`Future_2081-2100_ssp126_ACCESS-CM2`$bio_12,
  "Towards high end\n(MIROC6- bio_1) " = mop_ssp126_2100$towards_high_end$`Future_2081-2100_ssp126_MIROC6`$bio_1,
  "Towards high end\n(MIROC6- bio_7) " = mop_ssp126_2100$towards_high_end$`Future_2081-2100_ssp126_MIROC6`$bio_7,
  "Towards high end\n(MIROC6- bio_12) " = mop_ssp126_2100$towards_high_end$`Future_2081-2100_ssp126_MIROC6`$bio_12,
  "Towards low combined\n(ACCESS-CM2)" = mop_ssp126_2100$towards_low_combined$`Future_2081-2100_ssp126_ACCESS-CM2`,
  "Towards high combined\n(ACCESS-CM2)" = mop_ssp126_2100$towards_high_combined$`Future_2081-2100_ssp126_ACCESS-CM2`,
  "Towards high combined\n(MIROC6)" = mop_ssp126_2100$towards_high_combined$`Future_2081-2100_ssp126_MIROC6`) |>
  rast()
plot(ms3)

png(filename = file.path(figure_path, "SX - MOPS_Future_2081-2100_ssp126.png"), res = 600,
    units = "in", height = 8, width = 9.9)
plot(ms3, nr = 4, cex.main = 0.8)
dev.off()


# 2100 - SSP 585
mop_ssp585_2100 <- import_results(projection = kmop,
                                  future_period = "2081-2100",
                                  future_pscen = "ssp585")
ms4 <- list(
  "Distance (ACCESS-CM2)" = mop_ssp585_2100$distances$`Future_2081-2100_ssp585_ACCESS-CM2`,
  "Distance (MIROC6)" = mop_ssp585_2100$distances$`Future_2081-2100_ssp585_MIROC6`,
  "Basic (ACCESS-CM2)" = mop_ssp585_2100$basic$`Future_2081-2100_ssp585_ACCESS-CM2`,
  "Basic (MIROC6)" = mop_ssp585_2100$basic$`Future_2081-2100_ssp585_MIROC6`,
  "simple (ACCESS-CM2)" = mop_ssp585_2100$simple$`Future_2081-2100_ssp585_ACCESS-CM2`,
  "simple (MIROC6)" = mop_ssp585_2100$simple$`Future_2081-2100_ssp585_MIROC6`,
  "Towards low end\n(ACCESS-CM2 - bio_12) " = mop_ssp585_2100$towards_low_end$`Future_2081-2100_ssp585_ACCESS-CM2`$bio_12,
  "Towards high end\n(ACCESS-CM2 - bio_1) " = mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_ACCESS-CM2`$bio_1,
  "Towards high end\n(ACCESS-CM2 - bio_7) " = mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_ACCESS-CM2`$bio_7,
  "Towards high end\n(ACCESS-CM2 - bio_12) " = mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_ACCESS-CM2`$bio_12,
  "Towards high end\n(MIROC6- bio_1) " = mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_MIROC6`$bio_1,
  "Towards high end\n(MIROC6- bio_7) " = mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_MIROC6`$bio_7,
  "Towards high end\n(MIROC6- bio_12) " = mop_ssp585_2100$towards_high_end$`Future_2081-2100_ssp585_MIROC6`$bio_12,
  "Towards low combined\n(ACCESS-CM2)" = mop_ssp585_2100$towards_low_combined$`Future_2081-2100_ssp585_ACCESS-CM2`,
  "Towards high combined\n(ACCESS-CM2)" = mop_ssp585_2100$towards_high_combined$`Future_2081-2100_ssp585_ACCESS-CM2`,
  "Towards high combined\n(MIROC6)" = mop_ssp585_2100$towards_high_combined$`Future_2081-2100_ssp585_MIROC6`) |>
  rast()
plot(ms4)

png(filename = file.path(figure_path, "SX - MOPS_Future_2081-2100_ssp585.png"), res = 600,
    units = "in", height = 8, width = 10)
plot(ms4, nr = 4, cex.main = 0.8)
dev.off()



#### Projections for past climates (LGM from CHELSA) ####

# In this example, we use present and LGM variables from CHELSA
# located in the "inst/extdata" folder of the package.
# See the vignette for more details about how they were downloaded and processed
# https://marlonecobos.github.io/kuenm2/articles/projections_chelsa.html
present_lgm_dir <- system.file("extdata", package = "kuenm2")

# Define an output directory
out_dir <- file.path(my_dir, "Projection_variables")

# List files for present-day conditions
present_list <- list.files(path = present_lgm_dir,
                           pattern = "Current_CHELSA", # Select only CHELSA present-day files
                           full.names = TRUE)

# List files for LGM conditions
lgm_list <- list.files(path = present_lgm_dir,
                       pattern = "LGM", # Select only LGM files
                       full.names = TRUE)

# Organize variables for projection
organize_for_projection(output_dir = out_dir,
                        variable_names = c("bio1", "bio7", "bio12", "bio15"),
                        present_file = present_list,
                        past_files = lgm_list,
                        past_period = "LGM",
                        past_gcm = c("CCSM4", "MIROC-ESM",
                                     "MPI-ESM-P", "MRI-CGCM3"),
                        resample_to_present = TRUE,
                        overwrite = TRUE)
# Check the folder
fs::dir_tree(out_dir)


# Let’s import a fitted_model object provided as example data in kuenm2.
# This object was created in a process that used current variables from CHELSA
data(fitted_model_chelsa, package = "kuenm2")

# Now, let’s prepare data for model projections to multiple scenarios.
# Define present_dir and past_dir
in_dir_present <- file.path(out_dir, "Present")
in_dir_past <- file.path(out_dir, "Past")

# Prepare projections using fitted models to check variables
pr_past <- prepare_projection(models = fitted_model_chelsa,
                         present_dir = in_dir_present,  # Directory with present variables
                         past_dir = in_dir_past,
                         past_period = "LGM",
                         past_gcm = c("CCSM4", "MIROC-ESM",
                                      "MPI-ESM-P", "MRI-CGCM3"),
                         future_dir = NULL,  # NULL because we won't project to the Future
                         future_period = NULL,
                         future_pscen = NULL,
                         future_gcm = NULL)
pr_past

# Projecting models
out_dir_projections <- file.path(my_dir, "Projection_results/Past")
dir.create(out_dir_projections, recursive = TRUE)

# Project selected models to multiple scenarios
p_past <- project_selected(models = fitted_model_chelsa,
                      projection_data = pr_past,
                      out_dir = out_dir_projections,
                      write_replicates = TRUE,
                      progress_bar = TRUE,
                      overwrite = TRUE)

# Import mean of each projected scenario
p_mean_past <- import_results(projection = p_past, consensus = "mean")

# Plot all scenarios
terra::plot(p_mean_past, cex.main = 0.8)

# Detecting changes
# Run function to detect changes
changes_past <- projection_changes(model_projections = p_past,
                                   consensus = "mean",
                                   output_dir = out_dir_projections,
                                   write_bin_models = TRUE,  # Write individual binary results
                                   return_raster = TRUE, overwrite = TRUE)

# Set colors
changes_past <- colors_for_changes(changes_projections = changes_past)

# Plot
terra::plot(changes_past$Summary_changes)

# Save past changes
png(filename = file.path(figure_path, "4. Changes_past.png"), res = 600,
    units = "in", height = 4, width = 5, pointsize = 7)
plot(changes_past$Summary_changes, #SpatRaster with the general summary
     plg = list(cex = 1.45,
                size = c(1.5, 1)),
     main = "Past_LGM")
dev.off()

# We can use the binarize_changes() to highlights areas where a specified number
# of GCMs agree on a given outcome in the projected scenario
# For example, here we will highlight areas where ate least 2 scenarions agree
past_suitable <- binarize_changes(changes_projections = changes_past,
                                  outcome = "suitable",
                                  n_gcms = 2)
past_stable <- binarize_changes(changes_projections = changes_past,
                                outcome = "stable-suitable",
                                n_gcms = 2)
past_loss <- binarize_changes(changes_projections = changes_past,
                              outcome = "loss",
                              n_gcms = 2)
past_gain <- binarize_changes(changes_projections = changes_past,
                                outcome = "gain",
                                n_gcms = 2)
# Merge
past_binarized <- c(past_suitable, past_stable, past_loss, past_gain)
names(past_binarized) <- c("Suitable", "Stable", "Loss", "Gain")

# Crop using calibration area
past_binarized <- crop(past_binarized, ca, mask = TRUE)
plot(past_binarized)

# Save binarized changes
png(filename = file.path(figure_path, "4. Binarized_changes_past.png"), res = 600,
    units = "in", height = 4, width = 4, pointsize = 8)
plot(past_binarized, #SpatRaster with the general summary
     plg = list(cex = 1.45,
                size = c(1.5, 1)))
dev.off()

# MOP and variability with past projections
v_past <- projection_variability(model_projections = p_past, #output of project_selected
                                 write_files = FALSE, #write the raster files containing the computed variance?
                                 return_rasters = TRUE) #return a list containing all the SpatRasters with the computed variance

# Variability for the present
terra::plot(v_past$Present, range = c(0, 0.005))

# Save variability results
v_past_to_plot <- c(v_past$Present$from_replicates,
                    v_past$Past_LGM$from_replicates,
                    v_past$Past_LGM$from_gcms)
names(v_past_to_plot) <- c("Present (from replicates)",
                      "Past (from replicates)",
                      "Past (from GCMs)")
plot(v_past_to_plot)
png(filename = file.path(figure_path, "5. Variability_Past.png"), res = 600,
    units = "in", height = 2.8, width = 8)
terra::plot(v_past_to_plot,
            #range = c(0, 0.11),
            nr = 1)
dev.off()

# MOP with past projections
out_dir_mop <- file.path("MOP_results")
kmop_past <- projection_mop(data = fitted_model_chelsa,
                            projection_data = pr_past,
                            na_in_range = FALSE,
                            subset_variables = TRUE,
                            calculate_distance = TRUE,
                            out_dir = out_dir_mop,
                            type = "detailed",
                            overwrite = TRUE,
                            progress_bar = TRUE)
kmop_past

# Import results from MOP runs
mop_past <- import_results(projection = kmop_past,
                           past_period = "LGM")

plot(mop_past$distances$Present)
plot(mop_past$towards_low_combined)
plot(mop_past$towards_low_combined)

# Save plots mops
mop_to_save_past <- c(
  mop_past$distances$`Past_LGM_MIROC-ESM`,
  mop_past$towards_low_combined$`Past_LGM_MIROC-ESM`,
  mop_past$towards_high_combined$`Past_LGM_MIROC-ESM`)

names(mop_to_save_past) <- c("Distance", "Towards low", "Towards high")
plot(mop_to_save_past)

png(filename = file.path(figure_path, "5. Mop_distance_past.png"), res = 600,
    units = "in", height = 3, width = 10.5, pointsize = 14)
terra::plot(mop_to_save_past, nr = 1)
dev.off()


# Supplementary material
# Distance, basic and simples
mop_past_distances <- list(
  "Distance (CCSM4)" = mop_past$distances$Past_LGM_CCSM4,
  "Distance (MIROC-ESM)" = mop_past$distances$`Past_LGM_MIROC-ESM`,
  "Distance (MPI-ESM-P)" = mop_past$distances$`Past_LGM_MPI-ESM-P`,
  "Distance (MRI-CGCM3)" = mop_past$distances$`Past_LGM_MRI-CGCM3`,
  "Basic (CCSM4)" = mop_past$basic$Past_LGM_CCSM4,
  "Basic (MIROC-ESM)" = mop_past$basic$`Past_LGM_MIROC-ESM`,
  "Basic (MPI-ESM-P)" = mop_past$basic$`Past_LGM_MPI-ESM-P`,
  "Basic (MRI-CGCM3)" = mop_past$basic$`Past_LGM_MRI-CGCM3`,
  "Simple (CCSM4)" = mop_past$simple$Past_LGM_CCSM4,
  "Simple (MIROC-ESM)" = mop_past$simple$`Past_LGM_MIROC-ESM`,
  "Simple (MPI-ESM-P)" = mop_past$simple$`Past_LGM_MPI-ESM-P`,
  "Simple (MRI-CGCM3)" = mop_past$simple$`Past_LGM_MRI-CGCM3`) |> rast()
plot(mop_past_distances)
png(filename = file.path(figure_path, "SX - MOPS_Past_distance_basic_simple.png"), res = 600,
    units = "in", height = 8, width = 10)
plot(mop_past_distances, nr = 3, cex.main = 0.8)
dev.off()

# Combined
mop_past_combined <- list(
  "Towards high end\n(CCSM4 - bio_1)" = mop_past$towards_low_end$Past_LGM_CCSM4$bio1,
  "Towards low end\n(CCSM4 - bio_1)" = mop_past$towards_low_end$Past_LGM_CCSM4$bio1,
  "Towards low end\n(MIROC-ESM - bio_1)" = mop_past$towards_low_end$`Past_LGM_MIROC-ESM`$bio1,
  "Towards low end\n(MIROC-ESM - bio_7)" = mop_past$towards_low_end$`Past_LGM_MIROC-ESM`$bio7,
  "Towards low end\n(MPI-ESM-P - bio_1)" = mop_past$towards_low_end$`Past_LGM_MPI-ESM-P`$bio1,
  "Towards low end\n(MPI-ESM-P - bio_7)" = mop_past$towards_low_end$`Past_LGM_MPI-ESM-P`$bio7,
  "Towards low end\n(MRI-CGCM3- bio_1)" = mop_past$towards_low_end$`Past_LGM_MRI-CGCM3`$bio1,
  "Towards low end\n(MRI-CGCM3 - bio_7)" = mop_past$towards_low_end$`Past_LGM_MRI-CGCM3`$bio7,
  "Towards low combined\n(CCSM4)" = mop_past$towards_low_combined$Past_LGM_CCSM4,
  "Towards low combined\n(MIROC-ESM)" = mop_past$towards_low_combined$`Past_LGM_MIROC-ESM`,
  "Towards low combined\n(MPI-ESM-P )" = mop_past$towards_low_combined$`Past_LGM_MPI-ESM-P`,
  "Towards low combined\n(MRI-CGCM3)" = mop_past$towards_low_combined$`Past_LGM_MRI-CGCM3`,
  "Towards high combined\n(CCSM4)" = mop_past$towards_high_combined$Past_LGM_CCSM4,
  "Towards high combined\n(MIROC-ESM)" = mop_past$towards_high_combined$`Past_LGM_MIROC-ESM`,
  # "Towards high combined\n(MPI-ESM-P )" = mop_past$towards_high_combined$`Past_LGM_MPI-ESM-P`,
  "Towards high combined\n(MRI-CGCM3)" = mop_past$towards_high_combined$`Past_LGM_MRI-CGCM3`) |> rast()
plot(mop_past_combined)
png(filename = file.path(figure_path, "SX - MOPS_Past_combined.png"), res = 600,
    units = "in", height = 10, width = 12)
plot(mop_past_combined, nr = 4, cex.main = 0.8)
dev.off()
