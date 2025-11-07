# =============================================================================
# SPDE AR1 Forecast Model - Posit Cloud Version
# =============================================================================
# 
# Spatio-temporal forecasting using INLA with SPDE spatial structure 
# and AR(1) temporal correlation
#
# Author: @bisandr
# Date: 2025-11-05
# Platform: Posit Cloud (posit.cloud)
#
# =============================================================================

cat("\n")
cat("###############################################\n")
cat("#                                              #\n")
cat("#     SPDE AR1 Forecast Model                 #\n")
cat("#     Posit Cloud Version                     #\n")
cat("#                                              #\n")
cat("###############################################\n")
cat("\n")

# =============================================================================
# STEP 1: INSTALL AND LOAD PACKAGES
# =============================================================================

cat("\n=== STEP 1: Package Installation ===\n\n")

# Function to install if not present
install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("Installing %s...\n", pkg))
    install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)
  }
}

# Core packages
cat("Installing core packages...\n")
core_packages <- c("Matrix", "sp", "data.table")
invisible(sapply(core_packages, install_if_missing))

# INLA (special repository)
if (!requireNamespace("INLA", quietly = TRUE)) {
  cat("Installing INLA (this may take 3-5 minutes)...\n")
  install.packages("INLA",
                   repos = c(getOption("repos"), 
                            INLA = "https://inla.r-inla-download.org/R/stable"),
                   dependencies = c("Depends", "Imports"))
}

# Visualization packages
cat("Installing visualization packages...\n")
viz_packages <- c("ggplot2", "reshape2", "viridis", "gridExtra")
invisible(sapply(viz_packages, install_if_missing))

# Optional: plotly for 3D plots
if (!requireNamespace("plotly", quietly = TRUE)) {
  cat("Installing plotly (optional, for 3D plots)...\n")
  tryCatch({
    install.packages("plotly", repos = "https://cloud.r-project.org", quiet = TRUE)
  }, error = function(e) {
    cat("Plotly installation skipped (3D plots will not be available)\n")
  })
}

# Load packages
cat("\nLoading packages...\n")
library(INLA)
library(data.table)
library(ggplot2)
library(reshape2)
library(viridis)
library(gridExtra)

# Test INLA
tryCatch({
  test_mesh <- inla.mesh.2d(loc = cbind(1:5, 1:5), max.edge = c(2, 5))
  cat(sprintf("\n✓ INLA loaded successfully (version %s)\n", packageVersion("INLA")))
}, error = function(e) {
  stop("INLA test failed. Please restart R session and try again.")
})

cat("\n✓ All packages loaded successfully!\n")

# =============================================================================
# STEP 2: SETUP DIRECTORIES
# =============================================================================

cat("\n=== STEP 2: Directory Setup ===\n\n")

dir.create("data", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)
dir.create("output/plots", showWarnings = FALSE, recursive = TRUE)

cat("Directories created:\n")
cat("  - data/       (place your CSV here)\n")
cat("  - output/     (results will be saved here)\n")
cat("  - output/plots/ (visualizations)\n")

cat("\n")
cat("================================================\n")
cat("  UPLOAD YOUR DATA FILE\n")
cat("================================================\n")
cat("\n")
cat("In Posit Cloud:\n")
cat("  1. Click 'Upload' button in Files pane (bottom right)\n")
cat("  2. Select your CSV file\n")
cat("  3. Move/rename it to: data/data.csv\n")
cat("\n")
cat("Your CSV should have:\n")
cat("  - Rows = time trials (chronological order)\n")
cat("  - Columns = spatial locations\n")
cat("  - Values = 0 or 1 (binary outcomes)\n")
cat("  - Example: 370 rows × 50 columns\n")
cat("\n")

# Wait for user to upload data
cat("Press Enter after uploading your data file...\n")
readline()

# =============================================================================
# STEP 3: LOAD AND VALIDATE DATA
# =============================================================================

cat("\n=== STEP 3: Load and Validate Data ===\n\n")

data_file <- "data/data.csv"

if (!file.exists(data_file)) {
  stop("ERROR: data/data.csv not found!\nPlease upload your file and try again.")
}

cat("Loading data...\n")
dt <- fread(data_file, header = TRUE, data.table = FALSE)
y_matrix <- as.matrix(dt)

# Validate binary data
val_unique <- sort(unique(as.vector(y_matrix[!is.na(y_matrix)])))
if (!all(val_unique %in% c(0, 1))) {
  stop(sprintf("Data must contain only 0/1. Found: %s", 
               paste(val_unique, collapse = ", ")))
}

ny <- nrow(y_matrix)
nx <- ncol(y_matrix)
n_total <- ny * nx
n_missing <- sum(is.na(y_matrix))
prop_ones <- mean(y_matrix, na.rm = TRUE)

cat("\n")
cat("================================================\n")
cat("  DATA LOADED SUCCESSFULLY\n")
cat("================================================\n")
cat(sprintf("  Time steps:         %d\n", ny))
cat(sprintf("  Spatial locations:  %d\n", nx))
cat(sprintf("  Total cells:        %s\n", format(n_total, big.mark = ",")))
cat(sprintf("  Missing values:     %d (%.1f%%)\n", n_missing, 100 * n_missing / n_total))
cat(sprintf("  Proportion of 1s:   %.3f\n", prop_ones))
cat("================================================\n")

# Preview
cat("\nData preview (first 5 rows, first 5 columns):\n")
print(head(y_matrix[, 1:min(5, nx)], 5))

# =============================================================================
# STEP 4: CONFIGURE PARAMETERS
# =============================================================================

cat("\n=== STEP 4: Configure Model Parameters ===\n\n")

cat("⚙️  CONFIGURE THESE PARAMETERS:\n")
cat("================================================\n\n")

# Forecast horizon
H_forecast <- 3
cat(sprintf("Forecast horizon: %d time steps\n", H_forecast))

# Grid dimensions for visualization
# ⚠️ IMPORTANT: Adjust these based on your spatial structure!
nx_cols <- 10  # Number of columns in your grid
nx_rows <- ceiling(nx / nx_cols)
cat(sprintf("Visualization grid: %d rows × %d columns\n", nx_rows, nx_cols))

# Mesh parameters
mesh_kwargs <- list(
  max.edge = c(5, 20),  # Inner and outer mesh edge lengths
  cutoff = 1.0          # Minimum distance between mesh nodes
)
cat(sprintf("Mesh max.edge: (%s)\n", paste(mesh_kwargs$max.edge, collapse = ", ")))
cat(sprintf("Mesh cutoff: %.1f\n", mesh_kwargs$cutoff))

# PC priors for spatial field
pcpriors <- list(
  prior.range = c(30, 0.5),  # P(range < 30) = 0.5
  prior.sigma = c(1, 0.01)   # P(sigma > 1) = 0.01
)
cat(sprintf("Prior range: P(range < %.0f) = %.1f\n", 
            pcpriors$prior.range[1], pcpriors$prior.range[2]))
cat(sprintf("Prior sigma: P(sigma > %.0f) = %.2f\n", 
            pcpriors$prior.sigma[1], pcpriors$prior.sigma[2]))

# Spatial coordinates (default: 1D layout)
# For 2D coordinates, provide: coords <- data.frame(x = your_x, y = your_y)
coords <- data.frame(x = seq_len(nx), y = rep(1, nx))
cat(sprintf("Spatial coordinates: 1D layout (%d locations)\n", nx))

cat("\n================================================\n")
cat("Configuration complete!\n")
cat("\nTo modify parameters, edit the values above in the script.\n")

# =============================================================================
# STEP 5: DEFINE MODEL FUNCTION
# =============================================================================

cat("\n=== STEP 5: Define Model Function ===\n\n")

fit_spde_ar1_forecast <- function(y_matrix, coords = NULL, H_forecast = 5,
                                  mesh_kwargs = list(max.edge = c(5, 20), cutoff = 1.0),
                                  pcpriors = list(prior.range = c(30, 0.5), 
                                                  prior.sigma = c(1, 0.01)),
                                  compute_metrics = TRUE, verbose = TRUE) {
  
  ny <- nrow(y_matrix)
  nx <- ncol(y_matrix)
  
  if (verbose) cat(sprintf("\nModel setup: %d time × %d space\n", ny, nx))
  
  # Coordinates
  if (is.null(coords)) {
    coords_grid <- data.frame(x = seq_len(nx), y = rep(1, nx))
  } else {
    coords_grid <- coords
    if (nrow(coords_grid) != nx) {
      stop("coords must have one row per spatial location")
    }
  }
  
  # Vectorize data
  y_obs <- as.integer(as.vector(t(y_matrix)))
  time_index_obs <- rep(1:ny, each = nx)
  coords_rep <- coords_grid[rep(seq_len(nx), times = ny), , drop = FALSE]
  
  # Build mesh
  if (verbose) cat("Building spatial mesh...\n")
  mesh <- do.call(inla.mesh.2d, c(list(loc = as.matrix(coords_grid)), mesh_kwargs))
  if (verbose) cat(sprintf("  Mesh nodes: %d\n", mesh$n))
  
  # SPDE model
  spde <- inla.spde2.pcmatern(mesh,
                              prior.range = pcpriors$prior.range,
                              prior.sigma = pcpriors$prior.sigma)
  
  # Time groups
  ntotal <- ny + H_forecast
  spde_index <- inla.spde.make.index("s", n.spde = spde$n.spde, n.group = ntotal)
  
  # Projection matrices
  if (verbose) cat("Creating projection matrices...\n")
  A_obs <- inla.spde.make.A(mesh, loc = as.matrix(coords_rep), 
                            group = time_index_obs, n.group = ntotal)
  
  coords_pred_rep <- coords_grid[rep(seq_len(nx), times = H_forecast), , drop = FALSE]
  time_index_pred <- rep((ny + 1):ntotal, each = nx)
  A_pred <- inla.spde.make.A(mesh, loc = as.matrix(coords_pred_rep), 
                             group = time_index_pred, n.group = ntotal)
  
  y_all <- c(y_obs, rep(NA_integer_, length(time_index_pred)))
  
  # Data stack
  stk <- inla.stack(
    data = list(y = y_all),
    A = list(rbind(A_obs, A_pred), matrix(1, nrow = length(y_all), ncol = 1)),
    effects = list(s = spde_index, data.frame(intercept = 1))
  )
  
  # Formula
  formula <- y ~ 1 + f(s, model = spde, group = s.group, 
                       control.group = list(model = "ar1"))
  
  # Fit model
  if (verbose) {
    cat("\n")
    cat("================================================\n")
    cat("  FITTING INLA MODEL\n")
    cat("  Expected time: 5-10 minutes\n")
    cat("================================================\n\n")
  }
  
  start_time <- Sys.time()
  
  res <- inla(formula,
              data = inla.stack.data(stk),
              family = "binomial",
              control.family = list(link = "probit"),
              control.predictor = list(A = inla.stack.A(stk), 
                                       compute = TRUE, 
                                       link = 1),
              control.compute = if (compute_metrics) {
                list(waic = TRUE, dic = TRUE, cpo = TRUE)
              } else {
                list()
              },
              verbose = verbose)
  
  elapsed <- difftime(Sys.time(), start_time, units = "mins")
  
  if (verbose) {
    cat("\n")
    cat("================================================\n")
    cat(sprintf("  MODEL COMPLETE (%.1f minutes)\n", elapsed))
    cat("================================================\n\n")
  }
  
  # Extract forecasts
  if (verbose) cat("Extracting forecasts...\n")
  lp_summary <- res$summary.linear.predictor
  n_obs_total <- length(y_all)
  pred_idx_range <- (n_obs_total - length(time_index_pred) + 1):n_obs_total
  eta_mean_pred <- lp_summary$mean[pred_idx_range]
  eta_sd_pred <- lp_summary$sd[pred_idx_range]
  
  # Convert to probability scale
  p_mean_pred <- matrix(pnorm(eta_mean_pred), nrow = H_forecast, ncol = nx, byrow = TRUE)
  p_sd_eta <- matrix(eta_sd_pred, nrow = H_forecast, ncol = nx, byrow = TRUE)
  
  if (verbose) cat("Done!\n")
  
  list(
    inla = res,
    mesh = mesh,
    spde = spde,
    p_mean_forecast = p_mean_pred,
    eta_sd_forecast = p_sd_eta,
    tau_posterior = data.frame(res$summary.fixed["(Intercept)", 
                                                 c("mean", "sd", "0.025quant", "0.975quant")]),
    runtime_minutes = as.numeric(elapsed)
  )
}

cat("Model function defined.\n")

# =============================================================================
# STEP 6: FIT MODEL
# =============================================================================

cat("\n=== STEP 6: Fit Model ===\n\n")

cat("Starting model fitting...\n")
cat("This will take approximately 5-10 minutes.\n")
cat("You can monitor progress in the console.\n\n")

fit <- fit_spde_ar1_forecast(
  y_matrix = y_matrix,
  coords = coords,
  H_forecast = H_forecast,
  mesh_kwargs = mesh_kwargs,
  pcpriors = pcpriors,
  compute_metrics = TRUE,
  verbose = TRUE
)

cat("\n✓ Model fitting complete!\n")
cat(sprintf("Runtime: %.1f minutes\n", fit$runtime_minutes))

# =============================================================================
# STEP 7: MODEL SUMMARY
# =============================================================================

cat("\n=== STEP 7: Model Summary ===\n\n")

cat("================================================\n")
cat("  MODEL FIT STATISTICS\n")
cat("================================================\n")
cat(sprintf("  WAIC:       %.2f\n", fit$inla$waic$waic))
cat(sprintf("  DIC:        %.2f\n", fit$inla$dic$dic))
cat(sprintf("  Mean CPO:   %.4f\n", mean(fit$inla$cpo$cpo, na.rm = TRUE)))
cat(sprintf("  Mesh nodes: %d\n", fit$mesh$n))
cat("================================================\n\n")

cat("FORECAST SUMMARY:\n")
cat("================================================\n")
cat(sprintf("  Horizon:            %d time steps\n", H_forecast))
cat(sprintf("  Spatial locations:  %d\n", nx))
cat(sprintf("  Total predictions:  %d\n", H_forecast * nx))
cat("\n  Predicted probabilities:\n")
cat(sprintf("    Mean:   %.3f\n", mean(fit$p_mean_forecast)))
cat(sprintf("    Std:    %.3f\n", sd(as.vector(fit$p_mean_forecast))))
cat(sprintf("    Min:    %.3f\n", min(fit$p_mean_forecast)))
cat(sprintf("    Max:    %.3f\n", max(fit$p_mean_forecast)))
cat(sprintf("    Median: %.3f\n", median(fit$p_mean_forecast)))
cat("================================================\n\n")

cat("HYPERPARAMETERS:\n")
print(fit$inla$summary.hyperpar)

# =============================================================================
# STEP 8: SAVE RESULTS
# =============================================================================

cat("\n=== STEP 8: Save Results ===\n\n")

out_dir <- "output"

# Forecast probabilities
write.csv(fit$p_mean_forecast, 
          file = file.path(out_dir, sprintf("p_mean_forecast_H%d.csv", H_forecast)), 
          row.names = FALSE)
cat(sprintf("✓ Saved: p_mean_forecast_H%d.csv\n", H_forecast))

# Uncertainties
write.csv(fit$eta_sd_forecast, 
          file = file.path(out_dir, sprintf("eta_sd_forecast_H%d.csv", H_forecast)), 
          row.names = FALSE)
cat(sprintf("✓ Saved: eta_sd_forecast_H%d.csv\n", H_forecast))

# Tau posterior
tau_df <- fit$tau_posterior
tau_df$tau_mean <- -tau_df$mean
tau_df$tau_q025 <- -tau_df$X0.975quant
tau_df$tau_q975 <- -tau_df$X0.025quant
write.csv(tau_df, file = file.path(out_dir, "tau_posterior_summary.csv"), row.names = FALSE)
cat("✓ Saved: tau_posterior_summary.csv\n")

# INLA object
saveRDS(fit$inla, file = file.path(out_dir, "inla_result.rds"))
cat("✓ Saved: inla_result.rds\n")

# Mesh
saveRDS(fit$mesh, file = file.path(out_dir, "mesh.rds"))
cat("✓ Saved: mesh.rds\n")

cat("\n✓ All results saved to output/ directory\n")

# =============================================================================
# STEP 9: CREATE VISUALIZATIONS
# =============================================================================

cat("\n=== STEP 9: Create Visualizations ===\n\n")

# 9.1: Heatmap Grids
cat("Creating heatmap visualizations...\n")

for (t in 1:H_forecast) {
  probs <- fit$p_mean_forecast[t, ]
  prob_matrix <- matrix(probs, nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
  prob_df <- melt(prob_matrix)
  colnames(prob_df) <- c("y", "x", "probability")
  
  p <- ggplot(prob_df, aes(x = x, y = y, fill = probability)) +
    geom_tile(color = "white", size = 0.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                         midpoint = 0.5, limits = c(0, 1), name = "P(Event=1)") +
    labs(title = sprintf("Probability Field - Forecast Time T+%d", t),
         x = "Spatial X", y = "Spatial Y") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          panel.grid = element_blank()) +
    coord_equal()
  
  filename <- file.path("output/plots", sprintf("heatmap_t%d.png", t))
  ggsave(filename, plot = p, width = 8, height = 6, dpi = 300)
  cat(sprintf("  ✓ heatmap_t%d.png\n", t))
}

# 9.2: SPDE Smooth Field
cat("Creating SPDE smooth field...\n")

time_idx <- ny + 1
field_idx <- which(fit$inla$summary.random$s$s.group == time_idx)
spatial_field <- fit$inla$summary.random$s$mean[field_idx]

proj <- inla.mesh.projector(fit$mesh, dims = c(100, 100))
field_proj <- inla.mesh.project(proj, spatial_field)
prob_field <- pnorm(field_proj)

png("output/plots/spde_smooth_field.png", width = 800, height = 600, res = 100)
par(mar = c(4, 4, 3, 1))
image(proj$x, proj$y, prob_field, col = viridis(100),
      xlab = "Spatial X", ylab = "Spatial Y",
      main = "SPDE Smooth Probability Field (T+1)",
      las = 1)
contour(proj$x, proj$y, prob_field, add = TRUE, nlevels = 8, 
        col = "white", lwd = 1.5, labcex = 0.8)
points(coords$x, coords$y, pch = 19, cex = 0.8, col = "red")
dev.off()

cat("  ✓ spde_smooth_field.png\n")

# 9.3: Binary vs Smooth Comparison
cat("Creating comparison plot...\n")

binary_matrix <- matrix(y_matrix[ny, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
binary_df <- melt(binary_matrix)
colnames(binary_df) <- c("y", "x", "value")

p1 <- ggplot(binary_df, aes(x = x, y = y, fill = factor(value))) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_manual(values = c("0" = "#F0F0F0", "1" = "#D73027"),
                    labels = c("0" = "No Event", "1" = "Event"),
                    name = "Outcome") +
  labs(title = sprintf("Binary Observations (Time %d)", ny),
       x = "Spatial X", y = "Spatial Y") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()) +
  coord_equal()

prob_matrix <- matrix(fit$p_mean_forecast[1, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
prob_df <- melt(prob_matrix)
colnames(prob_df) <- c("y", "x", "probability")

p2 <- ggplot(prob_df, aes(x = x, y = y, fill = probability)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                       midpoint = 0.5, limits = c(0, 1), name = "P(Event)") +
  labs(title = "Smooth Probability Field (T+1)",
       x = "Spatial X", y = "Spatial Y") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()) +
  coord_equal()

combined <- grid.arrange(p1, p2, ncol = 2, 
                         top = "Binary Observations vs Smooth Probability Forecast")

ggsave("output/plots/comparison_binary_vs_smooth.png", 
       plot = combined, width = 12, height = 5, dpi = 300)

cat("  ✓ comparison_binary_vs_smooth.png\n")

# 9.4: Uncertainty Map
cat("Creating uncertainty map...\n")

eta_sd <- fit$eta_sd_forecast[1, ]
eta_sd_matrix <- matrix(eta_sd, nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
eta_sd_df <- melt(eta_sd_matrix)
colnames(eta_sd_df) <- c("y", "x", "uncertainty")

p_unc <- ggplot(eta_sd_df, aes(x = x, y = y, fill = uncertainty)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_viridis_c(option = "plasma", direction = -1, name = "SD(η)") +
  labs(title = "Prediction Uncertainty - Forecast T+1",
       subtitle = "Standard deviation on linear predictor scale",
       x = "Spatial X", y = "Spatial Y") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5),
        panel.grid = element_blank()) +
  coord_equal()

ggsave("output/plots/uncertainty_map.png", plot = p_unc, width = 8, height = 6, dpi = 300)

cat("  ✓ uncertainty_map.png\n")

# 9.5: Temporal Evolution
cat("Creating temporal evolution plot...\n")

all_forecasts <- data.frame()
for (t in 1:H_forecast) {
  prob_matrix <- matrix(fit$p_mean_forecast[t, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
  prob_df <- melt(prob_matrix)
  prob_df$time <- sprintf("T+%d", t)
  all_forecasts <- rbind(all_forecasts, prob_df)
}
colnames(all_forecasts) <- c("y", "x", "probability", "time")
all_forecasts$time <- factor(all_forecasts$time, levels = sprintf("T+%d", 1:H_forecast))

p_temp <- ggplot(all_forecasts, aes(x = x, y = y, fill = probability)) +
  geom_tile(color = "white", size = 0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                       midpoint = 0.5, limits = c(0, 1), name = "P(Event=1)") +
  facet_wrap(~time, nrow = 1) +
  labs(title = "Temporal Evolution of Probability Field",
       x = "Spatial X", y = "Spatial Y") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        panel.grid = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) +
  coord_equal()

ggsave("output/plots/temporal_evolution.png", plot = p_temp, 
       width = 4 * H_forecast, height = 5, dpi = 300)

cat("  ✓ temporal_evolution.png\n")

# 9.6: Optional 3D Plot
if (requireNamespace("plotly", quietly = TRUE)) {
  cat("Creating 3D surface plot...\n")
  library(plotly)
  
  prob_matrix <- matrix(fit$p_mean_forecast[1, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
  
  fig <- plot_ly(z = ~prob_matrix, type = "surface",
                 colorscale = list(c(0, "#2166AC"), c(0.5, "#F7F7F7"), c(1, "#B2182B")),
                 colorbar = list(title = "Probability")) %>%
    layout(title = "3D Probability Surface - T+1",
           scene = list(xaxis = list(title = "X"),
                       yaxis = list(title = "Y"),
                       zaxis = list(title = "Probability", range = c(0, 1))))
  
  htmlwidgets::saveWidget(fig, "output/plots/3d_surface.html", selfcontained = TRUE)
  cat("  ✓ 3d_surface.html (open in browser)\n")
}

cat("\n✓ All visualizations saved to output/plots/\n")

# =============================================================================
# STEP 10: SUMMARY
# =============================================================================

cat("\n")
cat("###############################################\n")
cat("#                                              #\n")
cat("#     ANALYSIS COMPLETE!                      #\n")
cat("#                                              #\n")
cat("###############################################\n")
cat("\n")

cat("RESULTS LOCATION:\n")
cat("  • CSV files:         output/\n")
cat("  • Visualizations:    output/plots/\n")
cat("  • R data objects:    output/*.rds\n")
cat("\n")

cat("NEXT STEPS:\n")
cat("  1. Review visualizations in output/plots/\n")
cat("  2. Download results using Files pane\n")
cat("  3. Load INLA object for detailed analysis:\n")
cat("     > inla_model <- readRDS('output/inla_result.rds')\n")
cat("     > summary(inla_model)\n")
cat("\n")

cat("FILES GENERATED:\n")
output_files <- list.files("output", recursive = TRUE)
for (f in output_files) {
  cat(sprintf("  • %s\n", f))
}

cat("\n")
cat(sprintf("Total runtime: %.1f minutes\n", fit$runtime_minutes))
cat("\n")
cat("Analysis completed at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("\n")

# =============================================================================
# END OF SCRIPT
# =============================================================================