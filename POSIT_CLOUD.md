## Standalone R Script for Posit Cloud

Create a new R script file and use this:

```r
# ============================================================================
# SPDE AR1 Forecast Model - Posit Cloud Version
# ============================================================================
# Created: 2025-11-06
# Author: @bisandr
# 
# This script fits a spatio-temporal INLA model with:
# - SPDE spatial structure
# - AR(1) temporal correlation
# - Binary outcomes (0/1)
# - Probit link function
# ============================================================================

# Clear environment
rm(list = ls())
gc()

cat("\n")
cat(rep("=", 80), "\n", sep = "")
cat("  SPDE AR1 FORECAST MODEL\n")
cat("  Posit Cloud Version\n")
cat(rep("=", 80), "\n\n", sep = "")

# ============================================================================
# INSTALL & LOAD PACKAGES
# ============================================================================

cat("Checking and installing packages...\n")

# Required packages
required_packages <- c("INLA", "data.table", "ggplot2", "reshape2", 
                       "viridis", "gridExtra")

# Install INLA if needed
if (!require("INLA", quietly = TRUE)) {
  cat("Installing INLA...\n")
  install.packages("INLA", 
                   repos = c(getOption("repos"), 
                            INLA = "https://inla.r-inla-download.org/R/stable"),
                   dep = TRUE)
}

# Install other packages
for (pkg in setdiff(required_packages, "INLA")) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat(sprintf("Installing %s...\n", pkg))
    install.packages(pkg, dependencies = TRUE, quiet = TRUE)
  }
}

# Load all packages
library(INLA)
library(data.table)
library(ggplot2)
library(reshape2)
library(viridis)
library(gridExtra)

cat("✓ All packages loaded\n\n")

# ============================================================================
# CREATE DIRECTORIES
# ============================================================================

dir.create("data", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)
dir.create("output/plots", showWarnings = FALSE, recursive = TRUE)

cat("✓ Directories created: data/, output/, output/plots/\n\n")

# ============================================================================
# MODEL FUNCTION
# ============================================================================

fit_spde_ar1_forecast <- function(y_matrix,
                                  coords = NULL,
                                  H_forecast = 5,
                                  mesh_kwargs = list(max.edge = c(5, 20), cutoff = 1.0),
                                  pcpriors = list(prior.range = c(30, 0.5), 
                                                  prior.sigma = c(1, 0.01)),
                                  compute_metrics = TRUE,
                                  verbose = TRUE) {

  ny <- nrow(y_matrix)
  nx <- ncol(y_matrix)

  if (verbose) cat(sprintf("Data: %d time steps × %d spatial locations\n", ny, nx))

  # Create or validate coordinates
  if (is.null(coords)) {
    coords_grid <- data.frame(x = seq_len(nx), y = rep(1, nx))
    if (verbose) cat("Using default 1D spatial coordinates\n")
  } else {
    coords_grid <- coords
    if (nrow(coords_grid) != nx) {
      stop("coords must have one row per spatial column (nx).")
    }
  }

  # Vectorize observed data
  y_obs <- as.integer(as.vector(t(y_matrix)))
  time_index_obs <- rep(1:ny, each = nx)
  coords_rep <- coords_grid[rep(seq_len(nx), times = ny), , drop = FALSE]

  # Build spatial mesh
  if (verbose) cat("\nBuilding spatial mesh...\n")
  mesh <- do.call(inla.mesh.2d, c(list(loc = as.matrix(coords_grid)), mesh_kwargs))
  if (verbose) cat(sprintf("  ✓ Mesh created with %d nodes\n", mesh$n))

  # Create SPDE model
  spde <- inla.spde2.pcmatern(mesh,
                              prior.range = pcpriors$prior.range,
                              prior.sigma = pcpriors$prior.sigma)

  # Total time including forecast
  ntotal <- ny + H_forecast

  # Create SPDE index with time grouping
  spde_index <- inla.spde.make.index("s", n.spde = spde$n.spde, n.group = ntotal)

  # Projection matrices
  if (verbose) cat("Creating projection matrices...\n")
  A_obs <- inla.spde.make.A(mesh, 
                            loc = as.matrix(coords_rep), 
                            group = time_index_obs, 
                            n.group = ntotal)

  # Forecast locations
  coords_pred_rep <- coords_grid[rep(seq_len(nx), times = H_forecast), , drop = FALSE]
  time_index_pred <- rep((ny + 1):ntotal, each = nx)
  A_pred <- inla.spde.make.A(mesh, 
                             loc = as.matrix(coords_pred_rep), 
                             group = time_index_pred, 
                             n.group = ntotal)

  # Combine observed and forecast data
  y_all <- c(y_obs, rep(NA_integer_, length(time_index_pred)))
  if (verbose) cat(sprintf("  ✓ Total observations: %d (observed) + %d (forecast)\n", 
                          length(y_obs), length(time_index_pred)))

  # Create data stack
  stk <- inla.stack(
    data = list(y = y_all),
    A = list(rbind(A_obs, A_pred), matrix(1, nrow = length(y_all), ncol = 1)),
    effects = list(s = spde_index, data.frame(intercept = 1))
  )

  # Model formula with AR1 temporal structure
  formula <- y ~ 1 + f(s, model = spde, group = s.group, 
                       control.group = list(model = "ar1"))

  # Fit model
  if (verbose) {
    cat("\n", rep("=", 70), "\n", sep = "")
    cat("  FITTING INLA MODEL\n")
    cat("  This may take 5-15 minutes...\n")
    cat(rep("=", 70), "\n\n", sep = "")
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
    cat("\n", rep("=", 70), "\n", sep = "")
    cat(sprintf("  ✓ Model fitting complete! (%.1f minutes)\n", elapsed))
    cat(rep("=", 70), "\n\n", sep = "")
  }

  # Extract predictions
  if (verbose) cat("Extracting forecasts...\n")
  lp_summary <- res$summary.linear.predictor
  n_obs_total <- length(y_all)
  pred_idx_range <- (n_obs_total - length(time_index_pred) + 1):n_obs_total
  eta_mean_pred <- lp_summary$mean[pred_idx_range]
  eta_sd_pred   <- lp_summary$sd[pred_idx_range]

  # Convert to probability scale (probit link)
  p_mean_pred <- matrix(pnorm(eta_mean_pred), nrow = H_forecast, ncol = nx, byrow = TRUE)
  p_sd_eta <- matrix(eta_sd_pred, nrow = H_forecast, ncol = nx, byrow = TRUE)

  if (verbose) cat("✓ Forecasts extracted\n")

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

# ============================================================================
# LOAD DATA
# ============================================================================

cat(rep("=", 80), "\n", sep = "")
cat("  LOADING DATA\n")
cat(rep("=", 80), "\n\n", sep = "")

data_file <- "data/data.csv"

if (!file.exists(data_file)) {
  stop(sprintf("❌ Data file not found: %s\nPlease place your CSV in the data/ folder.", data_file))
}

cat(sprintf("Loading: %s\n", data_file))
dt <- fread(data_file, header = FALSE, data.table = FALSE)  # No header
y_matrix <- as.matrix(dt)

# Validate binary data
val_unique <- sort(unique(as.vector(y_matrix)))
val_unique <- val_unique[!is.na(val_unique)]

if (!all(val_unique %in% c(0, 1))) {
  stop(sprintf("❌ Unexpected values! Expected 0/1 or NA.\nFound: %s",
               paste(head(val_unique, 20), collapse = ", ")))
}

ny <- nrow(y_matrix)
nx <- ncol(y_matrix)
n_total <- ny * nx
n_missing <- sum(is.na(y_matrix))
prop_ones <- mean(y_matrix, na.rm = TRUE)

cat("\n", rep("-", 80), "\n", sep = "")
cat("  DATA SUMMARY\n")
cat(rep("-", 80), "\n", sep = "")
cat(sprintf("  Dimensions:       %d time × %d space\n", ny, nx))
cat(sprintf("  Total cells:      %s\n", format(n_total, big.mark = ",")))
cat(sprintf("  Missing values:   %d (%.1f%%)\n", n_missing, 100 * n_missing / n_total))
cat(sprintf("  Proportion of 1s: %.3f\n", prop_ones))
cat(rep("-", 80), "\n\n", sep = "")

# ============================================================================
# CONFIGURE PARAMETERS (OPTIMIZED FOR YOUR DATA: 370 × 62)
# ============================================================================

cat(rep("=", 80), "\n", sep = "")
cat("  MODEL CONFIGURATION\n")
cat(rep("=", 80), "\n\n", sep = "")

# Forecast horizon
H_forecast <- 3  # Change to 5 or 10 if needed

# Grid dimensions for visualization (62 spatial locations)
nx_cols <- 10  # 10 × 7 ≈ 62
nx_rows <- ceiling(nx / nx_cols)

# Mesh parameters (optimized for nx=62)
mesh_kwargs <- list(
  max.edge = c(8, 25),   # Adjusted for ~60 locations
  cutoff = 1.5
)

# PC priors (adjusted for smaller spatial domain)
pcpriors <- list(
  prior.range = c(15, 0.5),  # Smaller range for 62 locations
  prior.sigma = c(1, 0.01)
)

# Coordinates (default: 1D sequence)
coords <- data.frame(x = seq_len(nx), y = rep(1, nx))

cat(sprintf("  Forecast horizon:     %d time steps\n", H_forecast))
cat(sprintf("  Visualization grid:   %d × %d\n", nx_rows, nx_cols))
cat("\n  Mesh parameters:\n")
cat(sprintf("    max.edge:           (%s)\n", 
            paste(mesh_kwargs$max.edge, collapse = ", ")))
cat(sprintf("    cutoff:             %.1f\n", mesh_kwargs$cutoff))
cat("\n  PC priors:\n")
cat(sprintf("    range:              P(range < %.0f) = %.1f\n", 
            pcpriors$prior.range[1], pcpriors$prior.range[2]))
cat(sprintf("    sigma:              P(sigma > %.0f) = %.2f\n", 
            pcpriors$prior.sigma[1], pcpriors$prior.sigma[2]))
cat(rep("=", 80), "\n\n", sep = "")

# ============================================================================
# FIT MODEL
# ============================================================================

cat(rep("#", 80), "\n", sep = "")
cat("#  STARTING MODEL FITTING\n")
cat(rep("#", 80), "\n\n", sep = "")

overall_start <- Sys.time()

fit <- fit_spde_ar1_forecast(
  y_matrix = y_matrix,
  coords = coords,
  H_forecast = H_forecast,
  mesh_kwargs = mesh_kwargs,
  pcpriors = pcpriors,
  compute_metrics = TRUE,
  verbose = TRUE
)

overall_elapsed <- difftime(Sys.time(), overall_start, units = "mins")

cat("\n", rep("#", 80), "\n", sep = "")
cat(sprintf("#  ✅ COMPLETE! (%.1f minutes total)\n", overall_elapsed))
cat(rep("#", 80), "\n\n", sep = "")

# ============================================================================
# MODEL SUMMARY
# ============================================================================

cat(rep("=", 80), "\n", sep = "")
cat("  MODEL SUMMARY\n")
cat(rep("=", 80), "\n\n", sep = "")

cat("📈 Model Fit Statistics:\n")
cat(rep("-", 80), "\n", sep = "")
cat(sprintf("  WAIC:               %.2f\n", fit$inla$waic$waic))
cat(sprintf("  DIC:                %.2f\n", fit$inla$dic$dic))
cat(sprintf("  Mean CPO:           %.4f\n", mean(fit$inla$cpo$cpo, na.rm = TRUE)))
cat(sprintf("  CPO failures:       %d\n", sum(fit$inla$cpo$failure, na.rm = TRUE)))

cat("\n🔷 Spatial Mesh:\n")
cat(rep("-", 80), "\n", sep = "")
cat(sprintf("  Mesh nodes:         %d\n", fit$mesh$n))
cat(sprintf("  Triangles:          %d\n", nrow(fit$mesh$graph$tv)))

cat("\n📊 Fixed Effects:\n")
cat(rep("-", 80), "\n", sep = "")
print(fit$inla$summary.fixed)

cat("\n⚙️  Hyperparameters:\n")
cat(rep("-", 80), "\n", sep = "")
print(fit$inla$summary.hyperpar)

cat("\n🔮 Forecast Summary:\n")
cat(rep("-", 80), "\n", sep = "")
cat(sprintf("  Mean probability:   %.3f\n", mean(fit$p_mean_forecast)))
cat(sprintf("  Std dev:            %.3f\n", sd(as.vector(fit$p_mean_forecast))))
cat(sprintf("  Min:                %.3f\n", min(fit$p_mean_forecast)))
cat(sprintf("  Max:                %.3f\n", max(fit$p_mean_forecast)))
cat(sprintf("  Median:             %.3f\n", median(fit$p_mean_forecast)))

cat("\n", rep("=", 80), "\n\n", sep = "")

# ============================================================================
# SAVE RESULTS
# ============================================================================

cat(rep("=", 80), "\n", sep = "")
cat("  SAVING RESULTS\n")
cat(rep("=", 80), "\n\n", sep = "")

out_dir <- "output"

# 1. Forecast probabilities
forecast_file <- file.path(out_dir, sprintf("p_mean_forecast_H%d.csv", H_forecast))
write.csv(fit$p_mean_forecast, file = forecast_file, row.names = FALSE)
cat(sprintf("✅ [1/5] %s (%.1f KB)\n", basename(forecast_file), 
            file.size(forecast_file) / 1024))

# 2. Forecast uncertainties
eta_sd_file <- file.path(out_dir, sprintf("eta_sd_forecast_H%d.csv", H_forecast))
write.csv(fit$eta_sd_forecast, file = eta_sd_file, row.names = FALSE)
cat(sprintf("✅ [2/5] %s (%.1f KB)\n", basename(eta_sd_file), 
            file.size(eta_sd_file) / 1024))

# 3. Tau posterior
tau_df <- fit$tau_posterior
tau_df$tau_mean <- -tau_df$mean
tau_df$tau_q025 <- -tau_df$X0.975quant
tau_df$tau_q975 <- -tau_df$X0.025quant
tau_file <- file.path(out_dir, "tau_posterior_summary.csv")
write.csv(tau_df, file = tau_file, row.names = FALSE)
cat(sprintf("✅ [3/5] %s (%.1f KB)\n", basename(tau_file), 
            file.size(tau_file) / 1024))

# 4. INLA object
inla_file <- file.path(out_dir, "inla_result.rds")
saveRDS(fit$inla, file = inla_file)
cat(sprintf("✅ [4/5] %s (%.1f MB)\n", basename(inla_file), 
            file.size(inla_file) / (1024 * 1024)))

# 5. Mesh
mesh_file <- file.path(out_dir, "mesh.rds")
saveRDS(fit$mesh, file = mesh_file)
cat(sprintf("✅ [5/5] %s (%.1f KB)\n\n", basename(mesh_file), 
            file.size(mesh_file) / 1024))

cat(rep("=", 80), "\n\n", sep = "")

# ============================================================================
# VISUALIZATIONS
# ============================================================================

cat(rep("=", 80), "\n", sep = "")
cat("  CREATING VISUALIZATIONS\n")
cat(rep("=", 80), "\n\n", sep = "")

# Function to create heatmap
visualize_forecast_heatmap <- function(p_mean, time_idx, nx_cols, nx_rows) {
  probs <- p_mean[time_idx, ]
  prob_matrix <- matrix(probs, nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
  prob_df <- melt(prob_matrix)
  colnames(prob_df) <- c("y", "x", "probability")

  ggplot(prob_df, aes(x = x, y = y, fill = probability)) +
    geom_tile(color = "white", size = 0.5) +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                         midpoint = 0.5, limits = c(0, 1),
                         name = "P(Event=1)") +
    labs(title = sprintf("Probability Field - Forecast Time T+%d", time_idx),
         x = "Spatial X", y = "Spatial Y") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      panel.grid = element_blank()
    ) +
    coord_equal()
}

# 1. Heatmaps for each forecast time
cat("🎨 [1/6] Creating heatmaps...\n")
for (t in 1:H_forecast) {
  p <- visualize_forecast_heatmap(fit$p_mean_forecast, t, nx_cols, nx_rows)
  filename <- file.path("output/plots", sprintf("heatmap_t%d.png", t))
  ggsave(filename, plot = p, width = 8, height = 6, dpi = 300)
  cat(sprintf("      ✓ heatmap_t%d.png\n", t))
}

# 2. SPDE smooth field
cat("🎨 [2/6] Creating SPDE smooth field...\n")
time_idx <- ny + 1
field_idx <- which(fit$inla$summary.random$s$s.group == time_idx)
spatial_field <- fit$inla$summary.random$s$mean[field_idx]

proj <- inla.mesh.projector(fit$mesh, dims = c(100, 100))
field_proj <- inla.mesh.project(proj, spatial_field)
prob_field <- pnorm(field_proj)

png("output/plots/spde_smooth_field.png", width = 800, height = 600, res = 100)
image(proj$x, proj$y, prob_field, 
      col = viridis(100),
      xlab = "Spatial X", ylab = "Spatial Y",
      main = "Smooth SPDE Probability Field (T+1)",
      las = 1)
contour(proj$x, proj$y, prob_field, add = TRUE, nlevels = 8, 
        col = "white", lwd = 1.5)
points(coords$x, coords$y, pch = 19, cex = 0.8, col = "red")
dev.off()
cat("      ✓ spde_smooth_field.png\n")

# 3. Binary vs Smooth comparison
cat("🎨 [3/6] Creating binary vs smooth comparison...\n")
binary_matrix <- matrix(y_matrix[ny, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
binary_df <- melt(binary_matrix)
colnames(binary_df) <- c("y", "x", "value")

p1 <- ggplot(binary_df, aes(x = x, y = y, fill = factor(value))) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_manual(values = c("0" = "#F0F0F0", "1" = "#D73027"),
                    labels = c("0" = "No Event", "1" = "Event")) +
  labs(title = sprintf("Binary Observations (Time %d)", ny),
       x = "Spatial X", y = "Spatial Y", fill = "Outcome") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        panel.grid = element_blank()) +
  coord_equal()

prob_matrix <- matrix(fit$p_mean_forecast[1, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
prob_df <- melt(prob_matrix)
colnames(prob_df) <- c("y", "x", "probability")

p2 <- ggplot(prob_df, aes(x = x, y = y, fill = probability)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                       midpoint = 0.5, limits = c(0, 1)) +
  labs(title = "Smooth Probability Field (T+1)",
       x = "Spatial X", y = "Spatial Y", fill = "P(Event)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        panel.grid = element_blank()) +
  coord_equal()

combined <- grid.arrange(p1, p2, ncol = 2)
ggsave("output/plots/comparison_binary_vs_smooth.png", 
       plot = combined, width = 12, height = 5, dpi = 300)
cat("      ✓ comparison_binary_vs_smooth.png\n")

# 4. Uncertainty map
cat("🎨 [4/6] Creating uncertainty map...\n")
eta_sd <- fit$eta_sd_forecast[1, ]
eta_sd_matrix <- matrix(eta_sd, nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
eta_sd_df <- melt(eta_sd_matrix)
colnames(eta_sd_df) <- c("y", "x", "uncertainty")

p_uncertainty <- ggplot(eta_sd_df, aes(x = x, y = y, fill = uncertainty)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_viridis_c(option = "plasma", direction = -1, name = "SD (η)") +
  labs(title = "Prediction Uncertainty - Forecast T+1",
       subtitle = "Standard deviation on linear predictor scale",
       x = "Spatial X", y = "Spatial Y") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 10),
        panel.grid = element_blank()) +
  coord_equal()

ggsave("output/plots/uncertainty_map.png", 
       plot = p_uncertainty, width = 8, height = 6, dpi = 300)
cat("      ✓ uncertainty_map.png\n")

# 5. Temporal evolution
cat("🎨 [5/6] Creating temporal evolution...\n")
all_forecasts <- data.frame()
for (t in 1:H_forecast) {
  prob_matrix <- matrix(fit$p_mean_forecast[t, ], nrow = nx_rows, ncol = nx_cols, byrow = TRUE)
  prob_df <- melt(prob_matrix)
  prob_df$time <- sprintf("T+%d", t)
  all_forecasts <- rbind(all_forecasts, prob_df)
}
colnames(all_forecasts) <- c("y", "x", "probability", "time")
all_forecasts$time <- factor(all_forecasts$time, levels = sprintf("T+%d", 1:H_forecast))

p_temporal <- ggplot(all_forecasts, aes(x = x, y = y, fill = probability)) +
  geom_tile(color = "white", size = 0.3) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", 
                       midpoint = 0.5, limits = c(0, 1), name = "P(Event=1)") +
  facet_wrap(~time, nrow = 1) +
  labs(title = "Temporal Evolution of Probability Field",
       x = "Spatial X", y = "Spatial Y") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        panel.grid = element_blank(),
        strip.text = element_text(size = 12, face = "bold")) +
  coord_equal()

ggsave("output/plots/temporal_evolution.png", 
       plot = p_temporal, width = 4 * H_forecast, height = 5, dpi = 300)
cat("      ✓ temporal_evolution.png\n")

# 6. Mesh plot
cat("🎨 [6/6] Creating mesh plot...\n")
png("output/plots/spatial_mesh.png", width = 800, height = 600, res = 100)
plot(fit$mesh, main = sprintf("INLA Spatial Mesh (%d nodes)", fit$mesh$n), asp = 1)
points(coords$x, coords$y, col = "#E63946", pch = 19, cex = 1.2)
legend("topright", legend = c("Mesh nodes", "Data locations"), 
       col = c("black", "#E63946"), pch = c(1, 19), bg = "white")
dev.off()
cat("      ✓ spatial_mesh.png\n")

cat("\n", rep("=", 80), "\n\n", sep = "")

# ============================================================================
# FINAL SUMMARY
# ============================================================================

cat(rep("#", 80), "\n", sep = "")
cat("#  ✅ ALL TASKS COMPLETE!\n")
cat(rep("#", 80), "\n\n", sep = "")

cat("📊 RESULTS SUMMARY:\n")
cat(rep("-", 80), "\n", sep = "")
cat(sprintf("  Runtime:            %.1f minutes\n", overall_elapsed))
cat(sprintf("  Data:               %d × %d (%.1f%% events)\n", ny, nx, 100 * prop_ones))
cat(sprintf("  Forecast horizon:   %d time steps\n", H_forecast))
cat(sprintf("  Mean probability:   %.3f\n", mean(fit$p_mean_forecast)))
cat(sprintf("  Model fit (WAIC):   %.2f\n", fit$inla$waic$waic))
cat(rep("-", 80), "\n\n", sep = "")

cat("📁 OUTPUT FILES:\n")
cat("   Data files:\n")
cat(sprintf("     - %s\n", list.files("output", pattern = "\\.csv$")))
cat(sprintf("     - %s\n", list.files("output", pattern = "\\.rds$")))
cat("   Plots:\n")
for (f in list.files("output/plots")) {
  cat(sprintf("     - plots/%s\n", f))
}

cat("\n")
cat(rep("=", 80), "\n", sep = "")
cat("  Script complete! Check the output/ folder for results.\n")
cat(rep("=", 80), "\n", sep = "")

# End of script
```

## How to Use on Posit Cloud

1. **Create a new project** in Posit Cloud

2. **Create the file structure:**
   
   ```
   your-project/
   ├── forecast_posit.R     # The script above
   └── data/
       └── data.csv         # Your data file (upload it)
   ```

3. **Upload your data:**
   
   - Click "Upload" in the Files pane
   - Navigate to `data/` folder
   - Upload your `data.csv` file

4. **Run the script:**
   
   ```r
   source("forecast_posit.R")
   ```
   
   Or open `forecast_posit.R` and click "Source" button

5. **Monitor progress** in the Console - you'll see real-time updates

6. **Check results** in the `output/` folder when complete

## What You'll Get

**CSV Files:**

- `p_mean_forecast_H3.csv` - Forecasted probabilities
- `eta_sd_forecast_H3.csv` - Uncertainties
- `tau_posterior_summary.csv` - Model parameters

**R Data Files:**

- `inla_result.rds` - Full INLA model
- `mesh.rds` - Spatial mesh

**Visualizations (in `output/plots/`):**

- `heatmap_t1.png`, `heatmap_t2.png`, `heatmap_t3.png`
- `spde_smooth_field.png`
- `comparison_binary_vs_smooth.png`
- `uncertainty_map.png`
- `temporal_evolution.png`
- `spatial_mesh.png`

## Expected Runtime on Posit Cloud

- Package installation: ~3-5 minutes (first time only)
- Model fitting: ~5-10 minutes
- Visualizations: ~1-2 minutes
- **Total: ~10-15 minutes**

The script is optimized for your data (370 × 62) and will run smoothly on Posit Cloud! Let me know if you encounter any issues. 🚀
