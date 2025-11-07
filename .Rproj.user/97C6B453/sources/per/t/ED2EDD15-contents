# Dependencies:
# install.packages("INLA", repos=c(getOption("repos"), INLA="https://inla.r-inla-download.org/R/stable"))
# install.packages(c("Matrix","sp","data.table"))
#
# This script defines fit_spde_ar1_forecast(...) and then reads your data file
# data/data.csv (rows = time/trials, columns = spatial cells), fits the model,
# and writes forecasted probabilities and tau posterior to CSV files.
#
# Usage:
# Rscript spde_ar1_forecast_inla.R
#
# If you prefer to run interactively, source() the file in R and call fit_spde_ar1_forecast()
# with your data matrix directly.

library(INLA)
library(data.table)  # fast fread

# -------------------------
# Function (unchanged / reusable)
# -------------------------
fit_spde_ar1_forecast <- function(y_matrix,    # matrix ny x nx of 0/1 (rows=time)
                                  coords = NULL,      # data.frame with columns x, y for the nx spatial locations
                                  H_forecast = 5,        # number of future trials (rows) to forecast
                                  mesh_kwargs = list(max.edge = c(5, 20), cutoff = 1.0),
                                  pcpriors = list(prior.range = c(30, 0.5), prior.sigma = c(1, 0.01)),
                                  compute_metrics = TRUE) {
  ny <- nrow(y_matrix); nx <- ncol(y_matrix)
  if (is.null(coords)) {
    # default integer x coordinates 1..nx and y = 1
    coords_grid <- data.frame(x = seq_len(nx), y = rep(1, nx))
  } else {
    coords_grid <- coords
    if (nrow(coords_grid) != nx) stop("coords must have one row per spatial column (nx).")
  }
  
  # vectorize observed grid by row-major (time-major) order
  y_obs <- as.integer(as.vector(t(y_matrix)))   # length ny*nx: time1 all space, time2 all space, ...
  time_index_obs <- rep(1:ny, each = nx)
  
  # Expand coords for each observation (repeat spatial coords for each time)
  coords_rep <- coords_grid[rep(seq_len(nx), times = ny), , drop = FALSE]
  
  # Build mesh over the spatial locations (use unique coords)
  mesh <- do.call(inla.mesh.2d, c(list(loc = as.matrix(coords_grid)), mesh_kwargs))
  spde <- inla.spde2.pcmatern(mesh,
                              prior.range = pcpriors$prior.range,
                              prior.sigma = pcpriors$prior.sigma)
  
  # Total time including forecast horizon
  ntotal <- ny + H_forecast
  
  # Create spde index with grouping across time
  spde_index <- inla.spde.make.index("s", n.spde = spde$n.spde, n.group = ntotal)
  
  # A matrix for observed data (group = time_index_obs)
  A_obs <- inla.spde.make.A(mesh, loc = as.matrix(coords_rep), group = time_index_obs, n.group = ntotal)
  
  # Prediction locations: replicate the spatial coords for each forecast time
  coords_pred_rep <- coords_grid[rep(seq_len(nx), times = H_forecast), , drop = FALSE]
  time_index_pred <- rep((ny + 1):ntotal, each = nx)
  A_pred <- inla.spde.make.A(mesh, loc = as.matrix(coords_pred_rep), group = time_index_pred, n.group = ntotal)
  
  # Combine data: observed y followed by NA for forecast rows
  y_all <- c(y_obs, rep(NA_integer_, length(time_index_pred)))
  
  # Create stacks: one stack with observed+predictions
  stk <- inla.stack(
    data = list(y = y_all),
    A = list(rbind(A_obs, A_pred), matrix(1, nrow = length(y_all), ncol = 1)),
    effects = list(s = spde_index, data.frame(intercept = 1))
  )
  
  formula <- y ~ 1 + f(s, model = spde, group = s.group, control.group = list(model = "ar1"))
  
  res <- inla(formula,
              data = inla.stack.data(stk),
              family = "binomial",
              control.family = list(link = "probit"),
              control.predictor = list(A = inla.stack.A(stk), compute = TRUE, link = 1),
              control.compute = if (compute_metrics) list(waic = TRUE, dic = TRUE, cpo = TRUE) else list(),
              verbose = FALSE)
  
  # Stack index positions for the predictions correspond to the last length(time_index_pred) entries
  lp_summary <- res$summary.linear.predictor
  n_obs_total <- length(y_all)
  pred_idx_range <- (n_obs_total - length(time_index_pred) + 1):n_obs_total
  eta_mean_pred <- lp_summary$mean[pred_idx_range]
  eta_sd_pred   <- lp_summary$sd[pred_idx_range]
  
  # Convert back to matrix shaped (H_forecast x nx) then to (ny_future rows by nx cols)
  p_mean_pred <- matrix(pnorm(eta_mean_pred), nrow = H_forecast, ncol = nx, byrow = TRUE)
  p_sd_eta <- matrix(eta_sd_pred, nrow = H_forecast, ncol = nx, byrow = TRUE)
  
  list(
    inla = res,
    mesh = mesh,
    spde = spde,
    p_mean_forecast = p_mean_pred,   # H_forecast x nx matrix of predictive mean probabilities
    eta_sd_forecast = p_sd_eta,      # sd on linear predictor (for approximate draws)
    tau_posterior = data.frame(res$summary.fixed["(Intercept)", c("mean", "sd", "0.025quant", "0.975quant")])
  )
}

# -------------------------
# Replace synthetic demo by reading data/data.csv
# -------------------------
# Expected format for data/data.csv:
# - Each row = a trial (time step), rows ordered from oldest (first) to most recent (last observed).
# - Each column = a spatial cell (e.g., column 1..nx).
# - Values are 0 or 1 (no header required, but headers are supported).
# - Example: 370 rows x 50 columns.

data_file <- "data/data.csv"

if (!file.exists(data_file)) {
  stop(sprintf("Data file not found: %s. Please place your CSV at that path relative to the script.", data_file))
}

# Read with data.table::fread for speed and flexible format parsing
dt <- fread(data_file, header = TRUE, data.table = FALSE)

# If the CSV has a single unnamed column with comma-separated values per row, fread will parse it into one column.
# We expect one column per spatial location; convert to matrix and validate.
y_matrix <- as.matrix(dt)

# If the CSV included row names in first column (e.g., time labels), detect and drop if necessary:
if (ncol(y_matrix) > 1) {
  # Assume columns are spatial columns
} else {
  # If only one column present, perhaps the file uses a different delimiter; attempt to re-read with sep=";"
  warning("data.csv has only one column after reading. Ensure your CSV has one column per spatial cell (columns = spatial cells).")
}

# Validate values are 0/1 or NA (NA allowed for missing obs)
val_unique <- sort(unique(as.vector(y_matrix)))
if (!all(is.na(val_unique) | val_unique %in% c(0,1))) {
  stop(sprintf("Unexpected values found in %s. Expected binary 0/1 (or NA). Found: %s",
               data_file, paste(head(val_unique, 20), collapse = ", ")))
}

ny <- nrow(y_matrix)
nx <- ncol(y_matrix)
cat(sprintf("Read data: ny = %d time rows, nx = %d spatial columns\n", ny, nx))

# If you have explicit coordinates for the spatial columns, create a coords data.frame with nx rows and columns x,y.
# Otherwise we'll use simple integer column indices as x and y=1.
coords <- data.frame(x = seq_len(nx), y = rep(1, nx))

# Forecast horizon (set as desired)
H_forecast <- 3  # <-- change to the number of future trials you want to forecast

# Optional: tune mesh and PC priors for your domain
mesh_kwargs <- list(max.edge = c(5, 20), cutoff = 1.0)
# Example PC priors: prior.range = c(r0, pr0), prior.sigma = c(s0, ps0)
pcpriors <- list(prior.range = c(30, 0.5), prior.sigma = c(1, 0.01))

cat("Fitting SPDE+AR1 model (this may take some time)...\n")
fit <- fit_spde_ar1_forecast(y_matrix = y_matrix,
                             coords = coords,
                             H_forecast = H_forecast,
                             mesh_kwargs = mesh_kwargs,
                             pcpriors = pcpriors,
                             compute_metrics = TRUE)

# Save outputs
out_dir <- "output"
if (!dir.exists(out_dir)) dir.create(out_dir)
# p_mean_forecast: H x nx
write.csv(fit$p_mean_forecast, file = file.path(out_dir, sprintf("p_mean_forecast_H%d.csv", H_forecast)), row.names = FALSE)
# eta sd
write.csv(fit$eta_sd_forecast, file = file.path(out_dir, sprintf("eta_sd_forecast_H%d.csv", H_forecast)), row.names = FALSE)
# tau posterior (intercept summary); tau = -intercept if you want tau in latent units
tau_df <- fit$tau_posterior
tau_df$tau_mean <- -tau_df$mean
tau_df$tau_q025  <- -tau_df$`0.975quant`  # note the sign flip
tau_df$tau_q975  <- -tau_df$`0.025quant`
write.csv(tau_df, file = file.path(out_dir, "tau_posterior_summary.csv"), row.names = FALSE)

# Save INLA object (RDS) for further inspection
saveRDS(fit$inla, file = file.path(out_dir, "inla_result.rds"))
cat(sprintf("Done. Forecast files written to %s/\n", out_dir))
cat("Main outputs:\n")
cat(sprintf(" - %s\n", file.path(out_dir, sprintf("p_mean_forecast_H%d.csv", H_forecast))))
cat(sprintf(" - %s\n", file.path(out_dir, "tau_posterior_summary.csv")))
cat(sprintf(" - %s\n", file.path(out_dir, "inla_result.rds")))