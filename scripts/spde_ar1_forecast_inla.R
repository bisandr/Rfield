# SPDE + AR1 spatio-temporal probit model with forecasting via NA responses
# Dependencies:
# install.packages("INLA", repos=c(getOption("repos"), INLA="https://inla.r-inla-download.org/R/stable"))
library(INLA)

# Fit and forecast function
fit_spde_ar1_forecast <- function(y_matrix,    # matrix ny x nx of 0/1 (rows=time)
                                 coords,      # data.frame with columns x, y for the nx spatial locations (or use grid indices)
                                 H_forecast = 5,        # number of future trials (rows) to forecast
                                 mesh_kwargs = list(max.edge = c(5, 20), cutoff = 1.0),
                                 pcpriors = list(prior.range = c(30, 0.5), prior.sigma = c(1, 0.01)),
                                 compute_metrics = TRUE) {
  # y_matrix: ny x nx (rows=time), entries 0/1
  ny <- nrow(y_matrix); nx <- ncol(y_matrix)
  # vectorize observed grid by row-major (time-major) order
  y_obs <- as.integer(as.vector(t(y_matrix)))   # length ny*nx: time1 all space, time2 all space, ...
  time_index_obs <- rep(1:ny, each = nx)
  # prepare spatial coordinates per column (length nx)
  if (is.null(coords)) {
    # default integer x coordinates 1..nx and y = 1..1 (or column index only)
    coords_grid <- data.frame(x = rep(1:nx, times = 1), y = rep(1, nx))
  } else {
    coords_grid <- coords
  }
  # Expand coords for each observation (repeat spatial coords for each time)
  coords_rep <- coords_grid[rep(1:nx, times = ny), , drop = FALSE]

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
  coords_pred_rep <- coords_grid[rep(1:nx, times = H_forecast), , drop = FALSE]
  time_index_pred <- rep((ny + 1):ntotal, each = nx)
  A_pred <- inla.spde.make.A(mesh, loc = as.matrix(coords_pred_rep), group = time_index_pred, n.group = ntotal)

  # Combine data: observed y followed by NA for forecast rows
  y_all <- c(y_obs, rep(NA_integer_, length(time_index_pred)))

  # Create stacks: one stack with observed+predictions
  stk <- inla.stack(
    data = list(y = y_all),
    A = list(rbind(A_obs, A_pred), 1),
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
    tau_posterior = -res$summary.fixed["(Intercept)", c("mean", "sd", "0.025quant", "0.975quant")]
  )
}

# Quick usage example (synthetic demonstration):
# ny <- 370; nx <- 50; H <- 3
# # create coords for columns
# coords <- data.frame(x = 1:nx, y = rep(1, nx))
# # synthetic latent evolving field (toy)
# ... # (replace with your real data)
#
# fit <- fit_spde_ar1_forecast(y_matrix = your_y_matrix, coords = coords, H_forecast = H)
# # Access p_mean for forecast trials:
# p_future <- fit$p_mean_forecast   # H x nx
# # To produce Monte Carlo binary forecasts per future trial:
# n_sims <- 1000
# sims_binary <- array(0, dim = c(n_sims, dim(p_future)[1], nx))
# for (h in 1:dim(p_future)[1]) {
#   for (j in 1:nx) {
#     # approximate Gaussian draw on eta then pnorm -> Bernoulli
#     eta_draws <- rnorm(n_sims, mean = qnorm(p_future[h,j]), sd = fit$eta_sd_forecast[h,j]) # careful: qnorm(p) if using mean p; better to use eta_mean
#     p_draws <- pnorm(eta_draws)
#     sims_binary[, h, j] <- rbinom(n_sims, size = 1, prob = p_draws)
#   }
# }