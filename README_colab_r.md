# SPDE AR1 Forecast - R Runtime for Google Colab

## Setup

1. **Open Google Colab**: Go to [colab.research.google.com](https://colab.research.google.com/)

2. **Upload the notebook**: Upload `forecast_colab_r.ipynb`

3. **Change runtime to R**:
   - Click **Runtime** → **Change runtime type**
   - Select **R** from the dropdown
   - Click **Save**

4. **Run the notebook**: Execute cells in order from Step 1 to Step 8

## What This Notebook Does

- Installs R-INLA and dependencies (~5 minutes)
- Uploads your data CSV file
- Fits a spatio-temporal model with:
  - SPDE (Stochastic Partial Differential Equation) spatial field
  - AR(1) temporal correlation
  - Probit link for binary data
- Generates forecasts for future time steps
- Saves and downloads results

## Data Format

Your CSV file should have:
- **Rows**: Time trials (ordered chronologically, oldest first)
- **Columns**: Spatial locations
- **Values**: 0 or 1 (binary outcomes)
- **Example**: 370 rows × 50 columns

## Customization

In **Step 4**, you can adjust:

```r
# Forecast horizon
H_forecast <- 3  # Number of future time steps

# Mesh parameters (controls spatial resolution)
mesh_kwargs <- list(
  max.edge = c(5, 20),  # Smaller = finer mesh (slower)
  cutoff = 1.0          # Minimum distance between points
)

# PC priors
pcpriors <- list(
  prior.range = c(30, 0.5),  # Spatial range prior
  prior.sigma = c(1, 0.01)   # Spatial std dev prior
)
```

## Output Files

- `p_mean_forecast_H3.csv` - Predicted probabilities
- `eta_sd_forecast_H3.csv` - Prediction uncertainties
- `tau_posterior_summary.csv` - Model intercept estimates
- `inla_result.rds` - Full INLA model (for R)
- `mesh.rds` - Spatial mesh object

## Tips

- **First run**: Takes ~10-15 minutes (installation + model fitting)
- **Subsequent runs**: ~5-10 minutes (model fitting only)
- **Large datasets**: Use Runtime → High-RAM if needed
- **Memory issues**: Increase `cutoff` and `max.edge` to reduce mesh resolution

## Advantages of R Runtime

✅ **Native R environment** - No Python/R bridge needed  
✅ **Simpler setup** - Direct package installation  
✅ **Better performance** - No overhead from rpy2  
✅ **Native plotting** - Use R's plotting functions directly  
✅ **Easier debugging** - Standard R error messages  

## Troubleshooting

**Package installation fails?**
- Try re-running Step 1
- Check INLA repository is accessible

**File upload not working?**
- Use manual upload (see Step 2 alternative)
- Upload via Files panel (folder icon on left)

**Out of memory?**
- Reduce mesh resolution
- Decrease forecast horizon
- Upgrade to High-RAM runtime

**Model fitting too slow?**
- Increase `cutoff` parameter
- Increase `max.edge` values
- Reduce number of spatial locations

## Further Reading

- [R-INLA Documentation](https://www.r-inla.org/)
- [SPDE Tutorial](https://inla.r-inla-download.org/r-inla.org/tutorials/spde/spde-tutorial.html)
- [INLA Book](https://becarioprecario.bitbucket.io/inla-gitbook/)