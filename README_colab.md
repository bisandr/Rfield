# Running R SPDE AR1 Forecast in Google Colab

This guide explains how to run the `forecast.R` script in Google Colab.

## Setup Steps

1. **Upload the notebook to Colab**
   - Open [Google Colab](https://colab.research.google.com/)
   - Upload the `forecast_colab.ipynb` notebook
   
2. **Prepare your data**
   - Your data file should be a CSV with:
     - Each row = one time trial (ordered chronologically)
     - Each column = one spatial location
     - Values = 0 or 1 (binary outcomes)
   - Example: 370 rows × 50 columns

3. **Run the notebook**
   - Execute cells in order
   - The script will:
     - Install R and required packages
     - Upload your data file
     - Fit the SPDE+AR1 model
     - Generate forecasts
     - Download results

## Output Files

After running, you'll get:
- `p_mean_forecast_H3.csv` - Forecasted probabilities
- `eta_sd_forecast_H3.csv` - Uncertainty estimates
- `tau_posterior_summary.csv` - Model parameter posteriors
- `inla_result.rds` - Full INLA model object

## Customization

Edit these parameters in the notebook:
- `H_forecast` - Number of time steps to forecast (default: 3)
- `mesh_kwargs` - Spatial mesh parameters
- `pcpriors` - PC prior specifications

## Notes

- First run takes ~5-10 minutes (installing dependencies)
- Model fitting time depends on data size
- Free Colab has memory/time limits; upgrade if needed