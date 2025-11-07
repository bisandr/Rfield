# SPDE AR1 Forecast - Posit Cloud Setup Guide

## Quick Start (5 minutes)

### 1. Create Posit Cloud Project

1. Go to [posit.cloud](https://posit.cloud)
2. Sign in (or create free account)
3. Click **New Project** → **New RStudio Project**
4. Wait for project to initialize (~30 seconds)

### 2. Upload Script

1. In Posit Cloud, click **Upload** button (Files pane, bottom-right)
2. Upload `forecast_posit.R`
3. Click on `forecast_posit.R` to open it in the editor

### 3. Upload Your Data

1. Click **Upload** again
2. Select your CSV file
3. **IMPORTANT**: Rename it to `data.csv` and move to `data/` folder
   - Or create `data/` folder first, then upload directly there

### 4. Run the Script

**Option A: Run entire script**

```r
source("forecast_posit.R")
```

**Option B: Run section by section**

- Highlight code sections and press **Ctrl+Enter** (Windows) or **Cmd+Return** (Mac)
- Or click **Run** button at top

---

## Installation Time

### First Run (per project):

- **Package installation**: 5-8 minutes (INLA is large)
- **Model fitting**: 5-10 minutes (depends on data size)
- **Visualizations**: 2-3 minutes
- **Total**: ~15-20 minutes

### Subsequent Runs (same project):

- **No reinstallation needed!** ✅
- **Model fitting**: 5-10 minutes
- **Visualizations**: 2-3 minutes
- **Total**: ~8-15 minutes

---

## Advantages of Posit Cloud

✅ **Packages persist** - Install once, use forever (in that project)  
✅ **Native R environment** - No Python/R switching  
✅ **RStudio interface** - Full IDE features  
✅ **Easy file management** - Upload/download via UI  
✅ **Better for R workflows** - Designed for R  
✅ **Project organization** - Multiple projects, saved state  
✅ **Plots pane** - View visualizations instantly  

---

## Project Structure

After running, your project will have:

```
your-project/
├── forecast_posit.R          # Main script
├── data/
│   └── data.csv              # Your input data
├── output/
│   ├── p_mean_forecast_H3.csv
│   ├── eta_sd_forecast_H3.csv
│   ├── tau_posterior_summary.csv
│   ├── inla_result.rds
│   ├── mesh.rds
│   └── plots/
│       ├── heatmap_t1.png
│       ├── heatmap_t2.png
│       ├── heatmap_t3.png
│       ├── spde_smooth_field.png
│       ├── comparison_binary_vs_smooth.png
│       ├── uncertainty_map.png
│       ├── temporal_evolution.png
│       └── 3d_surface.html
```

---

## Downloading Results

### Option 1: Individual Files

1. Check boxes next to files in Files pane
2. Click **More** → **Export**
3. Download ZIP

### Option 2: Entire output folder

1. Check box next to `output/` folder
2. Click **More** → **Export**
3. Download `output.zip`

---

## Customizing Parameters

Edit these lines in `forecast_posit.R` (around line 150):

```r
# Forecast horizon
H_forecast <- 3  # Change to 5, 10, etc.

# Grid dimensions (IMPORTANT - match your data structure!)
nx_cols <- 10  # Number of columns in your spatial grid
nx_rows <- ceiling(nx / nx_cols)

# Mesh resolution (smaller = finer = slower)
mesh_kwargs <- list(
  max.edge = c(5, 20),  # Try c(2, 10) for finer mesh
  cutoff = 1.0          # Try 0.5 for more detail
)

# PC priors
pcpriors <- list(
  prior.range = c(30, 0.5),  # Spatial range prior
  prior.sigma = c(1, 0.01)   # Spatial variation prior
)
```

Then re-run from **STEP 6** onwards.

---

## Troubleshooting

### "Package 'INLA' is not available"

**Solution**: The script handles this automatically. If it fails:

```r
install.packages("INLA",
                 repos = c(getOption("repos"), 
                          INLA = "https://inla.r-inla-download.org/R/stable"),
                 dependencies = TRUE)
```

### "data/data.csv not found"

**Solution**: Make sure your CSV is at exactly `data/data.csv`

1. Create folder: `dir.create("data")`
2. Upload CSV to that folder
3. Rename to `data.csv`

### Model fitting takes too long (>20 min)

**Solutions**:

1. Reduce mesh resolution:
   
   ```r
   mesh_kwargs <- list(max.edge = c(10, 30), cutoff = 2.0)
   ```

2. Reduce forecast horizon:
   
   ```r
   H_forecast <- 1
   ```

3. Check your data size (very large datasets take longer)

### Out of memory error

**Solutions**:

1. Posit Cloud free tier has limited RAM
2. Upgrade to Posit Cloud Plus ($5/month) for more resources
3. Or reduce data size / mesh resolution

### Plots not showing

**Check**:

1. Look in **Plots** pane (bottom-right) in RStudio
2. Files are saved to `output/plots/` regardless
3. Click files to view them

---

## Viewing Results

### In RStudio:

**View plots**:

- Check **Plots** pane (bottom-right)
- Or open PNG files from Files pane

**View data**:

```r
# Load forecasts
forecasts <- read.csv("output/p_mean_forecast_H3.csv")
View(forecasts)

# Load INLA model for detailed analysis
inla_model <- readRDS("output/inla_result.rds")
summary(inla_model)
```

**Interactive 3D plot**:

- Open `output/plots/3d_surface.html` in browser
- Right-click → **View in Web Browser**

---

## Free Tier Limits

Posit Cloud Free:

- ✅ 1 GB RAM (sufficient for most datasets)
- ✅ 1 CPU
- ✅ 25 project hours/month
- ✅ Unlimited projects

If you need more:

- **Posit Cloud Plus**: $5/month, 4 GB RAM, 90 hours/month

---

## Pro Tips

1. **Save your project** frequently (auto-saves, but good practice)

2. **Comment out installation** after first run to save time:
   
   ```r
   # Already installed, skip this section
   # install_if_missing <- function...
   ```

3. **Use sections** for easy navigation:
   
   - RStudio recognizes `# ===` as section headers
   - Use Code → Go to Section

4. **Parallel projects**: Create multiple Posit projects for different datasets

5. **Version control**: Connect to GitHub for backup

---

## Getting Help

- **RStudio Help**: `?inla` or `?inla.spde2.pcmatern`
- **INLA Website**: https://www.r-inla.org/
- **This script**: All steps are commented and verbose

---

## Comparison: Posit Cloud vs Google Colab

| Feature               | Posit Cloud    | Google Colab                |
| --------------------- | -------------- | --------------------------- |
| **R environment**     | Native ✅       | Requires runtime switch     |
| **Packages persist**  | Yes ✅          | No (reinstall each session) |
| **Installation time** | Once (~8 min)  | Every session (~15 min)     |
| **File management**   | Easy UI ✅      | Manual upload each time     |
| **IDE features**      | Full RStudio ✅ | Basic                       |
| **Plots viewing**     | Integrated ✅   | Separate cells              |
| **Best for**          | R workflows ✅  | Python workflows            |

**Recommendation**: Use **Posit Cloud** for R-based analysis like this!

---

## Next Steps After Analysis

1. **Interpret results** using the visualizations

2. **Adjust parameters** and re-run for sensitivity analysis

3. **Validate forecasts** against new data

4. **Export for reporting** (plots are publication-ready)

5. **Further analysis** in R:
   
   ```r
   model <- readRDS("output/inla_result.rds")
   
   # Posterior samples
   samples <- inla.posterior.sample(1000, model)
   
   # Detailed diagnostics
   plot(model)
   ```

---

**Ready to start? Upload your data and run the script!** 🚀