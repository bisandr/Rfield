# Heatmap Generation Script for RStudio
# This script reads a CSV file and creates various types of heatmaps

# Install required packages if not already installed
# Uncomment the lines below if you need to install packages
# install.packages("ggplot2")
# install.packages("reshape2")
# install.packages("pheatmap")
# install.packages("viridis")

# Load required libraries
library(ggplot2)
library(reshape2)
library(pheatmap)
library(viridis)

# =============================================================================
# CONFIGURATION - Modify these parameters
# =============================================================================

# Input file path
csv_file <- "data/data.csv"  # Change to your CSV file path

# Output file path (optional - for saving the plot)
output_file <- "heatmap_output.png"

# =============================================================================
# METHOD 1: Using base R heatmap
# =============================================================================

# Read the CSV file
data <- read.csv(csv_file, row.names = 1, header = TRUE)

# Convert to matrix (required for heatmap function)
data_matrix <- as.matrix(data)

# Create basic heatmap
heatmap(data_matrix,
        main = "Heatmap - Base R",
        xlab = "Columns",
        ylab = "Rows",
        col = heat.colors(256),
        scale = "column",  # Options: "row", "column", "none"
        margins = c(10, 10))

# =============================================================================
# METHOD 2: Using ggplot2 (more customizable)
# =============================================================================

# Read data
data_gg <- read.csv(csv_file)

# Reshape data for ggplot2 (melt to long format)
data_melted <- melt(data_gg)

# Create heatmap with ggplot2
ggplot_heatmap <- ggplot(data_melted, aes(x = variable, y = Var1, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_viridis(option = "plasma") +  # Color scheme
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "Heatmap - ggplot2",
       x = "Variables",
       y = "Observations",
       fill = "Value")

print(ggplot_heatmap)

# Save the plot
ggsave(output_file, plot = ggplot_heatmap, width = 10, height = 8, dpi = 300)

# =============================================================================
# METHOD 3: Using pheatmap (professional publication-ready)
# =============================================================================

# Read data with row names
data_pheat <- read.csv(csv_file, row.names = 1)

# Create pheatmap
pheatmap(data_pheat,
         main = "Heatmap - pheatmap",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         scale = "row",  # Standardize by row
         fontsize = 10,
         cellwidth = 30,
         cellheight = 20)

# Save pheatmap
pheatmap(data_pheat,
         filename = "heatmap_pheatmap.png",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         width = 10,
         height = 8)

# =============================================================================
# EXAMPLE: Sample data structure
# =============================================================================
# Your CSV should look like this (with row names in first column):
#
#       Gene1   Gene2   Gene3   Gene4
# Sample1  5.2     3.1     8.4     2.3
# Sample2  6.7     4.5     7.2     3.8
# Sample3  4.1     5.9     6.5     4.2
# Sample4  7.3     2.8     9.1     5.6

# =============================================================================
# ADDITIONAL CUSTOMIZATION OPTIONS
# =============================================================================

# Custom color palette
custom_colors <- colorRampPalette(c("blue", "yellow", "red"))(100)

# Heatmap with custom colors
heatmap(data_matrix,
        col = custom_colors,
        scale = "none",
        main = "Custom Color Heatmap")

# Add dendrograms control
heatmap(data_matrix,
        Colv = NA,  # Remove column dendrogram
        Rowv = NA,  # Remove row dendrogram
        main = "Heatmap without Clustering")

# =============================================================================
# DATA PREPROCESSING TIPS
# =============================================================================

# Remove missing values
data_clean <- na.omit(data)

# Normalize data (z-score)
data_normalized <- scale(data)

# Log transformation (if needed)
data_log <- log2(data + 1)  # +1 to avoid log(0)

# Filter rows/columns based on variance
row_variance <- apply(data, 1, var)
data_filtered <- data[row_variance > quantile(row_variance, 0.5), ]

print("Heatmap generation complete!")