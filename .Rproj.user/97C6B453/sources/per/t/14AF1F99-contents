# Heatmap Script for p_mean_forecast_H3.csv
# Adapted for data without row names in the CSV file

# Load required libraries
library(ggplot2)
library(reshape2)
library(pheatmap)
library(viridis)

# =============================================================================
# Read your CSV file
# =============================================================================

# Read the CSV (without row names)
csv_file <- "output/p_mean_forecast_H3.csv"
data <- read.csv(csv_file, header = TRUE)

# Add row names (since your CSV doesn't have them)
rownames(data) <- paste0("Forecast_", 1:nrow(data))

# Display data structure
print(paste("Data dimensions:", nrow(data), "rows x", ncol(data), "columns"))
head(data[, 1:6])  # Show first 6 columns

# =============================================================================
# METHOD 1: Base R Heatmap
# =============================================================================

# Convert to matrix
data_matrix <- as.matrix(data)

# Create heatmap
png("heatmap_base.png", width = 1200, height = 400)
heatmap(data_matrix,
        main = "Forecast Heatmap - p_mean_forecast_H3",
        xlab = "Variables (V1-V62)",
        ylab = "Forecasts",
        col = heat.colors(256),
        scale = "none",  # Don't scale since you have only 3 rows
        margins = c(5, 10),
        Rowv = NA,  # Don't cluster rows (only 3 rows)
        Colv = NA)  # Don't cluster columns to preserve order
dev.off()

# =============================================================================
# METHOD 2: ggplot2 Heatmap (RECOMMENDED for your data)
# =============================================================================

# Add row identifier column
data$Row <- rownames(data)

# Reshape data to long format
data_melted <- melt(data, id.vars = "Row")

# Create ggplot heatmap
p <- ggplot(data_melted, aes(x = variable, y = Row, fill = value)) +
  geom_tile(color = "white", size = 0.5) +
  scale_fill_viridis(option = "plasma", name = "Forecast\nValue") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    legend.position = "right"
  ) +
  labs(
    title = "Mean Forecast Heatmap (H3)",
    x = "Variables",
    y = "Forecast Rows"
  )

print(p)

# Save the plot
ggsave("heatmap_ggplot.png", plot = p, width = 16, height = 4, dpi = 300)

# =============================================================================
# METHOD 3: pheatmap (Publication Quality)
# =============================================================================

# Create pheatmap with custom settings for your data
pheatmap(data,
         main = "p_mean_forecast_H3 Heatmap",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         cluster_rows = FALSE,  # Don't cluster with only 3 rows
         cluster_cols = FALSE,  # Keep original variable order
         show_rownames = TRUE,
         show_colnames = TRUE,
         scale = "none",  # No scaling
         fontsize = 8,
         fontsize_row = 10,
         fontsize_col = 6,
         cellwidth = 15,
         cellheight = 40,
         filename = "heatmap_pheatmap.png",
         width = 16,
         height = 4)

# =============================================================================
# ALTERNATIVE: Transposed Heatmap (might look better)
# =============================================================================

# Transpose the data (Variables as rows, Forecasts as columns)
data_t <- t(data_matrix)

# Transposed heatmap
pheatmap(data_t,
         main = "Transposed: Variables vs Forecasts",
         color = colorRampPalette(c("#0000FF", "#FFFFFF", "#FF0000"))(100),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         show_rownames = TRUE,
         show_colnames = TRUE,
         scale = "row",  # Scale by variable
         fontsize_row = 6,
         fontsize_col = 10,
         cellwidth = 40,
         cellheight = 8,
         filename = "heatmap_transposed.png",
         width = 8,
         height = 12)

# =============================================================================
# Summary Statistics
# =============================================================================

# Show range of values
print(paste("Min value:", min(data_matrix)))
print(paste("Max value:", max(data_matrix)))
print(paste("Mean value:", mean(data_matrix)))

# Check differences between rows
print("Row means:")
print(rowMeans(data_matrix))

print("Heatmap generation complete! Check your working directory for PNG files.")