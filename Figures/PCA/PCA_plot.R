# Load necessary libraries
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)
library(gridExtra)

# Clear the workspace
rm(list = ls())

# Load the data
data <- read.csv("glad_genotypes_old_world_november_2020rev1_to_use_for_clustering.csv", check.names = FALSE)

# Define variant columns
variant_columns <- c("-14010 G>C", "-14009 T>G", "-13915 T>G", "-13910 C>T", "-13907 C>G")

# Handle missing values and prepare data
data[data == "-"] <- NA
data[variant_columns] <- lapply(data[variant_columns], function(x) as.numeric(as.character(x)))
data <- data[complete.cases(data[variant_columns]), ]

# Create location labels with special handling for "UAE - UAE"
data$location_label <- ifelse(
  data$Country == "UAE" & data$Population == "UAE",
  "UAE",
  paste(data$Country, data$Population, sep = " - ")
)

# Define colors for regions and highlight UAE with a specific color
region_colors <- c(
  "Middle East" = "red", 
  "Europe" = "blue", 
  "Africa" = "green", 
  "Asia" = "pink", 
  "America" = "orange"
)
uae_color <- "black"

# Perform PCA
pca_data <- prcomp(data[variant_columns], scale. = TRUE)

# Generate short names by combining first letters of relevant columns
data$Short_Name <- ifelse(
  data$Country == "UAE",
  paste0("UAE_", substr(data$Population, 1, 3)), 
  paste0(substr(data$Country, 1, 2), substr(data$Population, 1, 2))
)

# Create a data frame for plotting
pca_df <- as.data.frame(pca_data$x)
pca_df$location_label <- data$location_label
pca_df$Region <- data$Continent
pca_df$Country <- data$Country
pca_df$Point_Size <- ifelse(pca_df$Country == "UAE", "UAE", "Other")
pca_df$Short_Name <- data$Short_Name

# Calculate variance explained
var_explained <- round(pca_data$sdev^2 / sum(pca_data$sdev^2) * 100, 1)

# Function to create PCA plots with improved label positioning
plot_pca <- function(x_var, y_var, x_label, y_label, panel_label, show_legend = FALSE, where_labels = -1) {
  p <- ggplot(pca_df, aes_string(x = x_var, y = y_var)) +
    geom_point(aes(color = ifelse(Region == "Middle East" & Country == "UAE", "UAE", Region),
                   size = Point_Size)) +
    geom_text_repel(
      data = subset(pca_df, Country == "UAE"),
      aes(label = location_label),
      size = 3, color = "darkgreen", 
      box.padding = 0.7,
      point.padding = 0.5,
      force = 10,
      max.overlaps = 20,
      segment.size = 0.3,
      segment.color = "black",
      min.segment.length = 0.1,
      hjust = 0,  # Align text to the left
      direction = "y",  # Force horizontal movement
      nudge_x = where_labels
    ) +
    scale_color_manual(values = c(region_colors, "UAE" = uae_color)) +
    scale_size_manual(values = c("Other" = 2, "UAE" = 3), name = "Population") +
    labs(x = x_label, y = y_label, title = panel_label, color = "Region") +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0),
      panel.grid.minor = element_blank()
    )
  
  # Control legend visibility
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else {
    p <- p + theme(legend.position = "right")
  }
  return(p)
}

# Create three PCA plots with panel labels A), B), C) and legend only on the last one
p1 <- plot_pca("PC1", "PC2", 
               paste0("PC1 (", var_explained[1], "%)"), 
               paste0("PC2 (", var_explained[2], "%)"), 
               "A)", FALSE, where_labels = -1)

p2 <- plot_pca("PC1", "PC3", 
               paste0("PC1 (", var_explained[1], "%)"), 
               paste0("PC3 (", var_explained[3], "%)"), 
               "B)", FALSE, where_labels = +1)

p3 <- plot_pca("PC2", "PC3", 
               paste0("PC2 (", var_explained[2], "%)"), 
               paste0("PC3 (", var_explained[3], "%)"), 
               "C)", TRUE, where_labels = -1.5)

# Adjust margins for better layout
p1 <- p1 + theme(plot.margin = margin(5, 5, 5, 5))
p2 <- p2 + theme(plot.margin = margin(5, 5, 5, 5))
p3 <- p3 + theme(plot.margin = margin(5, 5, 5, 5))

# Arrange the three plots side by side
combined_plot <- grid.arrange(p1, p2, p3, ncol = 3, widths = c(1, 1, 1.3))

# Save the plots
ggsave("PCA_plots_combined_improved.pdf", plot = combined_plot, width = 18, height = 6, device = "pdf")
ggsave("PCA_plots_combined_improved.png", plot = combined_plot, width = 18, height = 6, device = "png", dpi = 800)
