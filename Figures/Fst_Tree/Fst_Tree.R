# Load required libraries
library(ape)
library(phangorn)
library(ggplot2)
library(ggtree)
library(dplyr)

# Clear environment
rm(list=ls())

# Read the data
# This file contains allele frequency (AF) data for 5 lactase persistence (LP) SNPs, as presented in the supplementary tables for the UAE and its population components, along with over 100 other global populations.
data <- read.csv("data.csv", check.names = FALSE) 

# Extract the SNP data (the 5 SNPs columns)
snp_data <- data[, c("-14010G>C", "-14009T>G", "-13915T>G", "-13910C>T", "-13907C>G")]

# Function to calculate Fst pairwise
calculate_fst <- function(p1, p2) {
  valid_indices <- !is.na(p1) & !is.na(p2)
  if (sum(valid_indices) == 0) return(NA)
  
  p1 <- p1[valid_indices]
  p2 <- p2[valid_indices]
  
  p_bar <- (p1 + p2) / 2
  valid_p_bar <- p_bar > 0 & p_bar < 1
  
  if (sum(valid_p_bar) == 0) return(NA)
  
  fst <- (p1[valid_p_bar] - p2[valid_p_bar])^2 / (p_bar[valid_p_bar] * (1 - p_bar[valid_p_bar]))
  
  return(mean(fst, na.rm = TRUE))
}

head(data)
# Credata# Create an Fst matrix
n <- nrow(data)
fst_matrix <- matrix(0, nrow = n, ncol = n)
rownames(fst_matrix) <- paste0(data$Country,"_",data$Population)
colnames(fst_matrix) <- paste0(data$Country,"_",data$Population)

for (i in 1:n) {
  for (j in 1:n) {
    if (i != j) {
      fst_val <- calculate_fst(as.numeric(snp_data[i, ]), as.numeric(snp_data[j, ]))
      fst_matrix[i, j] <- ifelse(is.na(fst_val), 0, fst_val)  # Replace NA with 0
    }
  }
}

# Convert Fst matrix to distance matrix
fst_dist <- as.dist(fst_matrix)

# Create neighbor-joining tree
nj_tree <- njs(fst_dist)

# Ensure Population matches tree tip labels
plot_data <- data.frame(
  label = nj_tree$tip.label,  # Ensure correct linkage
  Region = data$region,
  Country = data$Country
)

# Identify UAE samples
plot_data$Region <- ifelse(grepl("UAE", plot_data$Country, ignore.case = TRUE), "UAE", plot_data$Region)

# Define colors
continent_colors <- c(
  "UAE" = "black", 
  "Africa" = "#66c2a5", 
  "Asia" = "#fc8d62", 
  "Europe" = "#8da0cb", 
  "Middle East" = "#e78ac3"
)

# Create the tree plot
options(ignore.negative.edge = TRUE)
p <- ggtree(nj_tree, layout = "rectangular") %<+% plot_data +
  geom_tiplab(aes(label = label, color = Region), size = 2.5, hjust = -0.1, align=FALSE) +
  scale_color_manual(
    values = continent_colors,
    guide = guide_legend(override.aes = list(shape = 16, size = 4))  # Change shape
  ) +
  theme_tree2() +
  theme(legend.position = "right") +
  xlim(0, max(node.depth.edgelength(nj_tree)) * 1.5)
p
# Adjust layout and save plot
p <- p + theme(plot.margin = margin(10, 10, 10, 10))

ggsave("fst_tree_plot_final.pdf", p, width = 16, height = 12)
ggsave("fst_tree_plot_final.png", p, width = 16, height = 12)

print(p)
print(c("fst_tree_plot_final.pdf", "fst_tree_plot_final.png"))
