# ==============================================================================
# Script Name: 05_Inter_Observer_Agreement.R
# Description: Calculation of Cohen's Kappa for inter-observer agreement, 
#              Z-tests for comparing agreement levels (AI vs. Radiologists),
#              and generation of a standardized Kappa heatmap.
# ==============================================================================

# 1. Load required libraries
library(irr)      # For calculating Cohen's Kappa
library(boot)     # For bootstrapping (if needed)
library(ggplot2)  # For plotting the heatmap
library(reshape2) # For data melting
library(dplyr)

# Clear environment
rm(list = ls())

# ==============================================================================
# Part 1: Data Loading & Preparation
# ==============================================================================
# Load the raw ratings data
# Note: Adjust the relative path according to your GitHub repository structure
# Assuming the file has columns like EMVIhht, EMVIzlj, EMVIyhf, EMVIlyl, EMVIxwx, EMVIylf, EMVIAI
Data <- read.csv("./data/kappahht.csv")

# ==============================================================================
# Part 2: Standard Kappa & 95% CI Calculation (Example: Two Readers)
# ==============================================================================
# Calculate unweighted Cohen's Kappa between two specific readers (e.g., R1 and R2)
kap <- kappa2(data.frame(Data$EMVIhht, Data$EMVIzlj), weight = "unweighted")

# Extract Kappa value and calculate Standard Error (SE)
kappa_value <- kap$value
n_samples <- nrow(Data)
se_kappa <- sqrt((kappa_value * (1 - kappa_value)) / n_samples)

# Calculate 95% Confidence Interval
lower_ci <- kappa_value - 1.96 * se_kappa
upper_ci <- kappa_value + 1.96 * se_kappa

# Print result
cat("=== Individual Reader Agreement ===\n")
cat(sprintf("Kappa: %.3f\n", kappa_value))
cat(sprintf("Standard Error: %.3f\n", se_kappa))
cat(sprintf("95%% CI: [%.3f, %.3f]\n\n", lower_ci, upper_ci))

# ==============================================================================
# Part 3: Z-test for Agreement Comparison (Updated to Two-sided)
# ==============================================================================
# Objective: Test if AI vs Senior is significantly different from Senior vs Intermediate

# 1. AI vs Senior (R5: ylf, R6: xwx)
kap_ai_1 <- kappa2(data.frame(Data$EMVIAI, Data$EMVIxwx))$value
kap_ai_2 <- kappa2(data.frame(Data$EMVIAI, Data$EMVIylf))$value
kappa_ai_senior <- mean(c(kap_ai_1, kap_ai_2))
se_ai_senior <- sqrt((kappa_ai_senior * (1 - kappa_ai_senior)) / n_samples)

# 2. Senior (R5, R6) vs Intermediate (R3: yhf, R4: lyl)
kap_h1_m1 <- kappa2(data.frame(Data$EMVIxwx, Data$EMVIyhf))$value
kap_h1_m2 <- kappa2(data.frame(Data$EMVIxwx, Data$EMVIlyl))$value
kap_h2_m1 <- kappa2(data.frame(Data$EMVIylf, Data$EMVIyhf))$value
kap_h2_m2 <- kappa2(data.frame(Data$EMVIylf, Data$EMVIlyl))$value
kappa_senior_mid <- mean(c(kap_h1_m1, kap_h1_m2, kap_h2_m1, kap_h2_m2))
se_senior_mid <- sqrt((kappa_senior_mid * (1 - kappa_senior_mid)) / n_samples)

# 3. Z-Test calculation (Two-sided test / 双边检验)
se_diff <- sqrt(se_ai_senior^2 + se_senior_mid^2)
z_value <- (kappa_ai_senior - kappa_senior_mid) / se_diff

# 核心修改：双边检验 P 值计算公式
p_value <- 2 * (1 - pnorm(abs(z_value))) 

cat("=== Z-Test: Agreement Comparison ===\n")
cat(sprintf("Kappa (AI vs Senior avg.): %.3f\n", kappa_ai_senior))
cat(sprintf("Kappa (Senior vs Mid avg.): %.3f\n", kappa_senior_mid))
cat(sprintf("Z-value: %.3f\n", z_value))
cat(sprintf("P-value (two-sided): %.4f\n\n", p_value))

# ==============================================================================
# Part 4: Generate Kappa Agreement Heatmap
# ==============================================================================

# Define the columns representing the 6 readers and AI in correct order
# (Please verify the column names match your actual CSV header)
reader_cols <- c("EMVIhht", "EMVIzlj", "EMVIyhf", "EMVIlyl", "EMVIylf", "EMVIxwx", "EMVIAI")
reader_labels <- c("R1", "R2", "R3", "R4", "R5", "R6", "AI")

# Function to calculate pairwise kappa matrix
get_kappa_matrix <- function(df, cols) {
  n <- length(cols)
  mat <- matrix(1, nrow = n, ncol = n) # Diagonal is 1
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      k_val <- kappa2(data.frame(df[[cols[i]]], df[[cols[j]]]))$value
      mat[i, j] <- k_val
      mat[j, i] <- k_val
    }
  }
  rownames(mat) <- reader_labels
  colnames(mat) <- reader_labels
  return(mat)
}

# Generate the matrix
kappa_mat <- get_kappa_matrix(Data, reader_cols)

# Extract only the lower triangle (including diagonal) to match the manuscript image
kappa_mat[upper.tri(kappa_mat)] <- NA

# Melt the matrix for ggplot
melted_kappa <- melt(kappa_mat, na.rm = TRUE)

# Ensure factor levels are ordered correctly to create the bottom-left to top-right diagonal layout
melted_kappa$Var1 <- factor(melted_kappa$Var1, levels = reader_labels)
melted_kappa$Var2 <- factor(melted_kappa$Var2, levels = rev(reader_labels)) # Reverse Y-axis

# Plot the Heatmap
p_heatmap <- ggplot(data = melted_kappa, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white", linewidth = 0.5) + # Add white borders
  geom_text(aes(label = round(value, 3)), color = "black", size = 5, fontface = "bold") +
  
  # Custom color gradient matching the provided image: Yellow -> White -> Blue
  scale_fill_gradientn(
    colors = c("#E6C86E", "white", "#4B84A6"),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    name = "kappa"
  ) +
  
  # Move Y-axis labels to the right side
  scale_y_discrete(position = "right") +
  
  # Clean theme modifications
  theme_minimal(base_size = 14) +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 13, color = "#333333", margin = margin(t = 10)),
    axis.text.y = element_text(size = 13, color = "#333333", margin = margin(l = 10)),
    legend.position = "right",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12),
    plot.margin = margin(20, 20, 20, 20)
  ) +
  coord_fixed() # Keep tiles strictly square

# Display the heatmap
print(p_heatmap)

# ==============================================================================
# Part 5: Export Plot
# ==============================================================================
# Ensure results directory exists
if(!dir.exists("./plots")) { dir.create("./plots") }

# Save high-resolution plot for manuscript publication
ggsave(filename = "./plots/06_Inter_Observer_Heatmap.pdf", plot = p_heatmap, width = 7, height = 6, dpi = 300)
ggsave(filename = "./plots/06_Inter_Observer_Heatmap.png", plot = p_heatmap, width = 7, height = 6, dpi = 300)

cat("06_Inter_Observer_Agreement.R execution completed. Heatmap saved.\n")