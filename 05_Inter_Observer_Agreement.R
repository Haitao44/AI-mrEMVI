# ==============================================================================
# Script Name: 05_Inter_Observer_Agreement.R
# Description: Calculation of Cohen's Kappa for inter-observer agreement, 
#              Z-tests for comparing agreement levels (AI vs. Radiologists),
#              and generation of a standardized Kappa heatmap.
#
# CORRECTION LOG:
#   [BUG FIX] The SE formula `sqrt(κ(1-κ)/n)` was incorrect.
#             This formula applies to proportions, NOT to Cohen's Kappa.
#             Kappa's SE requires marginal probability terms and is non-trivial
#             to compute by hand. The fix uses the SE values directly from
#             irr::kappa2(), which implements the correct Cohen (1960) formula.
#   [BUG FIX] For the Z-test comparing two averaged Kappa groups, the SE for 
#             each group is now derived by pooling the individual pair-level SEs
#             (obtained from kappa2()$se), rather than re-computing from the 
#             averaged Kappa value via the incorrect proportion formula.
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
# Assuming the file has columns: EMVIhht, EMVIzlj, EMVIyhf, EMVIlyl, EMVIxwx, EMVIylf, EMVIAI
Data <- read.csv("./data/kappahht.csv")

n_samples <- nrow(Data)

# ==============================================================================
# Part 2: Standard Kappa & 95% CI Calculation (Example: Two Readers)
# ==============================================================================
# Calculate unweighted Cohen's Kappa between two specific readers (e.g., R1 and R2)
kap <- kappa2(data.frame(Data$EMVIhht, Data$EMVIzlj), weight = "unweighted")

# [FIX] Extract Kappa value and SE directly from the kappa2() object.
# irr::kappa2() computes SE using the correct Cohen (1960) formula that
# accounts for marginal probabilities, unlike the proportion formula sqrt(κ(1-κ)/n).
kappa_value <- kap$value
se_kappa    <- kap$se     # <-- CORRECTED: use the SE from the kappa2 object

# Calculate 95% Confidence Interval using the corrected SE
lower_ci <- kappa_value - 1.96 * se_kappa
upper_ci <- kappa_value + 1.96 * se_kappa

# Print result
cat("=== Individual Reader Agreement (R1 vs R2) ===\n")
cat(sprintf("Kappa: %.3f\n", kappa_value))
cat(sprintf("Standard Error (from irr::kappa2): %.4f\n", se_kappa))
cat(sprintf("95%% CI: [%.3f, %.3f]\n\n", lower_ci, upper_ci))

# ==============================================================================
# Part 3: Z-test for Agreement Comparison (Two-sided)
# ==============================================================================
# Objective: Test if "AI vs Senior" agreement is significantly different from
#            "Senior vs Intermediate" agreement.
#
# [FIX] For each pairwise Kappa, we now extract the SE from kappa2() directly.
#       When averaging multiple pairs into a group-level Kappa, the combined SE
#       is computed by pooling the individual pair SEs via the root-mean-square,
#       which is the standard propagation-of-error approach for averaging
#       independent estimates.

# --- Group 1: AI vs Senior Radiologists (R5: EMVIylf, R6: EMVIxwx) ---
kap_ai_1 <- kappa2(data.frame(Data$EMVIAI, Data$EMVIxwx), weight = "unweighted")
kap_ai_2 <- kappa2(data.frame(Data$EMVIAI, Data$EMVIylf), weight = "unweighted")

kappa_ai_senior <- mean(c(kap_ai_1$value, kap_ai_2$value))

# [FIX] Pool individual SEs from kappa2() objects (root-mean-square of SEs for
# the average of k independent estimates = sqrt(sum(se_i^2)) / k)
se_ai_senior <- sqrt((kap_ai_1$se^2 + kap_ai_2$se^2)) / 2

# --- Group 2: Senior (R5, R6) vs Intermediate Radiologists (R3: EMVIyhf, R4: EMVIlyl) ---
kap_h1_m1 <- kappa2(data.frame(Data$EMVIxwx, Data$EMVIyhf), weight = "unweighted")
kap_h1_m2 <- kappa2(data.frame(Data$EMVIxwx, Data$EMVIlyl), weight = "unweighted")
kap_h2_m1 <- kappa2(data.frame(Data$EMVIylf, Data$EMVIyhf), weight = "unweighted")
kap_h2_m2 <- kappa2(data.frame(Data$EMVIylf, Data$EMVIlyl), weight = "unweighted")

kappa_senior_mid <- mean(c(kap_h1_m1$value, kap_h1_m2$value,
                           kap_h2_m1$value, kap_h2_m2$value))

# [FIX] Pool 4 individual SEs from kappa2() objects
se_senior_mid <- sqrt((kap_h1_m1$se^2 + kap_h1_m2$se^2 +
                       kap_h2_m1$se^2 + kap_h2_m2$se^2)) / 4

# --- Z-Test: Two-sided ---
# H0: The two group-level Kappas are equal.
se_diff <- sqrt(se_ai_senior^2 + se_senior_mid^2)
z_value <- (kappa_ai_senior - kappa_senior_mid) / se_diff
p_value <- 2 * (1 - pnorm(abs(z_value)))   # Two-sided p-value

cat("=== Z-Test: Agreement Comparison ===\n")
cat(sprintf("Kappa (AI vs Senior, avg.):      %.3f  [SE: %.4f]\n", kappa_ai_senior, se_ai_senior))
cat(sprintf("Kappa (Senior vs Mid, avg.):     %.3f  [SE: %.4f]\n", kappa_senior_mid, se_senior_mid))
cat(sprintf("Pooled SE of difference:         %.4f\n", se_diff))
cat(sprintf("Z-value:                         %.3f\n", z_value))
cat(sprintf("P-value (two-sided):             %.4f\n\n", p_value))

# ==============================================================================
# Part 4: Full Pairwise Kappa Matrix with 95% CIs
# ==============================================================================
# Define the columns representing the 6 readers and AI in correct order
# (Please verify the column names match your actual CSV header)
reader_cols   <- c("EMVIhht", "EMVIzlj", "EMVIyhf", "EMVIlyl", "EMVIylf", "EMVIxwx", "EMVIAI")
reader_labels <- c("R1", "R2", "R3", "R4", "R5", "R6", "AI")

# Function to calculate pairwise Kappa matrix (values only, for heatmap)
get_kappa_matrix <- function(df, cols) {
  n <- length(cols)
  mat <- matrix(1.0, nrow = n, ncol = n)   # Diagonal = 1 (perfect self-agreement)
  for (i in 1:(n - 1)) {
    for (j in (i + 1):n) {
      k_obj    <- kappa2(data.frame(df[[cols[i]]], df[[cols[j]]]),
                         weight = "unweighted")
      mat[i, j] <- k_obj$value
      mat[j, i] <- k_obj$value
    }
  }
  rownames(mat) <- reader_labels
  colnames(mat) <- reader_labels
  return(mat)
}

# Generate the full pairwise Kappa matrix
kappa_mat <- get_kappa_matrix(Data, reader_cols)

cat("=== Full Pairwise Kappa Matrix ===\n")
print(round(kappa_mat, 3))

# ==============================================================================
# Part 5: Generate Kappa Agreement Heatmap (Lower Triangle)
# ==============================================================================
# Extract only the lower triangle (including diagonal) to match manuscript layout
kappa_mat_lower <- kappa_mat
kappa_mat_lower[upper.tri(kappa_mat_lower)] <- NA

# Melt the matrix for ggplot
melted_kappa <- melt(kappa_mat_lower, na.rm = TRUE)

# Ensure factor levels are ordered correctly to create bottom-left to top-right diagonal layout
melted_kappa$Var1 <- factor(melted_kappa$Var1, levels = reader_labels)
melted_kappa$Var2 <- factor(melted_kappa$Var2, levels = rev(reader_labels))  # Reverse Y-axis

# Plot the Heatmap
p_heatmap <- ggplot(data = melted_kappa, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = round(value, 3)), color = "black", size = 5, fontface = "bold") +
  
  # Custom color gradient: Yellow -> White -> Blue
  scale_fill_gradientn(
    colors = c("#E6C86E", "white", "#4B84A6"),
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    name   = "Kappa"
  ) +
  
  # Move Y-axis labels to the right side
  scale_y_discrete(position = "right") +
  
  # Clean theme
  theme_minimal(base_size = 14) +
  theme(
    axis.title.x      = element_blank(),
    axis.title.y      = element_blank(),
    panel.grid.major  = element_blank(),
    panel.grid.minor  = element_blank(),
    axis.text.x       = element_text(size = 13, color = "#333333", margin = margin(t = 10)),
    axis.text.y       = element_text(size = 13, color = "#333333", margin = margin(l = 10)),
    legend.position   = "right",
    legend.title      = element_text(size = 14, face = "bold"),
    legend.text       = element_text(size = 12),
    plot.margin       = margin(20, 20, 20, 20)
  ) +
  coord_fixed()

# Display the heatmap
print(p_heatmap)

# ==============================================================================
# Part 6: Export Plot
# ==============================================================================
if(!dir.exists("./plots")) { dir.create("./plots") }

ggsave(filename = "./plots/05_Inter_Observer_Heatmap.pdf", plot = p_heatmap,
       width = 7, height = 6, dpi = 300)
ggsave(filename = "./plots/05_Inter_Observer_Heatmap.png", plot = p_heatmap,
       width = 7, height = 6, dpi = 300)

cat("05_Inter_Observer_Agreement.R execution completed. Heatmap saved to ./plots/\n")