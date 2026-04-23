# ==============================================================================
# Script Name: 03_Diagnostic_Performance.R
# Description: Calculation of independent diagnostic performance metrics for the 
#              primary AI model (nnUNet v2) (Accuracy, Sensitivity, Specificity, 
#              PPV, NPV, AUC) with 95% Confidence Intervals. Generates a custom 
#              fan-shaped confusion matrix plot.
#
#              * SUPPLEMENTARY MODEL COMPARISON NOTE *:
#              The exact same calculation methodology and functions defined in 
#              this script are utilized to evaluate the performance of the 
#              comparative deep learning models (UNETR++, TransUNet, and 
#              SegResNet) on the validation cohorts to ensure strict consistency.
# ==============================================================================

# 1. Load required libraries
library(dplyr)
library(binom)
library(pROC)
library(kableExtra)
library(ggplot2)

# Clear environment
rm(list = ls())

# ==============================================================================
# Part 1: Data Loading
# ==============================================================================
# Load preprocessed datasets generated from Step 01
# Note: Adjust relative paths according to your repository structure
dat_V1 <- read.csv("./data/01_Processed_Training_Cohort.csv") # SYSU6 (Validation Cohort 1)
dat_V2 <- read.csv("./data/01_Processed_External_Validation_Cohort.csv") # SXCH, FDCC, GDPH (Validation Cohort 2)

# Combine for overall performance evaluation
dat_ALL <- bind_rows(dat_V1, dat_V2)

# Ensure results directory exists
if(!dir.exists("./results")) { dir.create("./results") }
if(!dir.exists("./plots")) { dir.create("./plots") }

# ==============================================================================
# Part 2: Define Diagnostic Metrics Evaluation Function
# ==============================================================================

# Function to calculate metrics, 95% CIs, and format as "Value (Lower-Upper)"
evaluate_performance <- function(data, actual_col = "mrEMVI", pred_col = "mrEMVI_AI", cohort_name = "Cohort") {
  
  # Ensure target columns are numeric binary (0 and 1)
  actual <- as.numeric(as.character(data[[actual_col]]))
  predicted <- as.numeric(as.character(data[[pred_col]]))
  
  # Extract confusion matrix components
  TP <- sum(actual == 1 & predicted == 1, na.rm = TRUE)
  TN <- sum(actual == 0 & predicted == 0, na.rm = TRUE)
  FP <- sum(actual == 0 & predicted == 1, na.rm = TRUE)
  FN <- sum(actual == 1 & predicted == 0, na.rm = TRUE)
  
  # Helper function: Calculate 95% CI using Wilson method and format to string
  format_metric <- function(success, trials) {
    if (trials == 0 || is.na(trials)) return("NA")
    res <- binom.confint(success, trials, method = "wilson")
    sprintf("%.1f%% (%.1f%%–%.1f%%)", res$mean * 100, res$lower * 100, res$upper * 100)
  }
  
  # Calculate metrics
  acc_str  <- format_metric(TP + TN, TP + TN + FP + FN)
  sens_str <- format_metric(TP, TP + FN)
  spec_str <- format_metric(TN, TN + FP)
  ppv_str  <- format_metric(TP, TP + FP)
  npv_str  <- format_metric(TN, TN + FN)
  
  # Calculate AUC and 95% CI using pROC package
  roc_obj <- roc(actual, predicted, quiet = TRUE)
  auc_ci <- ci.auc(roc_obj) # Returns: lower, AUC, upper
  auc_str <- sprintf("%.3f (%.3f–%.3f)", auc_ci[2], auc_ci[1], auc_ci[3])
  
  # Assemble results into a single-row dataframe
  res <- data.frame(
    Cohort = cohort_name,
    `Accuracy (95% CI)` = acc_str,
    `Sensitivity (95% CI)` = sens_str,
    `Specificity (95% CI)` = spec_str,
    `PPV (95% CI)` = ppv_str,
    `NPV (95% CI)` = npv_str,
    `AUC (95% CI)` = auc_str,
    check.names = FALSE
  )
  
  return(res)
}

# ==============================================================================
# Part 3: Execute Metric Calculations and Export Tables
# ==============================================================================

# ------------------------------------------------------------------------------
# NOTE FOR COMPARATIVE MODEL EXPERIMENTS:
# Once the predictions for UNETR++, TransUNet, and SegResNet are extracted, 
# you can easily generate their performance metrics by changing the `pred_col` 
# argument below. 
# Example: evaluate_performance(dat_V2, pred_col = "mrEMVI_UNETR", cohort_name = "UNETR++")
# ------------------------------------------------------------------------------

# Batch execute and combine results for the primary nnUNet v2 model
results_table <- bind_rows(
  evaluate_performance(dat_ALL, cohort_name = "Combined Cohorts (nnUNet v2)"),
  evaluate_performance(dat_V1,  cohort_name = "Validation Cohort 1 (nnUNet v2)"),
  evaluate_performance(dat_V2,  cohort_name = "Validation Cohort 2 (nnUNet v2)")
)

# Export standard CSV
write.csv(results_table, file = "./results/03_Classification_Metrics.csv", row.names = FALSE)

# Generate visual tables using kableExtra (Split to match manuscript layout)
top_half <- results_table[, c(1, 2, 3, 4)]
bottom_half <- results_table[, c(1, 5, 6, 7)]

# Print Top Half (Accuracy, Sensitivity, Specificity)
kable(top_half, row.names = FALSE, align = c("l", "c", "c", "c")) %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = FALSE, font_size = 14) %>%
  column_spec(1, bold = TRUE) %>%
  add_header_above(c("Classification Performance Metrics of the Model" = 4), align = "l", bold = TRUE, font_size = 16) %>%
  print()

# Print Bottom Half (PPV, NPV, AUC)
kable(bottom_half, row.names = FALSE, align = c("l", "c", "c", "c")) %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = FALSE, font_size = 14) %>%
  column_spec(1, bold = TRUE) %>%
  print()

# ==============================================================================
# Part 4: Define Fan-shaped Confusion Matrix Plot Function
# ==============================================================================

# Custom visualization for Confusion Matrix
draw_fan_cm <- function(actual_vec, predicted_vec, title_text, custom_max = NULL) {
  actual_num    <- as.numeric(as.character(actual_vec))
  predicted_num <- as.numeric(as.character(predicted_vec))
  
  TP <- sum(actual_num == 1 & predicted_num == 1, na.rm = TRUE)
  FN <- sum(actual_num == 1 & predicted_num == 0, na.rm = TRUE)
  FP <- sum(actual_num == 0 & predicted_num == 1, na.rm = TRUE)
  TN <- sum(actual_num == 0 & predicted_num == 0, na.rm = TRUE)
  
  sum_pred_pos <- TP + FP
  sum_pred_neg <- FN + TN
  pct_TP <- ifelse(sum_pred_pos == 0, 0, TP / sum_pred_pos)
  pct_FP <- ifelse(sum_pred_pos == 0, 0, FP / sum_pred_pos)
  pct_FN <- ifelse(sum_pred_neg == 0, 0, FN / sum_pred_neg)
  pct_TN <- ifelse(sum_pred_neg == 0, 0, TN / sum_pred_neg)
  
  max_r <- 0.4
  r_tp <- max_r * sqrt(pct_TP); r_fp <- max_r * sqrt(pct_FP)
  r_fn <- max_r * sqrt(pct_FN); r_tn <- max_r * sqrt(pct_TN)
  
  # Determine max limit for color scale
  if (is.null(custom_max)) {
    max_count <- max(TP, FN, FP, TN)
  } else {
    max_count <- custom_max
  }
  
  # Polygon generator
  fan_polygon <- function(cx, cy, r, start_deg, end_deg, n = 200) {
    if (r == 0) return(data.frame(x = cx, y = cy))
    angles <- seq(start_deg * pi / 180, end_deg * pi / 180, length.out = n)
    data.frame(x = c(cx, cx + r * cos(angles), cx), y = c(cy, cy + r * sin(angles), cy))
  }
  
  poly_tp <- fan_polygon(0.5, 0.5, r_tp, 90, 180)
  poly_fn <- fan_polygon(0.5, 0.5, r_fn, 0, 90)
  poly_fp <- fan_polygon(0.5, 0.5, r_fp, 180, 270)
  poly_tn <- fan_polygon(0.5, 0.5, r_tn, 270, 360)
  
  # Assign actual values for continuous fill mapping
  poly_tp$val <- TP
  poly_fn$val <- FN
  poly_fp$val <- FP
  poly_tn$val <- TN
  
  # Base plot with thick black borders
  p <- ggplot() +
    annotate("rect", xmin = 0.5 - max_r, xmax = 0.5, ymin = 0.5, ymax = 0.5 + max_r, fill = NA, color = "black", linewidth = 1.25) +
    annotate("rect", xmin = 0.5, xmax = 0.5 + max_r, ymin = 0.5, ymax = 0.5 + max_r, fill = NA, color = "black", linewidth = 1.25) +
    annotate("rect", xmin = 0.5 - max_r, xmax = 0.5, ymin = 0.5 - max_r, ymax = 0.5, fill = NA, color = "black", linewidth = 1.25) +
    annotate("rect", xmin = 0.5, xmax = 0.5 + max_r, ymin = 0.5 - max_r, ymax = 0.5, fill = NA, color = "black", linewidth = 1.25) +
    
    # Map 'val' to fill aesthetic for proper colorbar rendering
    geom_polygon(data = poly_tp, aes(x, y, fill = val)) + 
    geom_polygon(data = poly_fn, aes(x, y, fill = val)) +
    geom_polygon(data = poly_fp, aes(x, y, fill = val)) + 
    geom_polygon(data = poly_tn, aes(x, y, fill = val))
  
  # Labels and annotations
  label_w <- 0.08; label_h <- 0.08
  p <- p +
    annotate("rect", xmin = 0.5 - max_r - label_w, xmax = 0.5 - max_r, ymin = 0.5, ymax = 0.5 + max_r, fill = "#F2F2F2", color = "black", linewidth = 1.25) +
    annotate("text", x = 0.5 - max_r - label_w/2, y = 0.5 + max_r/2, label = "Positive", angle = 90, fontface = "bold", size = 4) +
    annotate("rect", xmin = 0.5 - max_r - label_w, xmax = 0.5 - max_r, ymin = 0.5 - max_r, ymax = 0.5, fill = "#F2F2F2", color = "black", linewidth = 1.25) +
    annotate("text", x = 0.5 - max_r - label_w/2, y = 0.5 - max_r/2, label = "Negative", angle = 90, fontface = "bold", size = 4) +
    annotate("rect", xmin = 0.5 - max_r, xmax = 0.5, ymin = 0.5 + max_r, ymax = 0.5 + max_r + label_h, fill = "#F2F2F2", color = "black", linewidth = 1.25) +
    annotate("text", x = 0.5 - max_r/2, y = 0.5 + max_r + label_h/2, label = "Positive", fontface = "bold", size = 4) +
    annotate("rect", xmin = 0.5, xmax = 0.5 + max_r, ymin = 0.5 + max_r, ymax = 0.5 + max_r + label_h, fill = "#F2F2F2", color = "black", linewidth = 1.25) +
    annotate("text", x = 0.5 + max_r/2, y = 0.5 + max_r + label_h/2, label = "Negative", fontface = "bold", size = 4)
  
  p <- p + 
    annotate("text", x = 0.5 - max_r - label_w - 0.05, y = 0.5, label = "Actual", angle = 90, fontface = "bold", size = 5) +
    annotate("text", x = 0.5, y = 0.5 + max_r + label_h + 0.05, label = "Predicted", fontface = "bold", size = 5) +
    annotate("text", x = 0.5, y = 0.5 + max_r + label_h + 0.12, label = title_text, fontface = "bold", size = 5.5)
  
  lbl_off <- max_r * 0.75
  p <- p + 
    annotate("text", x = 0.5 - lbl_off, y = 0.53 + lbl_off, label = sprintf("TP\n(%.1f%%)", pct_TP*100), fontface = "bold", size = 4) +
    annotate("text", x = 0.5 + lbl_off, y = 0.53 + lbl_off, label = sprintf("FN\n(%.1f%%)", pct_FN*100), fontface = "bold", size = 4) +
    annotate("text", x = 0.5 - lbl_off, y = 0.47 - lbl_off, label = sprintf("FP\n(%.1f%%)", pct_FP*100), fontface = "bold", size = 4) +
    annotate("text", x = 0.5 + lbl_off, y = 0.47 - lbl_off, label = sprintf("TN\n(%.1f%%)", pct_TN*100), fontface = "bold", size = 4)
  
  cnt_off <- max_r * 0.15
  p <- p + 
    annotate("text", x = 0.5 - cnt_off, y = 0.5 + cnt_off, label = TP, fontface = "bold", size = 4) +
    annotate("text", x = 0.5 + cnt_off, y = 0.5 + cnt_off, label = FN, fontface = "bold", size = 4) +
    annotate("text", x = 0.5 - cnt_off, y = 0.5 - cnt_off, label = FP, fontface = "bold", size = 4) +
    annotate("text", x = 0.5 + cnt_off, y = 0.5 - cnt_off, label = TN, fontface = "bold", size = 4)
  
  # Configure continuous color scale and preserve the right-side legend
  p <- p + 
    scale_fill_gradient(low = "#F2F2F2", high = "#1a4d7a", name = "Count Value",
                        limits = c(0, max_count), 
                        breaks = round(seq(0, max_count, length.out = 6)),
                        guide = guide_colorbar(barheight = 10, barwidth = 1.2, frame.colour = "black", ticks.colour = "black")) +
    coord_fixed(xlim = c(0.5 - max_r - label_w - 0.1, 0.5 + max_r + 0.25), ylim = c(0.5 - max_r - 0.05, 0.5 + max_r + label_h + 0.15), clip = "off") +
    theme_void(base_family = "sans") + 
    theme(legend.position = c(0.95, 0.5), legend.justification = c(0, 0.5),
          legend.title = element_text(size = 11, face = "bold"), 
          legend.text = element_text(size = 10, face = "bold"),
          plot.margin = margin(10, 10, 10, 10))
  
  return(p)
}

# ==============================================================================
# Part 5: Generate and Save Plots
# ==============================================================================

# Extract target vectors for Validation Cohort 2
gold_standard <- dat_V2$mrEMVI
predictions <- dat_V2$mrEMVI_AI

# Generate plot
p_cm_dat <- draw_fan_cm(
  actual_vec = gold_standard, 
  predicted_vec = predictions, 
  title_text = "Confusion Matrix: Validation Cohort 2",
  custom_max = 105
)

# Display plot
print(p_cm_dat)

# Save high-resolution plot for manuscript publication
ggsave(filename = "./plots/03_Confusion_Matrix_Cohort2.pdf", plot = p_cm_dat, width = 8, height = 6, dpi = 300)
ggsave(filename = "./plots/03_Confusion_Matrix_Cohort2.png", plot = p_cm_dat, width = 8, height = 6, dpi = 300)

cat("03_Diagnostic_Performance.R execution completed. Results and plots saved.\n")