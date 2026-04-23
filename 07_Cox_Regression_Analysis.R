# ==============================================================================
# Script Name: 07_Cox_Regression_Analysis.R
# Description: Performs univariate and multivariate Cox proportional hazards 
#              regression to extract Hazard Ratios (HR) and 95% CIs for Table 2.
#              Includes Proportional Hazards (PH) assumption testing via 
#              Schoenfeld residuals.
# ==============================================================================

# 1. Load required libraries (based on your main.R setup)
library(survival)
library(finalfit) # Primary tool for generating the summary table
library(tidyverse)

# Clear environment
rm(list = ls())

# ==============================================================================
# Part 1: Data Preparation
# ==============================================================================
# Load the preprocessed dataset
# dat <- read.csv("./data/01_Processed_Full_Dataset.csv")

# Standardize factor levels for clinical variables (matching main.R logic)
# It is critical to set 'Negative' or 'Normal' as the reference level (0)
dat$sex <- factor(dat$sex, levels = c("male", "female"))
dat$CEA_level <- factor(dat$CEA_level, levels = c("normal", "abnormal"))
dat$location <- factor(dat$location, levels = c("low", "middle", "high"))
dat$cTNM <- as.factor(dat$cTNM)
dat$mrT <- as.factor(dat$mrT)
dat$mrN <- as.factor(dat$mrN)

# Set AI-mrEMVI status as a factor (0 = Negative, 1 = Positive)
dat$mrEMVI_AI <- factor(dat$mrEMVI_AI, levels = c(0, 1), labels = c("Negative", "Positive"))

# Create directory for saving results
if(!dir.exists("./results")) { dir.create("./results") }

# ==============================================================================
# Part 2: Cox Proportional Hazards Regression (Table 2 Generation)
# ==============================================================================
cat("=== Starting Cox Regression Analysis ===\n")

# Define the dependent variable for Disease-Free Survival (DFS)
dependent_dfs <- "Surv(DFS_time, DFS_status)"

# Define all explanatory variables for univariate analysis
explanatory_all <- c("age", "sex", "CEA_level", "location", "cTNM", "mrT", "mrN", "mrEMVI_AI")

# Define variables for multivariate analysis (selected based on your study design)
explanatory_multi <- c("mrEMVI_AI", "mrT", "mrN", "CEA_level", "location")

# ------------------------------------------------------------------------------
# 2.1 DFS Cox Analysis
# ------------------------------------------------------------------------------
# finalfit combines univariate and multivariate results into a single clean table
dfs_table <- dat %>% 
  finalfit(dependent_dfs, explanatory_all, explanatory_multi, keep_models = TRUE)

# Export the formatted table to CSV
write.csv(dfs_table[[1]], file = "./results/07_Table2_DFS_Cox_Results.csv", row.names = FALSE)
print("DFS Cox Table generated.")

# ------------------------------------------------------------------------------
# 2.2 OS Cox Analysis
# ------------------------------------------------------------------------------
dependent_os <- "Surv(OS_time, OS_status)"

os_table <- dat %>% 
  finalfit(dependent_os, explanatory_all, explanatory_multi, keep_models = TRUE)

# Export the formatted table to CSV
write.csv(os_table[[1]], file = "./results/07_Table2_OS_Cox_Results.csv", row.names = FALSE)
print("OS Cox Table generated.")


# ==============================================================================
# Part 3: Proportional Hazards (PH) Assumption Test
# ==============================================================================
# Before finalizing the model, we must verify the PH assumption (crucial for SCI)
cat("\n=== Verifying PH Assumption (Schoenfeld Residuals) ===\n")

# Construct the multivariate model used in the study
final_model <- coxph(Surv(DFS_time, DFS_status) ~ mrEMVI_AI + mrT + mrN + CEA_level + location, data = dat)

# Calculate Schoenfeld residuals
ph_test <- cox.zph(final_model)

# Print the PH test results (A p-value > 0.05 indicates the assumption is met)
print(ph_test)

# Optional: Visualize the PH test to check for non-proportionality
# plot(ph_test)

cat("\n07_Cox_Regression_Analysis.R execution completed. Tables saved in ./results/.\n")