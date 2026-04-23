# ==============================================================================
# Script Name: 07_Cox_Regression_Analysis.R
# Description: Performs univariate and multivariate Cox proportional hazards 
#              regression to extract Hazard Ratios (HR) and 95% CIs for Table 2.
#              Includes Proportional Hazards (PH) assumption testing via 
#              Schoenfeld residuals.
#
# CORRECTION LOG:
#   [BUG FIX] The data loading line was commented out. Because the script begins
#             with rm(list = ls()), the 'dat' object from a prior session is
#             cleared. The read.csv() call is now active so the script can run
#             independently without relying on a pre-loaded environment.
# ==============================================================================

# 1. Load required libraries
library(survival)
library(finalfit)
library(tidyverse)

# Clear environment
rm(list = ls())

# ==============================================================================
# Part 1: Data Preparation
# ==============================================================================
# [FIX] Uncommented: the script must load data explicitly after rm(list = ls())
dat <- read.csv("./data/01_Processed_Full_Dataset.csv")

# Standardize factor levels for clinical variables
# It is critical to set 'Negative' or 'Normal' as the reference level
dat$sex       <- factor(dat$sex,       levels = c("male", "female"))
dat$CEA_level <- factor(dat$CEA_level, levels = c("normal", "abnormal"))
dat$location  <- factor(dat$location,  levels = c("low", "middlehigh"))
dat$cTNM      <- as.factor(dat$cTNM)
dat$mrT       <- as.factor(dat$mrT)
dat$mrN       <- as.factor(dat$mrN)

# Set AI-mrEMVI status as a factor (Negative = reference)
dat$mrEMVI_AI <- factor(dat$mrEMVI_AI, levels = c(0, 1),
                        labels = c("Negative", "Positive"))

# Create directory for saving results
if(!dir.exists("./results")) { dir.create("./results") }

# ==============================================================================
# Part 2: Cox Proportional Hazards Regression (Table 2 Generation)
# ==============================================================================
cat("=== Starting Cox Regression Analysis ===\n")

# Define the dependent variable for Disease-Free Survival (DFS)
dependent_dfs <- "Surv(DFS_time, DFS_status)"

# Define all explanatory variables for univariate analysis
explanatory_all <- c("age", "sex", "CEA_level", "location",
                     "cTNM", "mrT", "mrN", "mrEMVI_AI")

# Define variables for multivariate analysis (selected based on study design)
explanatory_multi <- c("mrEMVI_AI", "mrT", "mrN", "CEA_level", "location")

# 2.1 DFS Cox Analysis
dfs_table <- dat %>%
  finalfit(dependent_dfs, explanatory_all, explanatory_multi,
           keep_models = TRUE)

write.csv(dfs_table[[1]],
          file = "./results/07_Table2_DFS_Cox_Results.csv",
          row.names = FALSE)
cat("DFS Cox Table generated and saved.\n")

# 2.2 OS Cox Analysis
dependent_os <- "Surv(OS_time, OS_status)"

os_table <- dat %>%
  finalfit(dependent_os, explanatory_all, explanatory_multi,
           keep_models = TRUE)

write.csv(os_table[[1]],
          file = "./results/07_Table2_OS_Cox_Results.csv",
          row.names = FALSE)
cat("OS Cox Table generated and saved.\n")

# ==============================================================================
# Part 3: Proportional Hazards (PH) Assumption Test
# ==============================================================================
cat("\n=== Verifying PH Assumption (Schoenfeld Residuals) ===\n")

# Construct the final multivariate model used in the study
final_model_dfs <- coxph(
  Surv(DFS_time, DFS_status) ~ mrEMVI_AI + mrT + mrN + CEA_level + location,
  data = dat
)

# Calculate and print Schoenfeld residuals
# A p-value > 0.05 for each variable indicates the PH assumption is met
ph_test_dfs <- cox.zph(final_model_dfs)
print(ph_test_dfs)

# Optional: Visualize the PH test for any variable showing p < 0.05
# plot(ph_test_dfs)

# Repeat for OS model
final_model_os <- coxph(
  Surv(OS_time, OS_status) ~ mrEMVI_AI + mrT + mrN + CEA_level + location,
  data = dat
)

ph_test_os <- cox.zph(final_model_os)
cat("\n=== OS Model PH Assumption Test ===\n")
print(ph_test_os)

cat("\n07_Cox_Regression_Analysis.R execution completed. Tables saved in ./results/\n")