# ==============================================================================
# Script Name: 06_Kaplan_Meier_Survival.R
# Description: Automated Kaplan-Meier survival analysis for overall, multicenter, 
#              and various clinical/imaging subgroup cohorts.
# Parameters: Uses NPG color palette and strictly follows the visual style 
#             established in the original study.
#
# CORRECTION LOG:
#   [BUG FIX] The data loading line was commented out. Because the script begins
#             with rm(list = ls()), the 'dat' object from a prior session is
#             cleared. The read.csv() call is now active so the script can run
#             independently without relying on a pre-loaded environment.
# ==============================================================================

# 1. Load required libraries
library(survival)
library(survminer)
library(ggsci)
library(tidyverse)

# Clear environment
rm(list = ls())

# ==============================================================================
# Part 1: Data Preparation
# ==============================================================================
# [FIX] Uncommented: the script must load data explicitly after rm(list = ls())
dat <- read.csv("./data/01_Processed_Full_Dataset.csv")

# Ensure AI-prediction is a factor with clear labels
dat$mrEMVI_AI <- factor(dat$mrEMVI_AI, levels = c(0, 1),
                        labels = c("Negative", "Positive"))

# Create directory for saving plots
if(!dir.exists("./plots/KM_Curves")) {
  dir.create("./plots/KM_Curves", recursive = TRUE)
}

# ==============================================================================
# Part 2: Define the Core Plotting Function
# ==============================================================================
generate_standard_km <- function(df, time_var, status_var, title_text, file_prefix) {
  
  # Construct the survival formula
  formula_str <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ mrEMVI_AI"))
  fit <- survfit(formula_str, data = df)
  
  # Determine Y-axis label based on the variable type
  y_label <- ifelse(grepl("DFS", time_var),
                    'Disease Free Survival (DFS) [%]',
                    'Overall Survival (OS) [%]')
  
  # Generate the plot using ggsurvplot
  p <- ggsurvplot(
    fit,
    data           = df,
    size           = 1.5,
    xlim           = c(0, 5),
    break.time.by  = 1,
    conf.int       = FALSE,
    pval           = TRUE,
    risk.table     = TRUE,
    palette        = pal_npg("nrc")(10),
    xlab           = 'Year',
    ylab           = y_label,
    axes.offset    = FALSE,
    title          = title_text
  )
  
  # Export high-resolution PDF
  save_path <- paste0("./plots/KM_Curves/", file_prefix, ".pdf")
  pdf(save_path, width = 8, height = 7, onefile = FALSE)
  print(p)
  dev.off()
  
  cat(sprintf("Saved: %s\n", save_path))
}

# ==============================================================================
# Part 3: Batch Execution of Survival Analyses
# ==============================================================================
cat("Starting batch processing of KM curves...\n")

# 3.1 Overall Performance (DFS & OS)
generate_standard_km(dat, "DFS_time", "DFS_status", "Overall DFS", "01_Overall_DFS")
generate_standard_km(dat, "OS_time",  "OS_status",  "Overall OS",  "01_Overall_OS")

# 3.2 Individual Center Analysis (Multicenter Validation)
all_centers <- unique(na.omit(dat$center))
for (center_id in all_centers) {
  subset_dat <- dat %>% filter(center == center_id)
  generate_standard_km(subset_dat, "DFS_time", "DFS_status",
                       paste("Cohort:", center_id),
                       paste0("02_Center_DFS_", center_id))
}

# 3.3 Clinical Subgroup Analysis
clinical_subgroups <- c("pCR", "mrT", "mrN", "location")
for (variable in clinical_subgroups) {
  levels_list <- unique(na.omit(dat[[variable]]))
  for (lvl in levels_list) {
    subset_dat <- dat[dat[[variable]] == lvl, ]
    if (nrow(subset_dat) > 10) {
      generate_standard_km(subset_dat, "DFS_time", "DFS_status",
                           paste("Subgroup:", variable, "-", lvl),
                           paste0("03_Subgroup_", variable, "_", lvl))
    }
  }
}

# 3.4 MRI Imaging Parameter Robustness Analysis
imaging_subgroups <- c("STgroup", "SBSgroup", "PSgroup")
for (param in imaging_subgroups) {
  levels_list <- unique(na.omit(dat[[param]]))
  for (lvl in levels_list) {
    subset_dat <- dat[dat[[param]] == lvl, ]
    if (nrow(subset_dat) > 10) {
      generate_standard_km(subset_dat, "DFS_time", "DFS_status",
                           paste("Imaging Parameter:", param, "-", lvl),
                           paste0("04_Imaging_", param, "_", lvl))
    }
  }
}

cat("Batch KM curve generation completed. Results saved in ./plots/KM_Curves/\n")