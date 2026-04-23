# ==============================================================================
# Script Name: 08_Incremental_Value_Analysis.R
# Description: Evaluates the incremental prognostic value of AI-mrEMVI by 
#              comparing the C-index of three models:
#              1) Clinical Model
#              2) Clinical + Radiologist mrEMVI
#              3) Clinical + AI-mrEMVI
#              Includes NA-safe bootstrap correction for C-index, delta 
#              comparisons with 95% CIs and P-values, and generates Boxplots.
# ==============================================================================

library(survival)
library(boot)
library(dplyr)
library(ggplot2)

# Clear environment
rm(list = ls())

# ==============================================================================
# Part 1: Data Preparation
# ==============================================================================
# Load the preprocessed dataset (Replace with actual path relative to repository)
dat <- read.csv("./data/01_Processed_Full_Dataset.csv")

# Define all required variables for the survival models
vars_all <- c("DFS_time", "DFS_status", "OS_time", "OS_status",
              "mrT", "mrN", "CEA_level", "location", "mrEMVI", "mrEMVI_AI")

# Keep only complete cases to ensure fair comparison across models
dat_cc <- dat[complete.cases(dat[, vars_all]), vars_all]

# Ensure categorical variables are factors
cat_vars <- c("mrT", "mrN", "CEA_level", "location", "mrEMVI", "mrEMVI_AI")
dat_cc <- dat_cc %>% mutate(across(all_of(cat_vars), as.factor))

# Create directories for saving results
if(!dir.exists("./results")) { dir.create("./results") }
if(!dir.exists("./plots")) { dir.create("./plots") }

# ==============================================================================
# Part 2: Core Modeling Functions
# ==============================================================================

# 2.1 Function to fit all three Cox models simultaneously
fit3models <- function(d, time_var, status_var) {
  # Model 1: Purely Clinical Features
  f1 <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ mrT + mrN + CEA_level + location"))
  # Model 2: Clinical + Radiologist mrEMVI
  f2 <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ mrEMVI + mrT + mrN + CEA_level + location"))
  # Model 3: Clinical + AI-mrEMVI
  f3 <- as.formula(paste0("Surv(", time_var, ",", status_var, ") ~ mrEMVI_AI + mrT + mrN + CEA_level + location"))
  
  fit1 <- try(suppressWarnings(coxph(f1, data = d, x = TRUE)), silent = TRUE)
  fit2 <- try(suppressWarnings(coxph(f2, data = d, x = TRUE)), silent = TRUE)
  fit3 <- try(suppressWarnings(coxph(f3, data = d, x = TRUE)), silent = TRUE)
  
  if (inherits(fit1, "try-error") || inherits(fit2, "try-error") || inherits(fit3, "try-error")) return(NULL)
  return(list(fit1 = fit1, fit2 = fit2, fit3 = fit3))
}

# 2.2 Function to extract statistics (Estimate, 95% CI, and P-value) for Delta C-index
get_stat <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(c(Estimate = NA, CI_low = NA, CI_high = NA, P_value = NA))
  
  est <- mean(x, na.rm = TRUE)
  ci  <- quantile(x, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  # Calculate two-sided empirical p-value from bootstrap distribution
  p   <- 2 * min(mean(x <= 0, na.rm = TRUE), mean(x >= 0, na.rm = TRUE))
  
  c(Estimate = est, CI_low = ci[1], CI_high = ci[2], P_value = p)
}

# ==============================================================================
# Part 3: Bootstrap C-index Evaluation Framework
# ==============================================================================

# 3.1 Bootstrap statistic function
boot_cindex_3 <- function(data, indices, time_var, status_var) {
  d <- data[indices, ]
  fits <- fit3models(d, time_var, status_var)
  if (is.null(fits)) return(c(NA, NA, NA))
  
  c1 <- try(concordance(fits$fit1)$concordance, silent = TRUE)
  c2 <- try(concordance(fits$fit2)$concordance, silent = TRUE)
  c3 <- try(concordance(fits$fit3)$concordance, silent = TRUE)
  
  if (inherits(c1, "try-error") || inherits(c2, "try-error") || inherits(c3, "try-error")) return(c(NA, NA, NA))
  return(c(c1, c2, c3))
}

# 3.2 Main engine to run the C-index bootstrap and comparisons
run_cindex <- function(dat_cc, time_var, status_var, R = 1000, seed = 123) {
  set.seed(seed)
  cat(sprintf("Running %d bootstrap iterations for %s C-index...\n", R, time_var))
  
  # Execute bootstrap
  b <- boot(dat_cc, statistic = function(data, idx) boot_cindex_3(data, idx, time_var, status_var), R = R)
  bt <- as.data.frame(b$t)
  colnames(bt) <- c("Clinical", "Clinical + mrEMVI", "Clinical + AI-mrEMVI")
  
  # Calculate Apparent C-index on the full dataset
  fits_full <- fit3models(dat_cc, time_var, status_var)
  app <- c(concordance(fits_full$fit1)$concordance,
           concordance(fits_full$fit2)$concordance,
           concordance(fits_full$fit3)$concordance)
  
  # Calculate Optimism-Corrected C-index
  boot_mean <- colMeans(bt, na.rm = TRUE)
  corr <- 2 * app - boot_mean
  
  # Calculate 95% CI
  ci_raw <- lapply(bt, function(x) quantile(x[is.finite(x)], c(0.025, 0.975), na.rm = TRUE))
  ci_corr <- lapply(1:3, function(i) 2 * app[i] - rev(ci_raw[[i]]))
  
  res_summary <- data.frame(
    Model = names(bt),
    Apparent_C = app,
    Corrected_C = corr,
    Corr_CI_low = sapply(ci_corr, `[`, 1),
    Corr_CI_high = sapply(ci_corr, `[`, 2)
  )
  
  # Calculate Delta C-index comparisons
  delta_df <- data.frame(
    d_mr_vs_clin = bt[[2]] - bt[[1]],
    d_ai_vs_clin = bt[[3]] - bt[[1]],
    d_ai_vs_mr   = bt[[3]] - bt[[2]]
  )
  
  s1 <- get_stat(delta_df$d_mr_vs_clin)
  s2 <- get_stat(delta_df$d_ai_vs_clin)
  s3 <- get_stat(delta_df$d_ai_vs_mr)
  
  delta_summary <- data.frame(
    Comparison = c("mrEMVI vs Clinical", "AI-mrEMVI vs Clinical", "AI-mrEMVI vs mrEMVI"),
    Delta_C = c(s1["Estimate"], s2["Estimate"], s3["Estimate"]),
    CI_low = c(s1["CI_low"], s2["CI_low"], s3["CI_low"]),
    CI_high = c(s1["CI_high"], s2["CI_high"], s3["CI_high"]),
    P_value = c(s1["P_value"], s2["P_value"], s3["P_value"])
  )
  
  return(list(summary = res_summary, delta = delta_summary, boot_mat = bt))
}

# ==============================================================================
# Part 4: Visualization Functions
# ==============================================================================

# Function to reshape bootstrap matrix to long format for ggplot
to_long <- function(bt_mat) {
  model_order <- c("Clinical", "Clinical + mrEMVI", "Clinical + AI-mrEMVI")
  bt_mat <- bt_mat[, model_order, drop = FALSE]
  data.frame(
    Model = rep(model_order, each = nrow(bt_mat)),
    Value = c(bt_mat[[1]], bt_mat[[2]], bt_mat[[3]])
  )
}

# Function to draw the standardized boxplot with jitter
plot_box_jitter <- function(df_long, title_txt, y_txt) {
  model_order <- c("Clinical", "Clinical + mrEMVI", "Clinical + AI-mrEMVI")
  df_long <- df_long %>% mutate(Model = factor(Model, levels = model_order))
  
  p <- ggplot(df_long, aes(x = Model, y = Value, color = Model)) +
    geom_boxplot(fill = NA, outlier.shape = NA, width = 0.6, alpha = 0.9, linewidth = 1) +
    geom_jitter(width = 0.15, alpha = 0.15, size = 0.8, color = "black") +
    coord_cartesian(ylim = c(0.55, 0.80)) + # Unified Y-axis to ensure visual consistency
    theme_minimal(base_size = 14) +
    labs(title = title_txt, y = y_txt, x = "Model Type") +
    scale_color_manual(
      values = c(
        "Clinical" = "#5A5A5A",             # Grey
        "Clinical + mrEMVI" = "#92C2A6",    # Green
        "Clinical + AI-mrEMVI" = "#3492B2"  # Blue
      ),
      breaks = model_order
    ) +
    theme(
      legend.position = "none",
      axis.line.x = element_line(color = "black", linewidth = 0.7),
      axis.line.y = element_line(color = "black", linewidth = 0.7),
      plot.title = element_text(face = "bold", hjust = 0.5)
    )
  
  return(p)
}

# ==============================================================================
# Part 5: Execute Analysis & Export
# ==============================================================================

# 5.1 Run analysis for Disease-Free Survival (DFS)
res_c_dfs <- run_cindex(dat_cc, "DFS_time", "DFS_status", R = 1000, seed = 123)

cat("\n===== DFS Corrected C-index =====\n")
print(res_c_dfs$summary %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

cat("\n===== DFS Delta C-index (Comparison) =====\n")
print(res_c_dfs$delta %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

# Generate and save DFS Plot
p_dfs <- plot_box_jitter(to_long(res_c_dfs$boot_mat), "Bootstrap C-index Distribution (DFS)", "C-index Value")
print(p_dfs)
ggsave("./plots/08_DFS_Cindex_Comparison.pdf", p_dfs, width = 7, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# 5.2 Run analysis for Overall Survival (OS)
# ------------------------------------------------------------------------------
res_c_os <- run_cindex(dat_cc, "OS_time", "OS_status", R = 1000, seed = 123)

cat("\n===== OS Corrected C-index =====\n")
print(res_c_os$summary %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

cat("\n===== OS Delta C-index (Comparison) =====\n")
print(res_c_os$delta %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

# Generate and save OS Plot
p_os <- plot_box_jitter(to_long(res_c_os$boot_mat), "Bootstrap C-index Distribution (OS)", "C-index Value")
print(p_os)
ggsave("./plots/08_OS_Cindex_Comparison.pdf", p_os, width = 7, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# 5.3 Export Summary Tables to CSV
# ------------------------------------------------------------------------------
write.csv(res_c_dfs$summary, "./results/08_DFS_Cindex_Summary.csv", row.names = FALSE)
write.csv(res_c_dfs$delta, "./results/08_DFS_Cindex_Delta.csv", row.names = FALSE)
write.csv(res_c_os$summary, "./results/08_OS_Cindex_Summary.csv", row.names = FALSE)
write.csv(res_c_os$delta, "./results/08_OS_Cindex_Delta.csv", row.names = FALSE)

cat("\n08_Incremental_Value_Analysis.R execution completed. Plots and tables saved.\n")