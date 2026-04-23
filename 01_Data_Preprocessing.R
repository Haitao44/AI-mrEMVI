# ==============================================================================
# Script Name: 01_Data_Preprocessing.R
# Description: Data cleaning, variable standardization, cohort integration,
#              missing value handling, and factor formatting for multicenter 
#              clinical and AI-mrEMVI datasets.
#
# CORRECTION LOG:
#   [BUG FIX] mrT re-coding used two consecutive ifelse() statements that were
#             ambiguous and could produce unintended categories. Specifically,
#             the second ifelse() operated on already-transformed values from
#             the first step, creating overlapping/unreachable conditions.
#             Fixed using a single exhaustive case_when() block.
# ==============================================================================

# Load required libraries
library(openxlsx)
library(tidyverse)

# Define the relative path to the raw dataset
file_path <- "./data/Raw_Clinical_Data.xlsx"

# ==============================================================================
# Part 1: Individual Center Data Loading and Initial Cleaning
# ==============================================================================

# ------------------------------------------------------------------------------
# 1.1 SYSU6 Cohort (Training / Internal Validation)
# ------------------------------------------------------------------------------
dat_SYSU6 <- read.xlsx(xlsxFile = file_path, sheet = 2, skipEmptyRows = FALSE)

# Format Disease-Free Survival (DFS) in years
dat_SYSU6$time0    <- as.Date(as.numeric(dat_SYSU6$治疗前检查MR日期), origin = "1899-12-30")
dat_SYSU6$DFS_time <- as.Date(as.numeric(dat_SYSU6$DFS_time),         origin = "1899-12-30")
dat_SYSU6$DFS_time <- as.numeric(dat_SYSU6$DFS_time - dat_SYSU6$time0) / 365.25

# Format Overall Survival (OS) in years
dat_SYSU6$OS_status <- as.numeric(dat_SYSU6$`死亡（0：否，1:是，2：未知）（来源于系`)
dat_SYSU6$last_time <- as.Date(as.numeric(dat_SYSU6$last_time),                 origin = "1899-12-30")
dat_SYSU6$time2     <- as.Date(as.numeric(dat_SYSU6$`死亡时间（来源于系统）`), origin = "1899-12-30")
dat_SYSU6$time3     <- dat_SYSU6$last_time
dat_SYSU6$time3[dat_SYSU6$OS_status == 1] <- dat_SYSU6$time2[dat_SYSU6$OS_status == 1]
dat_SYSU6$OS_time   <- as.numeric(dat_SYSU6$time3 - dat_SYSU6$time0) / 365.25

dat_SYSU6$center <- "SYSU6"

# ------------------------------------------------------------------------------
# 1.2 SXCH Cohort (External Validation)
# ------------------------------------------------------------------------------
dat_SXCH <- read.xlsx(xlsxFile = file_path, sheet = 5, skipEmptyRows = FALSE)

# Format DFS and OS (Convert from months to years)
dat_SXCH$DFS_time  <- as.numeric(dat_SXCH$DFS_time) / 12
dat_SXCH$DFS_status <- as.numeric(dat_SXCH$DFS_status)
dat_SXCH$OS_time    <- as.numeric(dat_SXCH$OS_time) / 12
dat_SXCH$OS_status  <- as.numeric(dat_SXCH$OS_status)

# Extract imaging and clinical features
dat_SXCH$mrTD      <- as.numeric(dat_SXCH$`TD(0:无1:有)`)
dat_SXCH$mrEMVI    <- as.numeric(dat_SXCH$EMVI_gold)
dat_SXCH$mrEMVI1   <- as.numeric(dat_SXCH$EMVIhht)
dat_SXCH$mrEMVI_AI <- as.numeric(dat_SXCH$EMVI_AI6)
dat_SXCH$mrCRM     <- as.numeric(dat_SXCH$`CRM(0:阴性1:阳性)`)
dat_SXCH$mrN       <- as.numeric(dat_SXCH$`N分期(N1:1-3;.N2>3)`)

dat_SXCH$center <- "SXCH"

# ------------------------------------------------------------------------------
# 1.3 GDPH Cohort (External Validation)
# ------------------------------------------------------------------------------
dat_GDPH <- read.xlsx(xlsxFile = file_path, sheet = 8, skipEmptyRows = FALSE)

# Filter for patients receiving neoadjuvant chemoradiotherapy (nCRT)
dat_GDPH$nCRT <- dat_GDPH$`是否新辅助治疗（0否，1是）`
dat_GDPH <- filter(dat_GDPH, nCRT == 1)

# Format DFS in years
dat_GDPH$time0    <- as.Date(as.numeric(dat_GDPH$治疗前检查MR日期), origin = "1899-12-30")
dat_GDPH$DFS_time <- as.Date(as.numeric(dat_GDPH$DFS_time),         origin = "1899-12-30")
dat_GDPH$DFS_time <- as.numeric(dat_GDPH$DFS_time - dat_GDPH$time0) / 365.25

# Extract imaging and clinical features
dat_GDPH$mrTD      <- as.numeric(dat_GDPH$`TD(0:无1:有)`)
dat_GDPH$mrEMVI    <- dat_GDPH$EMVI_gold
dat_GDPH$mrEMVI1   <- dat_GDPH$EMVI_hht
dat_GDPH$mrEMVI_AI <- dat_GDPH$EMVI_AI
dat_GDPH$cTNM      <- as.numeric(dat_GDPH$临床分期)

# Extract and standardize MRI scanning parameters
dat_GDPH$SliceThickness       <- as.numeric(dat_GDPH$SliceThickness)
dat_GDPH$SpacingBetweenSlices <- as.numeric(dat_GDPH$SpacingBetweenSlices)
dat_GDPH$PixelSpacing         <- as.numeric(dat_GDPH$PixelSpacing)

# Standardize demographics
dat_GDPH$age <- as.numeric(dat_GDPH$年龄)
dat_GDPH$sex <- ifelse(dat_GDPH$性别 == '男', 'male', 'female')

dat_GDPH$center <- "GDPH"

# ------------------------------------------------------------------------------
# 1.4 FDCC Cohort (External Validation)
# ------------------------------------------------------------------------------
dat_FDCC <- read.xlsx(xlsxFile = "./data/FDCC_FollowUp.xlsx",
                      sheet = 1, skipEmptyRows = FALSE)

# Format DFS and OS
dat_FDCC$DFS_time   <- as.numeric(dat_FDCC$DFS_time)
dat_FDCC$DFS_status <- as.numeric(dat_FDCC$DFS_status)
dat_FDCC$OS_time    <- as.numeric(dat_FDCC$OS_time)
dat_FDCC$OS_status  <- as.numeric(dat_FDCC$OS_status)

# Extract imaging and clinical features
dat_FDCC$mrEMVI    <- as.numeric(dat_FDCC$EMVIgold)
dat_FDCC$mrEMVI1   <- as.numeric(dat_FDCC$EMVIhht)
dat_FDCC$mrEMVI_AI <- as.numeric(dat_FDCC$EMVI_AI3)
dat_FDCC$mrTD      <- as.numeric(dat_FDCC$`TD(0:无1:有)`)
dat_FDCC$mrCRM     <- as.numeric(dat_FDCC$`CRM(0:阴性1:阳性)`)
dat_FDCC$mrT       <- as.numeric(dat_FDCC$mrT)

dat_FDCC$center <- "FDCC"

# ==============================================================================
# Part 2: Cohort Integration and Variable Standardization
# ==============================================================================
dat <- bind_rows(dat_SXCH, dat_SYSU6, dat_FDCC, dat_GDPH)

# Convenience alias: EA = AI prediction
dat$EA <- dat$mrEMVI_AI

# Recode tumor location (Merge middle and high rectum into one group)
dat$location <- ifelse(dat$location %in% c("middle", "high"), "middlehigh", dat$location)

# Recode clinical TNM staging (Merge stages 1 and 2)
dat$cTNM <- ifelse(dat$cTNM %in% c("1", "2"), "2", dat$cTNM)

# [FIX] Recode mrT using a single exhaustive case_when() to avoid ambiguity.
# The previous two-step ifelse() approach was logically inconsistent because:
#   - Step 1 converted some raw values to "1-3"
#   - Step 2 tried to match "2" and "3" on already-transformed data
# This case_when() maps all anticipated raw values explicitly.
# NOTE: Verify the actual raw values present in your data and adjust accordingly.
dat$mrT <- case_when(
  dat$mrT %in% c("1", "2", "T1", "T2", "T1-T2", "T1T2") ~ "T1-T2",
  dat$mrT %in% c("3", "T3")                               ~ "T3",
  dat$mrT %in% c("4", "T4", "T4a", "T4b")                ~ "T4",
  TRUE                                                     ~ NA_character_
)

# Standardize MRI parameters into categorical groups for subgroup analysis
dat$STgroup  <- ifelse(dat$SliceThickness <= 3.0, "low", "high")
dat$SBSgroup <- ifelse(dat$SpacingBetweenSlices <= 4.0, "low", "high")
dat$PSgroup  <- case_when(
  dat$PixelSpacing >= 0.3 & dat$PixelSpacing < 0.4 ~ "1",
  dat$PixelSpacing >= 0.4 & dat$PixelSpacing < 0.5 ~ "2",
  dat$PixelSpacing >= 0.5 & dat$PixelSpacing < 0.6 ~ "3",
  dat$PixelSpacing >= 0.6                           ~ "4",
  TRUE                                              ~ NA_character_
)

# ==============================================================================
# Part 3: Missing Value Handling and Factorization
# ==============================================================================

# Output missing value statistics before processing
cat("Total missing values before processing:", sum(is.na(dat)), "\n")

# Remove rows with missing essential clinical or survival data
dat <- dat %>%
  drop_na(mrEMVI_AI, mrEMVI, DFS_time, DFS_status, OS_time, OS_status)

cat("Dataset dimensions after dropping essential NAs:", dim(dat)[1], "rows\n")

# Factorize categorical variables
categorical_vars <- c("sex", "location", "cTNM", "mrT", "mrN", "mrTD",
                      "mrCRM", "mrEMVI", "mrEMVI1", "mrEMVI_AI", "EA",
                      "STgroup", "SBSgroup", "PSgroup", "center")

dat <- dat %>%
  mutate(across(all_of(categorical_vars), as.factor))

# Explicitly define levels for key binary variables (0 = Negative, 1 = Positive)
dat$mrEMVI    <- factor(dat$mrEMVI,    levels = c(0, 1), labels = c("Negative", "Positive"))
dat$mrEMVI_AI <- factor(dat$mrEMVI_AI, levels = c(0, 1), labels = c("Negative", "Positive"))
dat$EA        <- factor(dat$EA,        levels = c(0, 1), labels = c("Negative", "Positive"))

# Print mrT distribution to verify re-coding is correct
cat("\nmrT distribution after re-coding:\n")
print(table(dat$mrT, useNA = "ifany"))

# ==============================================================================
# Part 4: Dataset Splitting and Export
# ==============================================================================

# Training / Internal Validation Cohort (SYSU6)
dat1 <- filter(dat, center == "SYSU6")

# External Validation Cohort (SXCH, GDPH, FDCC)
dat2 <- filter(dat, center %in% c("SXCH", "GDPH", "FDCC"))

cat(sprintf("\nCohort sizes — Training (SYSU6): %d | External validation: %d\n",
            nrow(dat1), nrow(dat2)))

# Save preprocessed datasets for downstream scripts
write.csv(dat,  "./data/01_Processed_Full_Dataset.csv",              row.names = FALSE)
write.csv(dat1, "./data/01_Processed_Training_Cohort.csv",           row.names = FALSE)
write.csv(dat2, "./data/01_Processed_External_Validation_Cohort.csv", row.names = FALSE)

cat("01_Data_Preprocessing.R execution completed successfully.\n")