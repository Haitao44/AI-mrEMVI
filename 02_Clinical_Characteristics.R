# ==============================================================================
# Script Name: 02_Clinical_Characteristics.R
# Description: Generation of baseline clinical and pathological characteristics 
#              (Table 1) for the validation cohorts. 
#              Outputs frequencies and percentages without inter-group p-values.
# ==============================================================================

# 1. Load required libraries
library(tableone)
library(tidyverse)

# Clear environment
rm(list = ls())

# 2. Load the preprocessed validation datasets
# (Assuming these were generated and saved in Step 01_Data_Preprocessing.R)
# Note: Adjust the relative paths to match your actual GitHub repository structure
dat_cohort1 <- read.csv("./data/01_Processed_Training_Cohort.csv") # SYSU6 is Validation Cohort 1
dat_cohort2 <- read.csv("./data/01_Processed_External_Validation_Cohort.csv") # SXCH, GDPH, FDCC are Validation Cohort 2

# Add cohort labels to easily stratify the table
dat_cohort1$Cohort <- "Validation Cohort 1"
dat_cohort2$Cohort <- "Validation Cohort 2"

# Combine the validation cohorts for Table 1 generation
dat_table1 <- bind_rows(dat_cohort1, dat_cohort2)

# ==============================================================================
# 3. Variable Categorization and Formatting (Matching the Manuscript Table 1)
# ==============================================================================

dat_table1 <- dat_table1 %>%
  mutate(
    # Categorize Age into <60 and >=60 years
    Age_Group = ifelse(age < 60, "<60 years", "≥60 years"),
    
    # Format Sex
    Sex = str_to_title(sex), # Converts 'male' to 'Male'
    
    # Format CEA level (0 = Normal, 1 = Abnormal)
    CEA_Level = factor(CEA_level, levels = c(0, 1), labels = c("Normal", "Abnormal")),
    
    # Format Location
    Location = str_to_title(location), # Converts 'low' to 'Low', etc.
    
    # Format mrT stage
    mrT_Stage = case_when(
      mrT %in% c("1", "2", "T1-T2") ~ "T1-T2",
      mrT == "3" ~ "T3",
      mrT == "4" ~ "T4",
      TRUE ~ as.character(mrT)
    ),
    
    # Format mrN stage (Assuming mrN is 0, 1, 2)
    mrN_Stage = paste0("N", mrN),
    
    # Format mrEMVI status
    mrEMVI_Status = factor(mrEMVI, levels = c(0, 1), labels = c("Negative", "Positive")),
    
    # Format TRG (0, 1, 2, 3)
    TRG = as.character(TRG)
  )

# ==============================================================================
# 4. Generate Table 1 using the 'tableone' package
# ==============================================================================

# Define the variables to be included in the table
myVars <- c("Age_Group", "Sex", "CEA_Level", "Location", "cTNM", "mrT_Stage", "mrN_Stage", "mrEMVI_Status", "TRG")

# Specify that all these variables should be treated as categorical factors
catVars <- c("Age_Group", "Sex", "CEA_Level", "Location", "cTNM", "mrT_Stage", "mrN_Stage", "mrEMVI_Status", "TRG")

# Create Table 1 stratified by Cohort
table1_obj <- CreateTableOne(
  vars = myVars,
  factorVars = catVars,
  strata = "Cohort",    # Stratify by Cohort to get columns for Cohort 1 and Cohort 2
  data = dat_table1,
  addOverall = FALSE    # Set to TRUE if you want a 'Total' column
)

# Print the table with specific formatting options
# 'test = FALSE' ensures no p-values are calculated (as requested)
# 'smd = FALSE' ensures standardized mean differences are not shown
table1_printed <- print(
  table1_obj, 
  showAllLevels = TRUE, 
  test = FALSE,         # Do not perform inter-group statistical comparisons
  smd = FALSE,
  quote = FALSE,
  noSpaces = TRUE
)

# Display in console
print(table1_printed)

# ==============================================================================
# 5. Export Table 1
# ==============================================================================

# Ensure the results directory exists
if(!dir.exists("./results")) { dir.create("./results") }

# Export to CSV
write.csv(table1_printed, file = "./results/Table1_Baseline_Characteristics.csv", row.names = TRUE)

cat("02_Clinical_Characteristics.R execution completed. Table 1 saved to ./results/\n")