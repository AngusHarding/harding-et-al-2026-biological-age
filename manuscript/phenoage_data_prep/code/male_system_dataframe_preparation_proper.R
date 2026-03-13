#######################################

### Male BioAge dataframe with Reference Population

#######################################

######### 1. Data Import, QC, Merge  ##################

# 1. Import Libraries
# 2. Import Functions
# 3. Import Data
# 4. QC Data
# 5. Create age and mortality data frames

###################################################################

###
# 1. Import Libraries
###

library(tidyverse) # Includes dplyr, ggplot2, and more
library(MASS)      # boxcox transformation

###
# 2. Import Key Functions
###

# core functions
source("insert_filepath_here")

###
# 3. Import data
###

demographic <- read_csv("insert_filepath_here")

mortality <- read.csv("insert_filepath_here")

biochemistry <- read.csv("insert_filepath_here")

cardio <- read.csv("insert_filepath_here")

bodycomp <- read.csv("insert_filepath_here")

glycohemoglobin <- read.csv("insert_filepath_here")

wbc <- read.csv("insert_filepath_here")

hscrp <- read.csv("insert_filepath_here")

urine <- read.csv("insert_filepath_here")

folate <- read.csv("insert_filepath_here")

###
# 4. Create system dataframes
###

#### 1. Cardiovascular System ####

#cardiovascular dataframe
cardio <- cardio %>%
  select(all_of(c('SEQN', 'systolic')))

cardio <- cardio %>%
  rename(Systolic = systolic)

#### 2. Immune ####

# create immune dataframe
mlr <- wbc %>%
  select(all_of(c('SEQN', 'MLR')))

globulin <- biochemistry %>%
  select(all_of(c('SEQN', 'LBXSGB')))

immune <- inner_join(mlr, globulin, by = 'SEQN')

immune <- inner_join(immune, hscrp, by = 'SEQN')

#rename column
immune <- immune %>%
  rename(hsCRP = LBXHSCRP,
         Serum_Globulin = LBXSGB)

#### 3. Metabolism ####

# create metabolism dataframe
metabolism <- bodycomp %>%
  select(all_of(c('SEQN', 'WHR')))

metabolism <- inner_join(metabolism, glycohemoglobin, by = 'SEQN')

# rename columns 
metabolism <- metabolism %>%
  rename(
    Glycated_Hemoglobin = LBXGH
  )

### 5. Kidney Function ####

urine <- urine %>%
  select(all_of(c('SEQN', "Alb_Cr")))

# create data frame
kidney <- biochemistry %>%
  select(all_of(c('SEQN', 'LBXSCR')))

kidney <- inner_join(kidney, urine, by = 'SEQN')

kidney <- kidney %>% 
  rename(Serum_Creatine = LBXSCR)

### 6. Electrolytes ###

# create data frame
electrolyte <- biochemistry %>%
  select(all_of(c('SEQN', "LBXSKSI", "LBXSCLSI", 'LBXSOSSI', 'LBXSC3SI')))

# rename
electrolyte <- electrolyte %>%
  rename(
    Serum_Potassium = LBXSKSI,
    Serum_Chloride = LBXSCLSI,
    Serum_Osmolality = LBXSOSSI,
    Serum_Bicarbonate = LBXSC3SI,
  )

### 7. red blood cell ###

# create rbc data frame
rbc <- wbc %>%
  select(all_of(c('SEQN', 'LBXRBCSI', 'LBXRDW', 'LBXMCVSI')))

rbc <- inner_join(rbc, folate, by = 'SEQN')

# rename
rbc <- rbc %>%
  rename(
    Red_Cell_Count = LBXRBCSI,
    Red_Cell_Width = LBXRDW,
    RBC_Folate = RBC_folate,
    Mean_Cell_Volume = LBXMCVSI,
  )

### 8. Liver  ####

# create data frame
liver <- biochemistry %>%
  select(all_of(c('SEQN', 'LBXSAL', 'LBXSLDSI', 'LBXSAPSI')))

# rename
liver <- liver %>%
  rename(
    Serum_Albumin = LBXSAL,
    Serum_Lactate_Dehydrogenase = LBXSLDSI,
    Serum_Alkaline_Phosphatase = LBXSAPSI 
  )

### 9. Platelet ###

# create dataframe
platelet <- wbc %>%
  select(all_of(c('SEQN', "PCT"))) %>%
  rename(
    Plateletcrit = PCT
  )

### 10. Create Male Demographic Dataframe

# demographic 

# select males
male_demo <- demographic %>%
  filter(RIAGENDR == 1)

###
# Create Male Dataframe
###

male <- inner_join(male_demo, mortality, by = 'SEQN')

male <- inner_join(male, cardio, by = 'SEQN')

male <- inner_join(male, electrolyte, by = 'SEQN')

male <- inner_join(male, immune, by = 'SEQN')

male <- inner_join(male, kidney, by = 'SEQN')

male <- inner_join(male, liver, by = 'SEQN')

male <- inner_join(male, metabolism, by = 'SEQN')

male <- inner_join(male, platelet, by = 'SEQN')

male <- inner_join(male, rbc, by = 'SEQN')

###
# trim biomarkers
###
# For each variable, trim values above 99.5th percentile
trim_vars <- c("Serum_Creatine", "Serum_Lactate_Dehydrogenase", 
               "Red_Cell_Width", "RBC_Folate", "MLR")

for (var in trim_vars) {
  threshold <- quantile(male[[var]], 0.995, na.rm = TRUE)
  male <- male[male[[var]] <= threshold, ]
}

###
# transform Biomarkers
###

# hsCRP Log10
# WHR Log10
# glycated_hemoglobin Boxcox
# Albumin-Creatine Ratio Boxcox
# plateletcrit   Square Root


# log 10 transformations
male$hsCRP_transformed <- log10(male$hsCRP)

male$WHR_transformed <- log10(male$WHR)

# square root transformation
male$Plateletcrit_transformed <- sqrt(male$Plateletcrit)

### BoxCox Transformations ###

#Glycated_Hemoglobin 

# Mean Cell Volume (Box-Cox Transformation)
gh_model <- lm(Glycated_Hemoglobin ~ 1, data = male)

# Ensure values are strictly positive for Box-Cox
if (any(male$Glycated_Hemoglobin <= 0)) {
  stop("Box-Cox transformation requires all values to be strictly positive.")
}

# Run Box-Cox transformation
gh_bc <- boxcox(gh_model, plotit = FALSE)

# Extract the optimal lambda
gh_lambda <- gh_bc$x[which.max(gh_bc$y)]

# Apply the transformation manually
male$Glycated_Hemoglobin_transformed <- 
  if (gh_lambda == 0) {
    log(male$Glycated_Hemoglobin)
  } else {
    (male$Glycated_Hemoglobin^gh_lambda - 1) / gh_lambda
  }

#Albumin-Creatine Ratio 

# Create a model to use with boxcox
ac_model <- lm(Alb_Cr ~ 1, data = male)

# Ensure values are strictly positive for Box-Cox
if (any(male$Alb_Cr <= 0)) {
  stop("Box-Cox transformation requires all values to be strictly positive.")
}

# Run Box-Cox transformation
ac_bc <- boxcox(ac_model, plotit = FALSE)

# Extract the optimal lambda
ac_lambda <- ac_bc$x[which.max(ac_bc$y)]

# Apply the transformation manually
male$Alb_Cr_transformed <- 
  if (ac_lambda == 0) {
    log(male$Alb_Cr)
  } else {
    (male$Alb_Cr^ac_lambda - 1) / ac_lambda
  }

###
# Standardize Columns
###

# min-max standardization
stand_vars <- c("Systolic",
                "Serum_Potassium",
                "Serum_Chloride",
                "Serum_Osmolality",
                "MLR",
                "Serum_Globulin",
                "hsCRP",
                "Serum_Creatine",
                "Alb_Cr",
                "Serum_Albumin",
                "Serum_Lactate_Dehydrogenase",
                "WHR",
                "Glycated_Hemoglobin",
                "Plateletcrit",
                "Red_Cell_Count",
                "Red_Cell_Width",
                "RBC_Folate",
                "hsCRP_transformed",
                "WHR_transformed",
                "Plateletcrit_transformed",
                "Glycated_Hemoglobin_transformed",
                "Alb_Cr_transformed"
                )

male_standardized <- min_max(male, stand_vars)

# quality control
df_qc(male_standardized)

### male normality assessment ###

# call normalization check function
male_normalization_results <- check_normalization(male_standardized, stand_vars)

# Access the results
male_variables_to_transform <- male_normalization_results$variables_to_transform
male_normality_test_df <- male_normalization_results$normality_test_df

# Print the results
print(male_variables_to_transform)
print(male_normality_test_df)

###
# extract key columns
###
col_var <- c("SEQN",
             "RIAGENDR",
             "RIDAGEYR",
             "mortstat",
             "permth_int",
             "Systolic",
             "Serum_Potassium",
             "Serum_Osmolality",
             "Serum_Bicarbonate",
             "MLR",
             "Serum_Globulin",
             "hsCRP_transformed",
             "Serum_Creatine",
             "Alb_Cr_transformed",
             "Serum_Albumin",
             "Serum_Lactate_Dehydrogenase",
             "WHR_transformed",
             "Glycated_Hemoglobin_transformed",
             "Plateletcrit_transformed",
             "Red_Cell_Count",
             "Red_Cell_Width",
             "RBC_Folate")

male_final <- male_standardized %>% select(all_of(col_var))

###
# save data frame
###

write.csv(male_final,
          "insert_filepath_here",
          row.names = FALSE)

