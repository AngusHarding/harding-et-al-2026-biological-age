#######################################

### female BioAge dataframe with Reference Population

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
library(car)       # powerTransform, yjPower (Yeo-Johnson transformation)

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

immune <- inner_join(mlr, hscrp, by = 'SEQN')

#rename column
immune <- immune %>%
  rename(hsCRP = LBXHSCRP)

#### 3. Metabolism ####

# create metabolism dataframe

# rename columns 
metabolism <- glycohemoglobin %>%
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
  select(all_of(c('SEQN', "LBXSKSI", "LBXSCLSI", 'LBXSOSSI')))

# rename
electrolyte <- electrolyte %>%
  rename(
    Serum_Potassium = LBXSKSI,
    Serum_Chloride = LBXSCLSI,
    Serum_Osmolality = LBXSOSSI
  )

### 7. red blood cell ###

# create rbc data frame
rbc <- wbc %>%
  select(all_of(c('SEQN', 'LBXMCVSI')))

rbc <- inner_join(rbc, folate, by = 'SEQN')

# rename
rbc <- rbc %>%
  rename(
    Mean_Cell_Volume = LBXMCVSI,
    RBC_Folate = RBC_folate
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

### 10. Create female Demographic Dataframe

# demographic 

# select females
female_demo <- demographic %>%
  filter(RIAGENDR == 2)

###
# Create female Dataframe
###

female <- inner_join(female_demo, mortality, by = 'SEQN')

female <- inner_join(female, cardio, by = 'SEQN')

female <- inner_join(female, electrolyte, by = 'SEQN')

female <- inner_join(female, immune, by = 'SEQN')

female <- inner_join(female, kidney, by = 'SEQN')

female <- inner_join(female, liver, by = 'SEQN')

female <- inner_join(female, metabolism, by = 'SEQN')

female <- inner_join(female, rbc, by = 'SEQN')

###
# trim biomarkers
###
# For each variable, trim values above 99.5th percentile
trim_vars <- c("Serum_Creatine",
               "Serum_Alkaline_Phosphatase",
               "RBC_Folate",
               "MLR"
               )

for (var in trim_vars) {
  threshold <- quantile(female[[var]], 0.995, na.rm = TRUE)
  female <- female[female[[var]] <= threshold, ]
}


threshold <- quantile(female[["Glycated_Hemoglobin"]], 0.99, na.rm = TRUE)
female <- female[female[["Glycated_Hemoglobin"]] <= threshold, ]


###
# transform Biomarkers
###

# hsCRP Log10
# glycated_hemoglobin Yeo-Johnson
# Albumin-Creatine Ratio Boxcox
# Mean Cell Volume Boxcox
# Serum Lactate Dehydrogenase Yeo Johnson


# log 10 transformations
female$hsCRP_transformed <- log10(female$hsCRP)

### BoxCox Transformations ###

# Alb_Cr (Box-Cox Transformation)
acr_model <- lm(Alb_Cr ~ 1, data = female)

# Ensure values are strictly positive for Box-Cox
if (any(female$Alb_Cr <= 0)) {
  stop("Box-Cox transformation requires all values to be strictly positive.")
}

# Run Box-Cox transformation
acr_bc <- boxcox(acr_model, plotit = FALSE)

# Extract the optimal lambda
acr_lambda <- acr_bc$x[which.max(acr_bc$y)]

# Apply the transformation manually
female$Alb_Cr_transformed <- 
  if (acr_lambda == 0) {
    log(female$Alb_Cr)
  } else {
    (female$Alb_Cr^acr_lambda - 1) / acr_lambda
  }

# Mean Cell Volume (Box-Cox Transformation)
mcv_model <- lm(Mean_Cell_Volume ~ 1, data = female)

# Ensure values are strictly positive for Box-Cox
if (any(female$Mean_Cell_Volume <= 0)) {
  stop("Box-Cox transformation requires all values to be strictly positive.")
}

# Run Box-Cox transformation
mcv_bc <- boxcox(mcv_model, plotit = FALSE)

# Extract the optimal lambda
mcv_lambda <- mcv_bc$x[which.max(mcv_bc$y)]

# Apply the transformation manually
female$Mean_Cell_Volume_transformed <- 
  if (mcv_lambda == 0) {
    log(female$Mean_Cell_Volume)
  } else {
    (female$Mean_Cell_Volume^mcv_lambda - 1) / mcv_lambda
  }

# Serum Lactate Dehydrogenase (Yeo-Johnson Transformation)
# Use powerTransform since LDH may have zero/negative values
ldh_lambda <- powerTransform(female$Serum_Lactate_Dehydrogenase)$lambda
female$Serum_Lactate_Dehydrogenase_transformed <- yjPower(female$Serum_Lactate_Dehydrogenase, ldh_lambda)

# YeoJohnson Transformation Glycated_Hemoglobin
gh_lambda <- powerTransform(female$Glycated_Hemoglobin)$lambda
female$Glycated_Hemoglobin_transformed <- yjPower(female$Glycated_Hemoglobin, gh_lambda)

###
# Standardize Columns
###

# min-max standardization
stand_vars <- c("Systolic",
                "Serum_Potassium",
                "Serum_Chloride",
                "Serum_Osmolality",
                "MLR",
                "hsCRP_transformed",
                "Serum_Creatine",
                "Alb_Cr_transformed",
                "Serum_Albumin",
                "Serum_Lactate_Dehydrogenase_transformed",
                "Serum_Alkaline_Phosphatase",
                "Glycated_Hemoglobin_transformed",
                "Mean_Cell_Volume_transformed",
                "RBC_Folate"
)

female_standardized <- min_max(female, stand_vars)

###
# quality control
###
df_qc(female_standardized)

### male normality assessment ###

# call normalization check function
female_normalization_results <- check_normalization(female_standardized, stand_vars)

# Access the results
female_variables_to_transform <- female_normalization_results$variables_to_transform
female_normality_test_df <- female_normalization_results$normality_test_df

# Print the results
print(female_variables_to_transform)
print(female_normality_test_df)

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
             "Serum_Chloride",
             "Serum_Osmolality",
             "MLR",
             "hsCRP_transformed",
             "Serum_Creatine",
             "Alb_Cr_transformed",
             "Serum_Albumin",
             "Serum_Lactate_Dehydrogenase_transformed",
             "Serum_Alkaline_Phosphatase",
             "Glycated_Hemoglobin_transformed",
             "Mean_Cell_Volume_transformed",
             "RBC_Folate")

female_final <- female_standardized %>% select(all_of(col_var))

###
# save data frame
###

write.csv(female_final,
          "insert_filepath_here",
          row.names = FALSE)

