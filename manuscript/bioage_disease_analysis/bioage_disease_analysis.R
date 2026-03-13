################################################################################

### Male and Female BioAge vs Disease

################################################################################

# Dependency: reads male_bioage.csv and female_bioage.csv produced by
# bioage_analysis.R — run that script first.

# Produces:
#   male_female_age_advance_df.csv  — Cox HRs for age and BioAge advance, both sexes
#   male_bioage_disease.csv         — ORs for 14 diseases vs BioAge advance (male)
#   female_bioage_disease.csv       — ORs for 14 diseases vs BioAge advance (female)
#   Figure 5 panels                 — male and female forest plots
#   Figure panels                   — male and female BioAge advance survival curves

################################################################################
### 1. Libraries
################################################################################

library(tidyverse)    # dplyr, ggplot2, and more
library(survival)     # Cox models, survival objects
library(forestplot)   # forest plots

################################################################################
### 2. Import Key Functions
################################################################################

# Core functions: standardization, min-max, summary_stats etc.
source("insert_filepath_here")

################################################################################
### 3. Import Data
################################################################################

male_bioage   <- read.csv("insert_filepath_here")
female_bioage <- read.csv("insert_filepath_here")

disease  <- read.csv("insert_filepath_here")
kidney   <- read.csv("insert_filepath_here")
diabetes <- read.csv("insert_filepath_here")

################################################################################
### 4. Build Analysis Data Frames
################################################################################

# Helper to merge bioage with disease data and rename MCQ columns
build_disease_df <- function(bioage_df) {
  bioage_df %>%
    inner_join(disease,  by = "SEQN") %>%
    inner_join(kidney,   by = "SEQN") %>%
    inner_join(diabetes, by = "SEQN") %>%
    rename(
      blood_transfusion       = MCQ092,
      arthritis               = MCQ160A,
      cogestive_heart_failure = MCQ160B,
      coronary_heart_disease  = MCQ160C,
      angina                  = MCQ160D,
      heart_attack            = MCQ160E,
      stroke                  = MCQ160F,
      emphysema               = MCQ160G,
      thyroid_problem         = MCQ160M,
      chronic_bronchitis      = MCQ160K,
      liver_condition         = MCQ160L,
      cancer                  = MCQ220
    )
}

male   <- build_disease_df(male_bioage)
female <- build_disease_df(female_bioage)

################################################################################
### 5. BioAge Advance vs Disease: Logistic Regression + Forest Plots
### Produces: male/female_bioage_disease.csv, male/female_forest_plot.tiff
################################################################################

variables <- c("arthritis", "blood_transfusion", "cogestive_heart_failure",
               "coronary_heart_disease", "angina", "heart_attack", "stroke",
               "emphysema", "thyroid_problem", "chronic_bronchitis",
               "liver_condition", "cancer", "kidney_fail", "diabetes")

#### Male ####

# Create male data frame for storing results
male_bioage_correlation <- data.frame(
  Variable = character(),
  Odds_Ratio = numeric(),
  Lower_95 = numeric(),
  Higher_95 = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

# Loop to perform regression and extract model values
for (var in variables) {
  # Fit logistic regression model
  model <- glm(get(var) ~ age + phenoage_advance,
               family = binomial,
               data = male)
  
  # Extract coefficients and standard error
  coef_summary <- summary(model)$coefficients
  estimate <- coef_summary[2, 1]  # Coefficient for phenoage_advance
  std_error <- coef_summary[2, 2]  # Standard error for the coefficient
  pval <- coef_summary[2, 4]  # p-value
  
  # Calculate odds ratio and confidence intervals
  odds_ratio <- exp(estimate)
  lower_95 <- exp(estimate - 1.96 * std_error)
  higher_95 <- exp(estimate + 1.96 * std_error)
  
  # Create a temporary data frame to store the result
  temp_df <- data.frame(
    Variable = var,
    Odds_Ratio = odds_ratio,
    Lower_95 = lower_95,
    Higher_95 = higher_95,
    p_value = pval
  )
  
  # Append the result to the main data frame
  male_bioage_correlation <- rbind(male_bioage_correlation, temp_df)
}

# Display the final results
print(male_bioage_correlation)

# save
write.csv(male_bioage_correlation,
          "insert_filepath_here",
          row.names = FALSE)

# Load the forestplot package
library(forestplot)

# Prepare data for the forest plot
# Convert the data frame into a matrix for the plot
plot_data <- male_bioage_correlation
plot_data$Label <- paste(plot_data$Variable, "\n(p =", signif(plot_data$p_value, 2), ")")  # Add p-values to labels

# Update variable names and add significance markers
plot_data$Variable <- ifelse(
  plot_data$p_value < 0.001, paste0(plot_data$Variable, " ***"),
  ifelse(
    plot_data$p_value < 0.01, paste0(plot_data$Variable, " **"),
    ifelse(
      plot_data$p_value < 0.05, paste0(plot_data$Variable, " *"),
      plot_data$Variable
    )
  )
)

# Replace underscores and hyphens for better readability
plot_data$Variable <- gsub("_", " ", plot_data$Variable)

# Add reference line for OR = 1
reference_line <- 1

# Save forest plot as TIFF
tiff("insert_filepath_here", 
     width = 180,     # Width in millimeters
     height = 120,    # Height in millimeters
     units = "mm",    # Specify units
     res = 600,       # Resolution in DPI
     compression = "lzw")  # Use LZW compression

# Generate the forest plot
forestplot(
  labeltext = plot_data$Variable,         # Updated labels
  mean = plot_data$Odds_Ratio,         # Odds ratios
  lower = plot_data$Lower_95,          # Lower 95% CI
  upper = plot_data$Higher_95,         # Upper 95% CI
  zero = reference_line,               # Reference line
  xlab = "Odds Ratio (95% CI)",        # X-axis label
  boxsize = 0.2,                       # Size of the boxes
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.2),           # Adjust y-axis label font size
    ticks = gpar(cex = 1.0),           # Adjust x-axis tick font size
    xlab = gpar(cex = 1.2)             # Adjust x-axis label font size
  ),
  align = "r",                         # Right-justify y-axis labels
  line.margin = 0.1,                   # Tighten row spacing
  col = fpColors(box = "black", line = "black", zero = "gray50"), # Colors
  ci.vertices = TRUE                   # Add CI lines
)

dev.off()  # Close the graphics device

#### Female ####

# Create female data frame for storing results
female_bioage_correlation <- data.frame(
  Variable = character(),
  Odds_Ratio = numeric(),
  Lower_95 = numeric(),
  Higher_95 = numeric(),
  p_value = numeric(),
  stringsAsFactors = FALSE
)

# Loop to perform regression and extract model values
for (var in variables) {
  # Fit logistic regression model
  model <- glm(get(var) ~ age + phenoage_advance,
               family = binomial,
               data = female)
  
  # Extract coefficients and standard error
  coef_summary <- summary(model)$coefficients
  estimate <- coef_summary[2, 1]  # Coefficient for phenoage_advance
  std_error <- coef_summary[2, 2]  # Standard error for the coefficient
  pval <- coef_summary[2, 4]  # p-value
  
  # Calculate odds ratio and confidence intervals
  odds_ratio <- exp(estimate)
  lower_95 <- exp(estimate - 1.96 * std_error)
  higher_95 <- exp(estimate + 1.96 * std_error)
  
  # Create a temporary data frame to store the result
  temp_df <- data.frame(
    Variable = var,
    Odds_Ratio = odds_ratio,
    Lower_95 = lower_95,
    Higher_95 = higher_95,
    p_value = pval
  )
  
  # Append the result to the main data frame
  female_bioage_correlation <- rbind(female_bioage_correlation, temp_df)
}

# view
print(female_bioage_correlation)

# save
write.csv(female_bioage_correlation,
          "insert_filepath_here",
          row.names = FALSE)

# Prepare data for the forest plot
# Convert the data frame into a matrix for the plot
plot_data <- female_bioage_correlation
plot_data$Label <- paste(plot_data$Variable, "\n(p =", signif(plot_data$p_value, 2), ")")  # Add p-values to labels

# Update variable names and add significance markers
plot_data$Variable <- ifelse(
  plot_data$p_value < 0.001, paste0(plot_data$Variable, " ***"),
  ifelse(
    plot_data$p_value < 0.01, paste0(plot_data$Variable, " **"),
    ifelse(
      plot_data$p_value < 0.05, paste0(plot_data$Variable, " *"),
      plot_data$Variable
    )
  )
)

# Replace underscores and hyphens for better readability
plot_data$Variable <- gsub("_", " ", plot_data$Variable)

# Add reference line for OR = 1
reference_line <- 1

# Save forest plot as TIFF
tiff("insert_filepath_here", 
     width = 180,     # Width in millimeters
     height = 120,    # Height in millimeters
     units = "mm",    # Specify units
     res = 600,       # Resolution in DPI
     compression = "lzw")  # Use LZW compression

# Generate the forest plot
forestplot(
  labeltext = plot_data$Variable,         # Updated labels
  mean = plot_data$Odds_Ratio,         # Odds ratios
  lower = plot_data$Lower_95,          # Lower 95% CI
  upper = plot_data$Higher_95,         # Upper 95% CI
  zero = reference_line,               # Reference line
  xlab = "Odds Ratio (95% CI)",        # X-axis label
  boxsize = 0.2,                       # Size of the boxes
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.2),           # Adjust y-axis label font size
    ticks = gpar(cex = 1.0),           # Adjust x-axis tick font size
    xlab = gpar(cex = 1.2)             # Adjust x-axis label font size
  ),
  align = "r",                         # Right-justify y-axis labels
  line.margin = 0.1,                   # Tighten row spacing
  col = fpColors(box = "black", line = "black", zero = "gray50"), # Colors
  ci.vertices = TRUE                   # Add CI lines
)

dev.off()  # Close the graphics device
