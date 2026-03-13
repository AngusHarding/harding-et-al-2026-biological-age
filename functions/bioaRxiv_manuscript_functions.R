################################################################################

##########     Core Functions     ###############################

# Data Frame Quality Control Function
# Min-Max Standardization Function
# Transformation Assessment Function
# model_validate_across_sets
# PhenoAge 

################################################################################

#####
# Data Frame Quality Control Function
# Purpose: Checks a data frame for duplicates, NaN (Not a Number) values, and zero values.
# Outputs: Prints detailed results of each quality check.
#####

df_qc <- function(dataframe) {
  # Identify duplicated rows based on the 'SEQN' column, assumed to be a unique identifier
  duplicated_rows <- dataframe %>%
    filter(duplicated(SEQN))
  
  # Summarize the count of NaN values in each column of the data frame
  nan_values <- dataframe %>%
    summarise_all(~ sum(is.nan(.)))
  
  # Summarize the count of zero values in each column of the data frame (ignoring NA values)
  zero_values <- dataframe %>%
    summarise_all(~ sum(. == 0, na.rm = TRUE))
  
  # Display results for duplicated rows
  if(nrow(duplicated_rows) > 0) {
    print("Duplicated rows detected based on SEQN column:")
    print(duplicated_rows)
  } else {
    print("No duplicated rows found based on SEQN column.")
  }
  
  # Display results for NaN values in columns
  if(sum(nan_values) > 0) {
    print("NaN values detected in the following columns:")
    print(nan_values)
  } else {
    print("No NaN values found in the dataframe.")
  }
  
  # Display results for zero values in columns
  if(sum(zero_values) > 0) {
    print("Zero values detected in the following columns:")
    print(zero_values)
  } else {
    print("No zero values found in the dataframe.")
  }
}

#####
# Min-Max Standardization Function
# Purpose: Standardizes specified columns in a data frame to a [0, 1] range.
# Inputs: 
#   - dataframe: A data frame containing columns to be standardized.
#   - variables: A character vector listing the column names to be standardized.
# Output: Returns the modified data frame with selected columns standardized.
#####

min_max <- function(dataframe, variables) {
  # Loop through each specified column name in 'variables' vector
  for (column_name in variables) {
    # Apply min-max standardization to the column
    dataframe[[column_name]] <- (dataframe[[column_name]] - min(dataframe[[column_name]], na.rm = TRUE)) /
      (max(dataframe[[column_name]], na.rm = TRUE) - min(dataframe[[column_name]], na.rm = TRUE))
  }
  return(dataframe)  # Return the modified dataframe with standardized columns
}

#####
# Transformation Assessment Function
# Purpose: Evaluates skewness and kurtosis for specified variables in a data frame to identify those needing transformation.
# Outputs: Returns a list containing:
#   - A vector of variable names requiring transformation.
#   - A data frame with skewness, kurtosis, and transformation suggestions for each variable.
# Requires: 'moments' and 'dplyr' libraries.
#####

# Load required libraries
library(moments)
library(dplyr)

check_normalization <- function(dataframe, variable_vector) {
  
  # Initialize list to store final outputs
  normalization_output <- list()
  
  # Initialize vector to store names of variables needing transformation
  variables_to_transform <- c()
  
  # Initialize data frame to store skewness, kurtosis, and transformation recommendations
  normality_test_df <- data.frame(
    Variable = character(),
    Skewness = numeric(),
    Kurtosis = numeric(),
    Excess_Kurtosis = numeric(),
    Normality_Measure = numeric(),
    Transformation = character(),
    stringsAsFactors = FALSE
  )
  
  # Loop through each variable in the provided vector
  for (var in variable_vector) {
    
    # Calculate skewness for the variable
    skew <- skewness(dataframe[[var]], na.rm = TRUE)
    
    # Calculate kurtosis manually to handle extreme outliers (returns Inf instead of NaN)
    n <- length(dataframe[[var]])
    mean_val <- mean(dataframe[[var]], na.rm = TRUE)
    sd_val <- sd(dataframe[[var]], na.rm = TRUE)
    fourth_moment <- mean((dataframe[[var]] - mean_val)^4, na.rm = TRUE)
    kurt <- fourth_moment / (sd_val^4)        # regular kurtosis
    excess_kurt <- kurt - 3                    # excess kurtosis
    
    # Print variable, skewness, and kurtosis information to the console for review
    cat(paste0("\nVariable: ", var, "\n"))
    cat("Skewness: ", skew, "\n")
    cat("Kurtosis: ", kurt, "\n")
    cat("Excess Kurtosis: ", excess_kurt, "\n")
    
    # Calculate combined measure of normality using skewness and excess kurtosis
    combined_measure <- abs(skew) + abs(excess_kurt)
    
    # Determine if transformation is recommended based on skewness and excess kurtosis thresholds
    if (abs(skew) > 1 || abs(excess_kurt) > 3 || combined_measure > 2) {
      suggestion <- 'Yes'
      cat("Suggestion: Consider transformation.\n")
      variables_to_transform <- c(variables_to_transform, var)
    } else {
      suggestion <- 'No'
      cat("Suggestion: Transformation not necessary.\n")
    }
    
    # Add results to the summary data frame
    normality_test_df <- normality_test_df %>% add_row(
      Variable = var,
      Skewness = skew,
      Kurtosis = kurt,
      Excess_Kurtosis = excess_kurt,
      Normality_Measure = combined_measure,
      Transformation = suggestion
    )
  }
  
  # Compile list of variables needing transformation and full normality assessment data frame
  normalization_output$variables_to_transform <- variables_to_transform
  normalization_output$normality_test_df <- normality_test_df
  
  # Return final output
  return(normalization_output)
}

#####
# Multiple Model Comparison on a Single Data Set
# Purpose: Fits multiple logistic regression models on the same data set using different predictor combinations and evaluates them 
#          with various performance metrics.
# Outputs: Returns a data frame containing AIC, BIC, AUC-ROC, AUC-PR, F1 Score, MCC, LogLoss, Brier Score, McFadden's R-squared,
#          and Nagelkerke's R-squared for each model.
# Requires: 'caret', 'pROC', 'PRROC', and 'fmsb' libraries.
# Note: For the 'fmsb' library, you may need to install it via the Packages pane if `install.packages('fmsb')` does not work.
#####

library(caret)
library(pROC)
library(PRROC)
library(fmsb)  # Required for Nagelkerke's R-squared. Install via the Packages pane if standard installation fails.

model_comparison <- function(dataframe, formulas, dependent_variable) {
  
  # Initialize data frame to store performance metrics for each model
  results_df <- data.frame(Model = character(),
                           AIC = numeric(),
                           BIC = numeric(),
                           AUC_ROC = numeric(),
                           AUC_PR = numeric(),
                           F1_Score = numeric(),
                           MCC = numeric(),
                           LogLoss = numeric(),
                           Brier_Score = numeric(),
                           McFadden_R2 = numeric(),
                           Nagelkerke_R2 = numeric(),
                           stringsAsFactors = FALSE)
  
  # Loop through each model formula
  for (i in seq_along(formulas)) {
    
    # Extract current formula and model name
    formula <- formulas[[i]]
    Model <- deparse(formula[3])  # Capture predictor names from formula
    
    # Fit logistic regression model
    model <- glm(formula, data = dataframe, family = 'binomial')
    
    # Calculate predicted probabilities and classifications
    preds_prob <- predict(model, newdata = dataframe, type = "response")
    preds_prob <- pmax(pmin(preds_prob, 1 - 1e-15), 1e-15)  # Bound probabilities to avoid log(0) in LogLoss
    preds_class <- ifelse(preds_prob > 0.5, 1, 0)
    
    actuals <- dataframe[[dependent_variable]]
    
    # AUC-ROC calculation
    roc_obj <- pROC::roc(response = actuals, predictor = preds_prob)
    auc_roc <- pROC::auc(roc_obj)
    
    # AUC-PR calculation
    pr <- pr.curve(scores.class0 = preds_prob, weights.class0 = actuals == 1, curve = TRUE)
    auc_pr <- pr$auc.integral
    
    # Confusion Matrix and F1 Score calculation
    confusion_mtx <- confusionMatrix(as.factor(preds_class), as.factor(actuals))
    f1_score <- confusion_mtx$byClass['F1']
    
    # MCC (Matthews Correlation Coefficient) calculation
    TP <- as.numeric(confusion_mtx$table[2,2])
    TN <- as.numeric(confusion_mtx$table[1,1])
    FP <- as.numeric(confusion_mtx$table[1,2])
    FN <- as.numeric(confusion_mtx$table[2,1])
    mcc_numerator <- (TP * TN - FP * FN)
    mcc_denominator <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    mcc <- if(mcc_denominator == 0) 0 else mcc_numerator / mcc_denominator
    
    # LogLoss calculation
    log_loss <- -mean(actuals * log(preds_prob) + (1 - actuals) * log(1 - preds_prob), na.rm = TRUE)
    
    # Brier Score calculation
    N <- length(actuals)
    brier_score <- sum((preds_prob - actuals)^2) / N
    
    # McFadden's R-squared calculation
    logLik_full <- logLik(model)
    null_model <- glm(as.formula(paste(dependent_variable, "~ 1")), data = dataframe, family = "binomial")
    logLik_null <- logLik(null_model)
    r_squared_mcfadden <- 1 - as.numeric(logLik_full) / as.numeric(logLik_null)
    
    # Nagelkerke's R-squared calculation using fmsb library
    nagelkerke_r2 <- NagelkerkeR2(model)$R2
    
    # Append results to results_df for each model
    results_df <- rbind(results_df, data.frame(Model = i,
                                               AIC = AIC(model),
                                               BIC = BIC(model),
                                               AUC_ROC = as.numeric(auc_roc),
                                               AUC_PR = as.numeric(auc_pr),
                                               F1_Score = as.numeric(f1_score),
                                               MCC = as.numeric(mcc),
                                               LogLoss = as.numeric(log_loss),
                                               Brier_Score = brier_score,
                                               McFadden_R2 = r_squared_mcfadden,
                                               Nagelkerke_R2 = nagelkerke_r2,
                                               stringsAsFactors = FALSE))
  }
  
  # Return data frame with performance metrics for each model
  return(results_df)
}

#####
# model_validate_across_sets
# 
# Validates a pre-fitted model across multiple datasets (e.g., train/test split)
# without re-estimation. Generates predictions from the trained model's coefficients
# applied to each dataset via predict(model, newdata, type = "response"), then
# computes discrimination (AUC-ROC, AUC-PR), explained variance (McFadden R²,
# Nagelkerke R²), calibration (Brier Score, LogLoss), and classification accuracy
# (F1, MCC) metrics.
#
# Args:
#   trained_model:      A fitted model object (e.g., glm) with a predict method.
#   dataframe_vector:   A named list of data frames (e.g., list(Train = df_train, Test = df_test)).
#   dependent_variable: Character string naming the binary outcome column (coded 0/1).
#
# Returns:
#   A data frame with metrics as rows and datasets as columns.
#
# Dependencies: pROC, PRROC, MLmetrics, caret
#####
model_validate_across_sets <- function(trained_model, dataframe_vector, dependent_variable) {
  
  metrics <- c("AUC_ROC", "AUC_PR", "McFadden_R2", "Nagelkerke_R2", 
               "Brier_Score", "LogLoss", "F1_Score", "MCC")
  
  result_df <- data.frame(matrix(ncol = length(dataframe_vector), nrow = length(metrics)))
  names(result_df) <- names(dataframe_vector)
  rownames(result_df) <- metrics
  
  eps <- 1e-15
  
  for (i in seq_along(dataframe_vector)) {
    df <- dataframe_vector[[i]]
    actuals <- df[[dependent_variable]]
    
    # Generate predictions from trained model — no re-fitting
    preds_prob <- predict(trained_model, newdata = df, type = "response")
    
    # Clamp to prevent log(0) in likelihood calculations
    preds_prob <- pmin(pmax(preds_prob, eps), 1 - eps)
    
    preds_class <- factor(ifelse(preds_prob > 0.5, 1, 0), levels = c("0", "1"))
    actuals_fac <- factor(actuals, levels = c("0", "1"))
    
    # --- Discrimination ---
    roc_obj <- pROC::roc(response = actuals, predictor = preds_prob, quiet = TRUE)
    result_df['AUC_ROC', i] <- as.numeric(pROC::auc(roc_obj))
    
    pr <- PRROC::pr.curve(scores.class0 = preds_prob[actuals == 1], 
                          scores.class1 = preds_prob[actuals == 0], curve = FALSE)
    result_df['AUC_PR', i] <- pr$auc.integral
    
    # --- Explained Variance (applied to this dataset, not re-fitted) ---
    ll_model <- sum(actuals * log(preds_prob) + (1 - actuals) * log(1 - preds_prob))
    
    null_prob <- mean(actuals)
    null_prob <- min(max(null_prob, eps), 1 - eps)
    ll_null <- sum(actuals * log(null_prob) + (1 - actuals) * log(1 - null_prob))
    
    n <- length(actuals)
    result_df['McFadden_R2', i] <- 1 - (ll_model / ll_null)
    
    r2_cs <- 1 - exp((2/n) * (ll_null - ll_model))
    result_df['Nagelkerke_R2', i] <- r2_cs / (1 - exp((2/n) * ll_null))
    
    # --- Calibration & Error ---
    result_df['Brier_Score', i] <- mean((preds_prob - actuals)^2)
    result_df['LogLoss', i] <- -ll_model / n
    
    # --- Classification Accuracy ---
    cm <- caret::confusionMatrix(preds_class, actuals_fac)
    result_df['F1_Score', i] <- cm$byClass['F1']
    
    TP <- as.numeric(cm$table["1", "1"])
    TN <- as.numeric(cm$table["0", "0"])
    FP <- as.numeric(cm$table["1", "0"])
    FN <- as.numeric(cm$table["0", "1"])
    
    mcc_num <- (TP * TN - FP * FN)
    mcc_den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
    
    if (mcc_den == 0) {
      warning(paste0("MCC denominator is zero for dataset '", names(dataframe_vector)[i],
                     "' — model may be predicting a single class. Setting MCC = 0."))
      result_df['MCC', i] <- 0
    } else {
      result_df['MCC', i] <- mcc_num / mcc_den
    }
  }
  
  return(result_df)
}

####
# PhenoAge Functions
####

#' Projecting Phenotypic Age algorithm onto new data.
#'
#' @title phenoage_calc
#' @description Project Phenotypic Age algorithm onto new data.
#' @param data A projection dataset.
#' @param biomarkers A character vector indicating the names of the biomarkers included in the Phenotypic Age algorithm.
#' @param fit An S3 object for model fit. If the value is NULL, then the parameters to use for training Phenotypic Age are calculated.
#' @param orig TRUE to compute the origianl Phenotypic Age.
#' @return An object of class "phenoage". This object is a list with two elements (data and fit). The dataset can be drawn by typing 'data'. The model can be drawn by typing 'fit'.
#' @examples
#' #Train using the NHANES III
#' train = phenoage_calc(NHANES3,
#'                       biomarkers = c("albumin_gL","lymph","mcv","glucose_mmol",
#'                       "rdw","creat_umol","lncrp","alp","wbc"))
#'
#' #Project into the NHANES IV
#' phenoage = phenoage_calc(NHANES4,
#'                          biomarkers = c("albumin_gL","lymph","mcv","glucose_mmol",
#'                          "rdw","creat_umol","lncrp","alp","wbc"),
#'                          fit = train$fit)
#'
#' #Extract phenoage dataset
#' data = phenoage$data
#'
#'
#' @export
#' @import flexsurv

# install libraries
library(flexsurv)

#builds a formula
surv_form = function(x){
  
  return(as.formula(paste0("Surv(time,status)~", x)))
  
}

# calculate phenoage function
phenoage_calc = function (data, biomarkers) {
  
  dat = data
  
  bm = c(biomarkers, "age")
  bm_dat = t(select(dat, bm))
  
  bm_name = paste(bm, collapse = "+")
  rm(biomarkers)
  
  #calculate  modified Levine's method
  gom = flexsurvreg(surv_form(bm_name), data = dat, dist = "gompertz")
  coef = as.data.frame(gom$coefficients)
  colnames(coef) = "coef"
  rm(gom)
  
  n1 = bm_dat
  for (r in 1:nrow(n1)) {
    
    x = rownames(n1)[r]
    n1[r,] = (bm_dat[x,] * coef[x, "coef"])
    
  }
  
  rm(r); rm(x)
  xb = apply(n1, 2, sum) + coef[2,]
  
  m_n = -(exp(120 * coef[1,]) - 1)
  m_d = coef[1,]
  m = 1 - exp((m_n * exp(xb)) / m_d)
  # Adjusting m for all elements where m equals 1 to avoid Inf output
  m <- ifelse(m == 1, 0.9999999, m)
  
  gom_age = flexsurvreg(surv_form("age"), data = dat, dist="gompertz")
  coef_age = as.data.frame(gom_age$coefficients)
  colnames(coef_age) = "coef"
  rm(gom_age)
  
  BA_d = coef_age[3,]
  BA_n = -coef_age[1,]
  BA_i = (-log(exp(coef_age[1,] * 120) - 1) -coef_age[2,]) / coef_age[3,]
  
  dat$phenoage = ((log(BA_n * (log(1 - m))) / BA_d) + BA_i); nobs = sum(!is.na(dat$phenoage))
  dat$phenoage_advance = dat$phenoage - dat$age
  dat$m_n = m_n
  dat$m_d = m_d
  dat$m = m
  dat$BA_d = BA_d
  dat$BA_n = BA_n
  dat$BA_i = BA_i
  
  phenoage_df = dat
  return(phenoage_df)
  
}


