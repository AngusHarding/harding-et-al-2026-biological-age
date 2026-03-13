################################################################################

### Male and Female BioAge Calculation and Assessment

################################################################################

# Produces:
#   Figure 3 panels  — subsystem risk score plots (cardio through platelet)
#   GAM diagnostics  — gam_diagnostics_table.csv (supplementary table)
#   Risk score coefs — risk_score_coefficients.csv
#   Validation CSVs  — male/female age/phenoage train-test validation
#   Cox HRs          — male/female_bioage_cox_df.csv
#   BioAge CSVs      — male_bioage.csv, female_bioage.csv (used downstream)
#   Figure panels    — age_vs_phenoage, mortality vs BioAge, survival vs log10(BioAge)
#   Figure panels    — male/female BioAge advance survival curves
#   BioAge advance   — GLM + model comparison + Cox CSVs

################################################################################
### 1. Libraries
################################################################################

library(tidyverse)    # dplyr, ggplot2, and more
library(caret)        # confusionMatrix, F1, MCC (used via model_validate_across_sets)
library(pROC)         # AUC-ROC (used via model_validate_across_sets)
library(PRROC)        # AUC-PR (used via model_validate_across_sets)
library(moments)      # skewness, kurtosis (used via check_normalization)
library(mgcv)         # GAMs
library(survival)     # Cox models, survival objects
library(survminer)    # ggsurvplot

################################################################################
### 2. Import Key Functions
################################################################################

# Core functions: standardization, min-max, summary_stats etc.
source("insert_filepath_here")


# ggplot template for consistent styling
# Note: aes_string() is deprecated in ggplot2 v3.4+ but still functional.
# Retained to minimise changes to working code.
ggplot_template <- function(data, x, y, color_var, fill_var, y_label, x_label = "Chronological Age (years)") {
  ggplot(data, aes_string(x = x, y = y, color = color_var)) +
    geom_ribbon(aes_string(ymin = "lower", ymax = "upper", fill = fill_var), alpha = 0.2) +
    geom_line(size = 1.2) +
    scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
    scale_fill_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
    labs(x = x_label, y = y_label) +
    theme_classic(base_size = 14) +
    theme(
      axis.title.x = element_text(size = 22),
      axis.title.y = element_text(size = 22),
      axis.text.x = element_text(size = 18),
      axis.text.y = element_text(size = 18),
      legend.position = "none",
      axis.line = element_line(color = "black", size = 0.75),
      panel.grid = element_blank()
    ) +
    scale_y_continuous(
      breaks = seq(0, max(data$upper), by = 0.1),
      labels = scales::label_number(accuracy = 0.1),
      expand = expansion(mult = 0.05)
    ) +
    scale_x_continuous(
      breaks = seq(min(data[[x]]), max(data[[x]]), by = 10),
      expand = expansion(mult = 0.05)
    )
}

################################################################################
### 3. Import Data
################################################################################

male   <- read.csv("insert_filepath_here")
female <- read.csv("insert_filepath_here")

# Rename for compatibility with PhenoAge function
male <- male %>%
  rename(age = RIDAGEYR, status = mortstat, time = permth_int)

female <- female %>%
  rename(age = RIDAGEYR, status = mortstat, time = permth_int)

################################################################################
### 4. QC — Normality Assessment
################################################################################

male_vars <- c("Systolic",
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

male_normalization_results <- check_normalization(male, male_vars)
male_normality_test_df <- male_normalization_results$normality_test_df
print(male_normality_test_df)

female_vars <- c("Systolic",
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

female_normalization_results <- check_normalization(female, female_vars)
female_normality_test_df <- female_normalization_results$normality_test_df
print(female_normality_test_df)

################################################################################
### 5. Subsystem GAM/GLM Models and Risk Scores
### Produces: Figure 3 panels
################################################################################

####
# 5.1 Cardiovascular (GLM — single predictor, parametric)
####

male_cardio_model   <- glm(status ~ Systolic, family = binomial, data = male)
female_cardio_model <- glm(status ~ Systolic, family = binomial, data = female)

male$cardio_risk   <- predict(male_cardio_model,   type = "response")
female$cardio_risk <- predict(female_cardio_model, type = "response")

male_cardio_risk <- male %>%
  group_by(age) %>%
  summarise(mean_cardio_risk = mean(cardio_risk, na.rm = TRUE),
            sd_cardio_risk   = sd(cardio_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_cardio_risk <- female %>%
  group_by(age) %>%
  summarise(mean_cardio_risk = mean(cardio_risk, na.rm = TRUE),
            sd_cardio_risk   = sd(cardio_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

cardio_risk <- rbind(male_cardio_risk, female_cardio_risk)

cardio_plot <- ggplot(cardio_risk, aes(x = age, y = mean_cardio_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_cardio_risk - sd_cardio_risk,
                  ymax = mean_cardio_risk + sd_cardio_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Cardio Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(cardio_risk$age), max(cardio_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(cardio_plot)
ggsave("insert_filepath_here",
       cardio_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.2 Immune (GAM)
####

male_immune_model   <- gam(status ~ s(MLR) + s(hsCRP_transformed) + s(Serum_Globulin),
                           family = binomial, data = male)
female_immune_model <- gam(status ~ s(MLR) + s(hsCRP_transformed),
                           family = binomial, data = female)

male$immune_risk   <- predict(male_immune_model,   type = "response")
female$immune_risk <- predict(female_immune_model, type = "response")

male_immune_risk <- male %>%
  group_by(age) %>%
  summarise(mean_immune_risk = mean(immune_risk, na.rm = TRUE),
            sd_immune_risk   = sd(immune_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_immune_risk <- female %>%
  group_by(age) %>%
  summarise(mean_immune_risk = mean(immune_risk, na.rm = TRUE),
            sd_immune_risk   = sd(immune_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

immune_risk <- rbind(male_immune_risk, female_immune_risk)

immune_plot <- ggplot(immune_risk, aes(x = age, y = mean_immune_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_immune_risk - sd_immune_risk,
                  ymax = mean_immune_risk + sd_immune_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Immune Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(immune_risk$age), max(immune_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(immune_plot)
ggsave("insert_filepath_here",
       immune_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.3 Metabolism (GAM male; GLM female — single predictor, parametric)
####

male_metabolic_model   <- gam(status ~ s(Glycated_Hemoglobin_transformed) + s(WHR_transformed),
                              family = binomial, data = male)
female_metabolic_model <- glm(status ~ Glycated_Hemoglobin_transformed,
                              family = binomial, data = female)

male$metabolic_risk   <- predict(male_metabolic_model,   type = "response")
female$metabolic_risk <- predict(female_metabolic_model, type = "response")

male_metabolic_risk <- male %>%
  group_by(age) %>%
  summarise(mean_metabolic_risk = mean(metabolic_risk, na.rm = TRUE),
            sd_metabolic_risk   = sd(metabolic_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_metabolic_risk <- female %>%
  group_by(age) %>%
  summarise(mean_metabolic_risk = mean(metabolic_risk, na.rm = TRUE),
            sd_metabolic_risk   = sd(metabolic_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

metabolic_risk <- rbind(male_metabolic_risk, female_metabolic_risk)

metabolic_plot <- ggplot(metabolic_risk, aes(x = age, y = mean_metabolic_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_metabolic_risk - sd_metabolic_risk,
                  ymax = mean_metabolic_risk + sd_metabolic_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Metabolic Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(metabolic_risk$age), max(metabolic_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(metabolic_plot)
ggsave("insert_filepath_here",
       metabolic_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.4 Kidney (GAM)
####

male_kidney_model   <- gam(status ~ s(Serum_Creatine) + s(Alb_Cr_transformed),
                           family = binomial, data = male)
female_kidney_model <- gam(status ~ s(Serum_Creatine) + s(Alb_Cr_transformed),
                           family = binomial, data = female)

male$kidney_risk   <- predict(male_kidney_model,   type = "response")
female$kidney_risk <- predict(female_kidney_model, type = "response")

male_kidney_risk <- male %>%
  group_by(age) %>%
  summarise(mean_kidney_risk = mean(kidney_risk, na.rm = TRUE),
            sd_kidney_risk   = sd(kidney_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_kidney_risk <- female %>%
  group_by(age) %>%
  summarise(mean_kidney_risk = mean(kidney_risk, na.rm = TRUE),
            sd_kidney_risk   = sd(kidney_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

kidney_risk <- rbind(male_kidney_risk, female_kidney_risk)

kidney_plot <- ggplot(kidney_risk, aes(x = age, y = mean_kidney_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_kidney_risk - sd_kidney_risk,
                  ymax = mean_kidney_risk + sd_kidney_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Kidney Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(kidney_risk$age), max(kidney_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(kidney_plot)
ggsave("insert_filepath_here",
       kidney_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.5 Electrolytes (GAM)
# Note: male uses Serum_Bicarbonate; female uses Serum_Chloride — not interchangeable
####

male_electrolyte_model   <- gam(status ~ s(Serum_Potassium) + s(Serum_Bicarbonate) + s(Serum_Osmolality),
                                family = binomial, data = male)
female_electrolyte_model <- gam(status ~ s(Serum_Potassium) + s(Serum_Chloride) + s(Serum_Osmolality),
                                family = binomial, data = female)

male$electrolyte_risk   <- predict(male_electrolyte_model,   type = "response")
female$electrolyte_risk <- predict(female_electrolyte_model, type = "response")

male_electrolyte_risk <- male %>%
  group_by(age) %>%
  summarise(mean_electrolyte_risk = mean(electrolyte_risk, na.rm = TRUE),
            sd_electrolyte_risk   = sd(electrolyte_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_electrolyte_risk <- female %>%
  group_by(age) %>%
  summarise(mean_electrolyte_risk = mean(electrolyte_risk, na.rm = TRUE),
            sd_electrolyte_risk   = sd(electrolyte_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

electrolyte_risk <- rbind(male_electrolyte_risk, female_electrolyte_risk)

electrolyte_plot <- ggplot(electrolyte_risk, aes(x = age, y = mean_electrolyte_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_electrolyte_risk - sd_electrolyte_risk,
                  ymax = mean_electrolyte_risk + sd_electrolyte_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Electrolyte Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(electrolyte_risk$age), max(electrolyte_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(electrolyte_plot)
ggsave("insert_filepath_here",
       electrolyte_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.6 Red Blood Cell (GAM)
####

male_rbc_model   <- gam(status ~ s(RBC_Folate) + s(Red_Cell_Count) + s(Red_Cell_Width),
                        family = binomial, data = male)
female_rbc_model <- gam(status ~ s(RBC_Folate) + s(Mean_Cell_Volume_transformed),
                        family = binomial, data = female)

male$rbc_risk   <- predict(male_rbc_model,   type = "response")
female$rbc_risk <- predict(female_rbc_model, type = "response")

male_rbc_risk <- male %>%
  group_by(age) %>%
  summarise(mean_rbc_risk = mean(rbc_risk, na.rm = TRUE),
            sd_rbc_risk   = sd(rbc_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_rbc_risk <- female %>%
  group_by(age) %>%
  summarise(mean_rbc_risk = mean(rbc_risk, na.rm = TRUE),
            sd_rbc_risk   = sd(rbc_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

rbc_risk <- rbind(male_rbc_risk, female_rbc_risk)

rbc_plot <- ggplot(rbc_risk, aes(x = age, y = mean_rbc_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_rbc_risk - sd_rbc_risk,
                  ymax = mean_rbc_risk + sd_rbc_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Red Blood Cell Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(rbc_risk$age), max(rbc_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(rbc_plot)
ggsave("insert_filepath_here",
       rbc_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.7 Liver (GAM)
# Male: s(Serum_Albumin, k=20) — k increased after diagnostics showed underfitting
# Female: Serum_Alkaline_Phosphatase as parametric linear term (edf = 1.00, genuinely linear)
####

male_liver_model <- gam(status ~ s(Serum_Albumin, k = 20) + s(Serum_Lactate_Dehydrogenase),
                        family = binomial, data = male)
female_liver_model <- gam(status ~ s(Serum_Albumin, k = 20) + Serum_Alkaline_Phosphatase +
                            s(Serum_Lactate_Dehydrogenase_transformed),
                          family = binomial, data = female)

male$liver_risk   <- predict(male_liver_model,   type = "response")
female$liver_risk <- predict(female_liver_model, type = "response")

male_liver_risk <- male %>%
  group_by(age) %>%
  summarise(mean_liver_risk = mean(liver_risk, na.rm = TRUE),
            sd_liver_risk   = sd(liver_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_liver_risk <- female %>%
  group_by(age) %>%
  summarise(mean_liver_risk = mean(liver_risk, na.rm = TRUE),
            sd_liver_risk   = sd(liver_risk, na.rm = TRUE),
            sex = "Female", .groups = "drop")

liver_risk <- rbind(male_liver_risk, female_liver_risk)

liver_plot <- ggplot(liver_risk, aes(x = age, y = mean_liver_risk, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_liver_risk - sd_liver_risk,
                  ymax = mean_liver_risk + sd_liver_risk), alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Liver Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(liver_risk$age), max(liver_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(liver_plot)
ggsave("insert_filepath_here",
       liver_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

####
# 5.8 Platelet (GLM — male only; no female platelet subsystem)
####

platelet_model     <- glm(status ~ Plateletcrit_transformed, family = binomial, data = male)
male$platelet_risk <- predict(platelet_model, type = "response")

male_platelet_risk <- male %>%
  group_by(age) %>%
  summarise(mean_platelet_risk = mean(platelet_risk, na.rm = TRUE),
            sd_platelet_risk   = sd(platelet_risk, na.rm = TRUE),
            sex = "Male", .groups = "drop")

platelet_plot <- ggplot(male_platelet_risk, aes(x = age)) +
  geom_line(aes(y = mean_platelet_risk), color = "#0072B2", size = 1) +
  geom_ribbon(aes(ymin = mean_platelet_risk - sd_platelet_risk,
                  ymax = mean_platelet_risk + sd_platelet_risk),
              fill = "#0072B2", alpha = 0.2) +
  labs(x = "Chronological Age (years)", y = "Platelet Risk Score") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(male_platelet_risk$age), max(male_platelet_risk$age), by = 10),
                     expand = expansion(mult = 0.05))

print(platelet_plot)
ggsave("insert_filepath_here",
       platelet_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

################################################################################
### 6. GAM Diagnostics
################################################################################

# All 11 GAM models (excludes GLMs: cardio, female metabolic, platelet)
gam_models <- list(
  male_immune        = male_immune_model,
  female_immune      = female_immune_model,
  male_metabolic     = male_metabolic_model,
  male_kidney        = male_kidney_model,
  female_kidney      = female_kidney_model,
  male_electrolyte   = male_electrolyte_model,
  female_electrolyte = female_electrolyte_model,
  male_rbc           = male_rbc_model,
  female_rbc         = female_rbc_model,
  male_liver         = male_liver_model,
  female_liver       = female_liver_model
)

# Interactive diagnostic output (gam.check)
for (name in names(gam_models)) {
  cat("\n\n========================================\n")
  cat("GAM Diagnostics:", name, "\n")
  cat("========================================\n")
  gam.check(gam_models[[name]])
}

####
# GAM Diagnostics Table Export (k.check)
# Produces: gam_diagnostics_table.csv
####

diag_list <- lapply(names(gam_models), function(name) {
  mod  <- gam_models[[name]]
  kc   <- k.check(mod)
  if (is.null(kc)) return(NULL)
  parts     <- strsplit(name, "_", fixed = TRUE)[[1]]
  sex       <- tools::toTitleCase(parts[1])
  subsystem <- tools::toTitleCase(paste(parts[-1], collapse = " "))
  data.frame(
    Sex       = sex,
    Subsystem = subsystem,
    Term      = rownames(kc),
    k_prime   = kc[, "k'"],
    edf       = round(kc[, "edf"], 2),
    k_index   = round(kc[, "k-index"], 2),
    p_value   = signif(kc[, "p-value"], 3),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
})

gam_diagnostics <- do.call(rbind, diag_list)

# Flag k adjustment
gam_diagnostics$Note <- ""
gam_diagnostics$Note[grepl("Serum_Albumin", gam_diagnostics$Term)] <- "k increased to 20"

# Add female liver linear term as a separate row
female_liver_linear <- data.frame(
  Sex = "Female", Subsystem = "Liver",
  Term = "Serum_Alkaline_Phosphatase",
  k_prime = NA, edf = 1, k_index = NA, p_value = NA,
  Note = "Linear term (no smooth)",
  stringsAsFactors = FALSE
)

gam_diagnostics <- rbind(gam_diagnostics, female_liver_linear)
gam_diagnostics <- gam_diagnostics[order(gam_diagnostics$Subsystem,
                                         gam_diagnostics$Sex,
                                         gam_diagnostics$Term), ]

write.csv(gam_diagnostics,
          "insert_filepath_here",
          row.names = FALSE)

cat("\nGAM diagnostics exported to gam_diagnostics_table.csv\n")
cat("Rows:", nrow(gam_diagnostics), "| Smooth terms + 1 linear term\n")

################################################################################
### 7. Risk Score Regression (vs Mortality and Age)
### Produces: risk_score_coefficients.csv
################################################################################

# Logistic regression: risk scores vs mortality
male_risk_logistic <- glm(status ~ cardio_risk + electrolyte_risk + immune_risk +
                            kidney_risk + liver_risk + metabolic_risk + rbc_risk + platelet_risk,
                          family = binomial, data = male)
print(summary(male_risk_logistic))

female_risk_logistic <- glm(status ~ cardio_risk + electrolyte_risk + immune_risk +
                              kidney_risk + liver_risk + metabolic_risk + rbc_risk,
                            family = binomial, data = female)
print(summary(female_risk_logistic))

# Linear regression: risk scores vs age
male_risk_age <- lm(age ~ cardio_risk + electrolyte_risk + immune_risk +
                      kidney_risk + liver_risk + metabolic_risk + rbc_risk + platelet_risk,
                    data = male)
print(summary(male_risk_age))

female_risk_age <- lm(age ~ cardio_risk + electrolyte_risk + immune_risk +
                        kidney_risk + liver_risk + metabolic_risk + rbc_risk,
                      data = female)
print(summary(female_risk_age))

# Extract coefficients into a single table
extract_coefs <- function(model, sex, outcome) {
  ct <- coef(summary(model))
  data.frame(
    Sex      = sex,
    Outcome  = outcome,
    Term     = rownames(ct),
    Estimate = round(ct[, "Estimate"], 4),
    P_value  = signif(ct[, ncol(ct)], 3),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}

risk_coefs <- rbind(
  extract_coefs(male_risk_logistic,  "Male",   "Mortality (logistic)"),
  extract_coefs(female_risk_logistic, "Female", "Mortality (logistic)"),
  extract_coefs(male_risk_age,        "Male",   "Age (linear)"),
  extract_coefs(female_risk_age,      "Female", "Age (linear)")
)

risk_coefs <- risk_coefs[risk_coefs$Term != "(Intercept)", ]
risk_coefs$Term <- gsub("_risk", "", risk_coefs$Term)
risk_coefs$Term <- tools::toTitleCase(risk_coefs$Term)

write.csv(risk_coefs,
          "insert_filepath_here",
          row.names = FALSE)

cat("\nExported to risk_score_coefficients.csv\n")
cat("Rows:", nrow(risk_coefs), "\n")

################################################################################
### 8. PhenoAge Calculation
################################################################################

male_variables <- c("cardio_risk", "immune_risk", "electrolyte_risk", "kidney_risk",
                    "liver_risk", "metabolic_risk", "rbc_risk", "platelet_risk")

phenoage_male <- phenoage_calc(male, male_variables)

female_variables <- c("cardio_risk", "immune_risk", "electrolyte_risk", "kidney_risk",
                      "liver_risk", "metabolic_risk", "rbc_risk")

phenoage_female <- phenoage_calc(female, female_variables)

################################################################################
### 9. Train/Test Validation
### Models fitted on training set only; validated on both train and test.
### This is out-of-sample validation of the PhenoAge composite —
### subsystem GAMs remain fitted on the full dataset (see section 5).
### Produces: male/female age/phenoage train-test validation CSVs
################################################################################

set.seed(123)

male_trainIndex <- as.vector(createDataPartition(phenoage_male$status, p = 0.7, list = FALSE))
male_train      <- phenoage_male[male_trainIndex, ]
male_test       <- phenoage_male[-male_trainIndex, ]
cat("male train size: ", nrow(male_train), "\n")
cat("male test size: ",  nrow(male_test),  "\n")

female_trainIndex <- as.vector(createDataPartition(phenoage_female$status, p = 0.7, list = FALSE))
female_train      <- phenoage_female[female_trainIndex, ]
female_test       <- phenoage_female[-female_trainIndex, ]
cat("female train size: ", nrow(female_train), "\n")
cat("female test size: ",  nrow(female_test),  "\n")

## Male validation ##
male_age_model      <- glm(status ~ age,      family = binomial, data = male_train)
male_phenoage_model <- glm(status ~ phenoage, family = binomial, data = male_train)

male_datasets <- list(Train = male_train, Test = male_test)

male_age_validation      <- model_validate_across_sets(male_age_model,      male_datasets, "status")
male_phenoage_validation <- model_validate_across_sets(male_phenoage_model, male_datasets, "status")

cat("\n=== Male: Age Model ===\n");      print(male_age_validation)
cat("\n=== Male: PhenoAge Model ===\n"); print(male_phenoage_validation)

write.csv(male_age_validation,
          "insert_filepath_here")
write.csv(male_phenoage_validation,
          "insert_filepath_here")

## Female validation ##
female_age_model      <- glm(status ~ age,      family = binomial, data = female_train)
female_phenoage_model <- glm(status ~ phenoage, family = binomial, data = female_train)

female_datasets <- list(Train = female_train, Test = female_test)

female_age_validation      <- model_validate_across_sets(female_age_model,      female_datasets, "status")
female_phenoage_validation <- model_validate_across_sets(female_phenoage_model, female_datasets, "status")

cat("\n=== Female: Age Model ===\n");      print(female_age_validation)
cat("\n=== Female: PhenoAge Model ===\n"); print(female_phenoage_validation)

write.csv(female_age_validation,
          "insert_filepath_here")
write.csv(female_phenoage_validation,
          "insert_filepath_here")

################################################################################
### 10. Cox Regression: Age + PhenoAge (full dataset)
### Produces: male/female_bioage_cox_df.csv
################################################################################

extract_cox_df <- function(model) {
  s <- summary(model)
  df <- data.frame(s$conf.int)
  df$p_value <- data.frame(s$coefficients)[, 5]
  df %>%
    select(-`exp..coef.`) %>%
    rownames_to_column(var = "Variable") %>%
    rename(hazard_ratio = exp.coef., lower_95 = lower..95, upper_95 = upper..95)
}

male_bioage_cox_model   <- coxph(Surv(time, status) ~ age + phenoage, data = phenoage_male)
female_bioage_cox_model <- coxph(Surv(time, status) ~ age + phenoage, data = phenoage_female)

male_bioage_cox_df   <- extract_cox_df(male_bioage_cox_model)
female_bioage_cox_df <- extract_cox_df(female_bioage_cox_model)

print(male_bioage_cox_df)
print(female_bioage_cox_df)

write.csv(male_bioage_cox_df,
          "insert_filepath_here",
          row.names = FALSE)
write.csv(female_bioage_cox_df,
          "insert_filepath_here",
          row.names = FALSE)

################################################################################
### 11. BioAge vs Chronological Age Comparison
### Produces: age_vs_phenoage_plot.tiff, mortality_plot.tiff
###           male_bioage.csv, female_bioage.csv
################################################################################

# Note: min_max_normalize defined here. May duplicate a function in
# thesis_function_library.R — verify before removing.
min_max_normalize <- function(x) {
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

# Create small data frames for downstream plots and BioAge advance analysis
male_phenoage_small <- phenoage_male %>%
  select(all_of(c("age", "status", "time", "phenoage", "phenoage_advance"))) %>%
  mutate(sex = factor("Male", levels = c("Male", "Female")),
         BioAge = min_max_normalize(phenoage))

female_phenoage_small <- phenoage_female %>%
  select(all_of(c("age", "status", "time", "phenoage", "phenoage_advance"))) %>%
  mutate(sex = factor("Female", levels = c("Male", "Female")),
         BioAge = min_max_normalize(phenoage))

# Age-grouped BioAge summaries
male_age_BioAge <- male_phenoage_small %>%
  group_by(age) %>%
  summarise(mean_BioAge = mean(BioAge, na.rm = TRUE),
            sd_BioAge   = sd(BioAge, na.rm = TRUE),
            sex = "Male", .groups = "drop")

female_age_BioAge <- female_phenoage_small %>%
  group_by(age) %>%
  summarise(mean_BioAge = mean(BioAge, na.rm = TRUE),
            sd_BioAge   = sd(BioAge, na.rm = TRUE),
            sex = "Female", .groups = "drop")

age_phenoage_df <- rbind(male_age_BioAge, female_age_BioAge)

age_vs_phenoage_plot <- ggplot(age_phenoage_df, aes(x = age, y = mean_BioAge, color = sex, fill = sex)) +
  geom_line(size = 1) +
  geom_ribbon(aes(ymin = mean_BioAge - sd_BioAge, ymax = mean_BioAge + sd_BioAge),
              alpha = 0.2, linetype = 0) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Biological Age (standardized)") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_x_continuous(breaks = seq(min(age_phenoage_df$age), max(age_phenoage_df$age), by = 10),
                     expand = expansion(mult = 0.05))

print(age_vs_phenoage_plot)
ggsave("insert_filepath_here",
       age_vs_phenoage_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

# Mortality probability vs BioAge
male_female_bioage_df <- rbind(male_phenoage_small, female_phenoage_small)

mort_logit_model <- glm(status ~ BioAge * sex, family = binomial, data = male_female_bioage_df)

age_range <- seq(min(male_female_bioage_df$BioAge), max(male_female_bioage_df$BioAge), by = 0.1)

pred_male   <- predict(mort_logit_model, newdata = data.frame(BioAge = age_range, sex = "Male"),
                       type = "response", se.fit = TRUE)
pred_female <- predict(mort_logit_model, newdata = data.frame(BioAge = age_range, sex = "Female"),
                       type = "response", se.fit = TRUE)

mort_plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper     = c(pred_male$fit  + 1.96 * pred_male$se.fit,
                pred_female$fit + 1.96 * pred_female$se.fit),
  lower     = c(pred_male$fit  - 1.96 * pred_male$se.fit,
                pred_female$fit - 1.96 * pred_female$se.fit),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

mortality_plot <- ggplot(mort_plot_data, aes(x = age_range, y = pred_prob, color = sex)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sex), alpha = 0.2) +
  geom_line(size = 1.2) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Biological Age (standardized)", y = "Probability of Death") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_y_continuous(breaks = seq(0, max(mort_plot_data$upper), by = 0.1),
                     labels = scales::label_number(accuracy = 0.1),
                     expand = expansion(mult = 0.05)) +
  scale_x_continuous(breaks = seq(min(mort_plot_data$age_range), max(mort_plot_data$age_range), by = 0.1),
                     expand = expansion(mult = 0.05))

print(mortality_plot)
ggsave("insert_filepath_here",
       mortality_plot, width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

# Save BioAge data frames (used by downstream scripts: lifestyle analyses, Figure 6, 7, 8)
male_bioage <- phenoage_male %>%
  select(-(c("m_n", "m_d", "m", "BA_d", "BA_n", "BA_i")))

write.csv(male_bioage,
          "insert_filepath_here",
          row.names = FALSE)

female_bioage <- phenoage_female %>%
  select(-(c("m_n", "m_d", "m", "BA_d", "BA_n", "BA_i")))

write.csv(female_bioage,
          "insert_filepath_here",
          row.names = FALSE)

################################################################################
### 12. Survival Curves by BioAge Advance
### Male threshold:   phenoage_advance > 0
### Female threshold: phenoage_advance > 3 (reflects greater female physiological
###                   robustness — intentional, not an error)
### Produces: male/female_bioage_advance_survival_curve.tiff
################################################################################

#### Male ####

male_bioage_survival <- male_bioage %>%
  mutate(relative_age = ifelse(phenoage_advance > 0, 1,
                               ifelse(phenoage_advance < 0, 0, NA))) %>%
  filter(!is.na(relative_age)) %>%
  mutate(relative_age = as.factor(relative_age))

cox_model_male_older   <- coxph(Surv(time, status) ~ age,
                                data = male_bioage_survival %>% filter(relative_age == 1))
cox_model_male_younger <- coxph(Surv(time, status) ~ age,
                                data = male_bioage_survival %>% filter(relative_age == 0))

surv_fit_male_older   <- survfit(cox_model_male_older)
surv_fit_male_younger <- survfit(cox_model_male_younger)

male_survival_curves <- ggsurvplot_combine(
  list(Older = surv_fit_male_older, Younger = surv_fit_male_younger),
  conf.int = TRUE,
  ggtheme = theme_classic(base_size = 14) + theme(
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", size = 0.75),
    panel.grid = element_blank()
  ),
  xlab = "Time (months)", ylab = "Male Survival Probability",
  ylim = c(0.85, 1), palette = c("#E64B35", "#4DBBD5"),
  font.title = c(22, "black"), font.x = c(22), font.y = c(22), font.tickslab = c(18),
  risk.table = FALSE, legend = "none"
)

print(male_survival_curves)
ggsave("insert_filepath_here",
       male_survival_curves$plot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

#### Female ####

female_bioage_survival <- female_bioage %>%
  mutate(relative_age = ifelse(phenoage_advance > 4, 1,
                               ifelse(phenoage_advance < 4, 0, NA))) %>%
  filter(!is.na(relative_age)) %>%
  mutate(relative_age = as.factor(relative_age))

cox_model_female_older   <- coxph(Surv(time, status) ~ age,
                                  data = female_bioage_survival %>% filter(relative_age == 1))
cox_model_female_younger <- coxph(Surv(time, status) ~ age,
                                  data = female_bioage_survival %>% filter(relative_age == 0))

surv_fit_female_older   <- survfit(cox_model_female_older)
surv_fit_female_younger <- survfit(cox_model_female_younger)

female_survival_curves <- ggsurvplot_combine(
  list(Older = surv_fit_female_older, Younger = surv_fit_female_younger),
  conf.int = TRUE,
  ggtheme = theme_classic(base_size = 14) + theme(
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", size = 0.75),
    panel.grid = element_blank()
  ),
  xlab = "Time (months)", ylab = "Female Survival Probability",
  ylim = c(0.80, 1), palette = c("#E64B35", "#4DBBD5"),
  font.title = c(22, "black"), font.x = c(22), font.y = c(22), font.tickslab = c(18),
  risk.table = FALSE, legend = "none"
)

print(female_survival_curves)
ggsave("insert_filepath_here",
       female_survival_curves$plot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

################################################################################
### 13. Survival Probability vs Log10(PhenoAge)
### Produces: male_female_survival_probability_logBioAge.tiff
################################################################################

survival_df <- rbind(male_phenoage_small, female_phenoage_small)
survival_df$phenoage <- round(survival_df$phenoage)

survival_model <- glm(status ~ phenoage * sex, family = binomial, data = survival_df)

age_range <- seq(min(survival_df$phenoage), max(survival_df$phenoage), by = 1)

pred_male   <- predict(survival_model, newdata = data.frame(phenoage = age_range, sex = "Male"),
                       type = "response", se.fit = TRUE)
pred_female <- predict(survival_model, newdata = data.frame(phenoage = age_range, sex = "Female"),
                       type = "response", se.fit = TRUE)

# Convert to survival (1 - mortality) and flip CI bounds accordingly
surv_plot_data <- data.frame(
  BioAge     = rep(age_range, 2),
  pred_surv  = c(1 - pred_male$fit, 1 - pred_female$fit),
  upper      = c(1 - (pred_male$fit   - 1.96 * pred_male$se.fit),
                 1 - (pred_female$fit  - 1.96 * pred_female$se.fit)),
  lower      = c(1 - (pred_male$fit   + 1.96 * pred_male$se.fit),
                 1 - (pred_female$fit  + 1.96 * pred_female$se.fit)),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

surv_plot_data$log10_BioAge <- log10(surv_plot_data$BioAge)

survival_plot <- ggplot(surv_plot_data, aes(x = log10_BioAge, y = pred_surv, color = sex)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sex), alpha = 0.2) +
  geom_line(size = 1.2) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values  = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Log10(BioAge)", y = "Survival Probability") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22), axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),  axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line = element_line(color = "black", size = 0.75), panel.grid = element_blank()) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.1),
                     labels = scales::label_number(accuracy = 0.1),
                     expand = expansion(mult = 0.05)) +
  scale_x_continuous(breaks = seq(min(surv_plot_data$log10_BioAge),
                                  max(surv_plot_data$log10_BioAge), by = 0.2),
                     labels = scales::label_number(accuracy = 0.1),
                     expand = expansion(mult = 0.05))

print(survival_plot)
ggsave("insert_filepath_here",
       survival_plot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

################################################################################
### 14. BioAge Advance Analysis
### Produces: GLM + model comparison + Cox HRs for BioAge advance
################################################################################

bioage_advance_formulas <- c(as.formula("status ~ age"),
                             as.formula("status ~ phenoage_advance"),
                             as.formula("status ~ age + phenoage_advance"))

#### Male ####

male_PA_glm <- glm(status ~ age + phenoage_advance + age * phenoage_advance,
                   family = binomial, data = male_phenoage_small)
summary_male_PA_glm <- summary(male_PA_glm)
print(summary_male_PA_glm)

male_results_df <- data.frame(
  Variable = rownames(summary_male_PA_glm$coefficients),
  Estimate = summary_male_PA_glm$coefficients[, "Estimate"],
  P_Value  = summary_male_PA_glm$coefficients[, "Pr(>|z|)"]
)
print(male_results_df)

write.csv(male_results_df,
          "insert_filepath_here",
          row.names = FALSE)

male_bioage_advance_compare <- model_comparison(male_phenoage_small, bioage_advance_formulas, "status")
print(male_bioage_advance_compare)

write.csv(male_bioage_advance_compare,
          "insert_filepath_here",
          row.names = FALSE)

male_bioage_advance_model <- coxph(Surv(time, status) ~ age + phenoage_advance,
                                   data = male_phenoage_small)
male_bioage_advance_df <- extract_cox_df(male_bioage_advance_model)
print(male_bioage_advance_df)

write.csv(male_bioage_advance_df,
          "insert_filepath_here",
          row.names = FALSE)

#### Female ####

female_PA_glm <- glm(status ~ age + phenoage_advance + age * phenoage_advance,
                     family = binomial, data = female_phenoage_small)
summary_female_PA_glm <- summary(female_PA_glm)
print(summary_female_PA_glm)

female_results_df <- data.frame(
  Variable = rownames(summary_female_PA_glm$coefficients),
  Estimate = summary_female_PA_glm$coefficients[, "Estimate"],
  P_Value  = summary_female_PA_glm$coefficients[, "Pr(>|z|)"]
)
print(female_results_df)

write.csv(female_results_df,
          "insert_filepath_here",
          row.names = FALSE)

female_bioage_advance_compare <- model_comparison(female_phenoage_small, bioage_advance_formulas, "status")
print(female_bioage_advance_compare)

write.csv(female_bioage_advance_compare,
          "insert_filepath_here",
          row.names = FALSE)

female_bioage_advance_model <- coxph(Surv(time, status) ~ age + phenoage_advance,
                                     data = female_phenoage_small)
female_bioage_advance_df <- extract_cox_df(female_bioage_advance_model)
print(female_bioage_advance_df)

write.csv(female_bioage_advance_df,
          "insert_filepath_here",
          row.names = FALSE)



