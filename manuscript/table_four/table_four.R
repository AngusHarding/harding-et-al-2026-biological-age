################################################################################

#########   Assess Disease Risk For Male and Female Participants    ############

################################################################################

# Note: Individual disease probability plots (sections 1-14) were produced for
# the thesis only and are not included in the manuscript or supplementary.
# Table 4 outputs (disease_mortality_hazard.csv and sex_disease_risk.csv)
# are used in the manuscript.

# Libraries
library(dplyr)
library(ggplot2)
library(survival)

# Note: aes_string() used in ggplot_template is deprecated in ggplot2 v3.4+.
# It still functions correctly but may produce warnings. Retained to minimise
# changes to working code.

# ggplot template function for consistent styling
ggplot_template <- function(data, x, y, color_var, fill_var, y_label, x_label = "Chronological Age (years)") {
  ggplot(data, aes_string(x = x, y = y, color = color_var)) +
    geom_ribbon(aes_string(ymin = "lower", ymax = "upper", fill = fill_var), alpha = 0.2) +
    geom_line(size = 1.2) +
    scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
    scale_fill_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
    labs(x = x_label,
         y = y_label) +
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

# Import demographic, mortality and disease data
demographic <- read.csv("insert_filepath_here")

mortality <- read.csv("insert_filepath_here")

disease <- read.csv("insert_filepath_here")

kidney <- read.csv("insert_filepath_here")

diabetes <- read.csv("insert_filepath_here")

####
### Create data frame, create sex column for cox regression, rename columns
#####

# Merge datasets on 'SEQN' and select relevant columns
survival_vars <- c("SEQN", "RIAGENDR", "RIDAGEYR", "mortstat", "permth_int")

mort_df <- inner_join(demographic, mortality, by = 'SEQN') %>%
  select(all_of(survival_vars))

# Create sex column as factor, rename columns
mort_df$sex <- factor(mort_df$RIAGENDR, levels = c(1, 2), labels = c("Male", "Female"))

mort_df <- mort_df %>%
  rename(age = RIDAGEYR, mortality_status = mortstat, time_to_death = permth_int)

# Merge with disease data
disease_df <- inner_join(mort_df, disease, by = 'SEQN')
disease_df <- inner_join(disease_df, kidney, by = 'SEQN')
disease_df <- inner_join(disease_df, diabetes, by = 'SEQN')

# Rename disease columns
disease_df <- disease_df %>%
  rename(blood_transfusion = MCQ092,
         arthritis = MCQ160A,
         cogestive_heart_failure = MCQ160B,
         coronary_heart_disease = MCQ160C,
         angina = MCQ160D,
         heart_attack = MCQ160E,
         stroke = MCQ160F,
         emphysema = MCQ160G,
         thyroid_problem = MCQ160M,
         chronic_bronchitis = MCQ160K,
         liver_condition = MCQ160L,
         cancer = MCQ220)

# Check data structure
str(disease_df)

# Check for NA values in columns
colSums(is.na(disease_df))

################################################################################
# Individual disease probability plots (thesis only, not in manuscript)
################################################################################

####
## 1. Arthritis
####

logit_model <- glm(arthritis ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

arthritis_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Arthritis"
)
arthritis_plot

ggsave("insert_filepath_here",
       arthritis_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 2. Blood transfusion (anemia marker)
####

logit_model <- glm(blood_transfusion ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

blood_transfusion_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Anemia"
)
print(blood_transfusion_plot)

ggsave("insert_filepath_here",
       blood_transfusion_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 3. Congestive heart failure
####

logit_model <- glm(cogestive_heart_failure ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

congestive_heart_failure_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Heart Failure"
)
print(congestive_heart_failure_plot)

ggsave("insert_filepath_here",
       congestive_heart_failure_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 4. Coronary heart disease
####

logit_model <- glm(coronary_heart_disease ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

coronary_heart_disease_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Heart Disease"
)
print(coronary_heart_disease_plot)

ggsave("insert_filepath_here",
       coronary_heart_disease_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 5. Angina
####

logit_model <- glm(angina ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

angina_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Angina"
)
print(angina_plot)

ggsave("insert_filepath_here",
       angina_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 6. Heart attack
####

logit_model <- glm(heart_attack ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

heart_attack_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Heart Attack"
)
print(heart_attack_plot)

ggsave("insert_filepath_here",
       heart_attack_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 7. Stroke
####

logit_model <- glm(stroke ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

stroke_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Stroke"
)
print(stroke_plot)

ggsave("insert_filepath_here",
       stroke_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 8. Emphysema
####

logit_model <- glm(emphysema ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

emphysema_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Emphysema"
)
print(emphysema_plot)

ggsave("insert_filepath_here",
       emphysema_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 9. Thyroid problem
####

logit_model <- glm(thyroid_problem ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

thyroid_problem_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Thyroid Problem"
)
print(thyroid_problem_plot)

ggsave("insert_filepath_here",
       thyroid_problem_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 10. Chronic bronchitis
####

logit_model <- glm(chronic_bronchitis ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

chronic_bronchitis_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Bronchitis"
)
print(chronic_bronchitis_plot)

ggsave("insert_filepath_here",
       chronic_bronchitis_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 11. Liver condition
# Custom plot: y-axis fixed to 0-0.1 to prevent CI inflation dominating scale
####

logit_model <- glm(liver_condition ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

liver_condition_plot <- ggplot(plot_data, aes(x = age_range, y = pred_prob, color = sex)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sex), alpha = 0.2) +
  geom_line(size = 1.2) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Probability of Liver Condition") +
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
    limits = c(0, 0.1),
    breaks = seq(0, 0.1, by = 0.02),
    labels = scales::label_number(accuracy = 0.01),
    expand = expansion(mult = 0.05)
  ) +
  scale_x_continuous(
    breaks = seq(min(plot_data$age_range, na.rm = TRUE), max(plot_data$age_range, na.rm = TRUE), by = 10),
    expand = expansion(mult = 0.05)
  )

print(liver_condition_plot)

ggsave("insert_filepath_here",
       liver_condition_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 12. Cancer
####

logit_model <- glm(cancer ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

cancer_plot <- ggplot_template(
  data = plot_data, x = "age_range", y = "pred_prob",
  color_var = "sex", fill_var = "sex",
  y_label = "Probability of Cancer"
)
print(cancer_plot)

ggsave("insert_filepath_here",
       cancer_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 13. Kidney failure
# Custom plot: y-axis fixed to 0-0.1 to prevent CI inflation dominating scale
####

logit_model <- glm(kidney_fail ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

kidney_plot <- ggplot(plot_data, aes(x = age_range, y = pred_prob, color = sex)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sex), alpha = 0.2) +
  geom_line(size = 1.2) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Probability of Kidney Failure") +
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
    limits = c(0, 0.1),
    breaks = seq(0, 0.1, by = 0.02),
    labels = scales::label_number(accuracy = 0.01),
    expand = expansion(mult = 0.05)
  ) +
  scale_x_continuous(
    breaks = seq(min(plot_data$age_range, na.rm = TRUE), max(plot_data$age_range, na.rm = TRUE), by = 10),
    expand = expansion(mult = 0.05)
  )

print(kidney_plot)

ggsave("insert_filepath_here",
       kidney_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

####
## 14. Diabetes
# Custom plot: y-axis fixed to 0-0.5 to prevent CI inflation dominating scale
####

logit_model <- glm(diabetes ~ age * RIAGENDR, family = binomial, data = disease_df)
age_range <- seq(min(disease_df$age), max(disease_df$age), by = 1)
summary(logit_model)

pred_male <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

pred_female <- predict(logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

diabetes_plot <- ggplot(plot_data, aes(x = age_range, y = pred_prob, color = sex)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sex), alpha = 0.2) +
  geom_line(size = 1.2) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)", y = "Probability of Diabetes") +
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
    limits = c(0, 0.5),
    breaks = seq(0, 0.5, by = 0.1),
    labels = scales::label_number(accuracy = 0.1),
    expand = expansion(mult = 0.05)
  ) +
  scale_x_continuous(
    breaks = seq(min(plot_data$age_range, na.rm = TRUE), max(plot_data$age_range, na.rm = TRUE), by = 10),
    expand = expansion(mult = 0.05)
  )

print(diabetes_plot)

ggsave("insert_filepath_here",
       diabetes_plot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

################################################################################
# Table 4: Disease mortality hazard ratios and sex-specific disease risk
# Produces: disease_mortality_hazard.csv and sex_disease_risk.csv
################################################################################

variables <- c("arthritis", "blood_transfusion", "cogestive_heart_failure", "coronary_heart_disease",
               "angina", "heart_attack", "stroke", "emphysema", "thyroid_problem",
               "chronic_bronchitis", "liver_condition", "cancer", "kidney_fail", "diabetes")

####
# Cox hazard ratios per disease
####

disease_hazard_df <- data.frame(Variable = character(),
                                Hazard_Ratio = numeric(),
                                lower_95 = numeric(),
                                upper_95 = numeric(),
                                p_value = numeric(),
                                stringsAsFactors = FALSE)

for (var in variables) {
  cox_model <- coxph(Surv(time_to_death, mortality_status) ~ get(var), data = disease_df)
  cox_summary <- summary(cox_model)
  temp_df <- data.frame(
    Variable = var,
    Hazard_Ratio = cox_summary$conf.int[, "exp(coef)"],
    lower_95 = cox_summary$conf.int[, "lower .95"],
    upper_95 = cox_summary$conf.int[, "upper .95"],
    p_value = cox_summary$coefficients[, "Pr(>|z|)"]
  )
  disease_hazard_df <- rbind(disease_hazard_df, temp_df)
}

disease_hazard_df

write.csv(
  disease_hazard_df,
  "insert_filepath_here",
  row.names = FALSE
)

####
# Sex odds ratios per disease
####

disease_risk_df <- data.frame(Variable = character(),
                              Higher_Risk_Sex = character(),
                              Odds_Ratio = numeric(),
                              lower_95 = numeric(),
                              upper_95 = numeric(),
                              p_value = numeric(),
                              stringsAsFactors = FALSE)

for (var in variables) {
  logit_model <- glm(get(var) ~ age + RIAGENDR, family = binomial, data = disease_df)
  logit_summary <- summary(logit_model)
  odds_ratio <- exp(coef(logit_model)["RIAGENDR"])
  conf_int <- exp(confint(logit_model)["RIAGENDR", ])
  p_value <- logit_summary$coefficients["RIAGENDR", "Pr(>|z|)"]
  higher_risk_sex <- ifelse(odds_ratio > 1, "Female", "Male")
  temp_df <- data.frame(
    Variable = var,
    Higher_Risk_Sex = higher_risk_sex,
    Odds_Ratio = odds_ratio,
    lower_95 = conf_int[1],
    upper_95 = conf_int[2],
    p_value = p_value
  )
  disease_risk_df <- rbind(disease_risk_df, temp_df)
}

rownames(disease_risk_df) <- NULL
disease_risk_df

write.csv(
  disease_risk_df,
  "insert_filepath_here",
  row.names = FALSE
)