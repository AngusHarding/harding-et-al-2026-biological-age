################################################################################

#########   Assess Cox Hazard For Male and Female Participants    ##############

################################################################################

# Libraries
library(dplyr)
library(ggplot2)
library(survival)
library(survminer)

# Import demographic and mortality data
demographic <- read.csv("insert_filepath_here")

mortality <- read.csv("insert_filepath_here")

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

# Check data structure
str(mort_df)

# Check for NA values in columns
colSums(is.na(mort_df))

#####
# Mortality, Age, Sex Regression Analysis
# Produces: Table 2
#####

# Fit Cox proportional hazards model
cox_model_sex <- coxph(Surv(time_to_death, mortality_status) ~ age + sex, data = mort_df)

# View the summary to see the hazard ratio for females compared to males
cox_summary_sex <- summary(cox_model_sex)
cox_summary_sex

# Convert the coefficients and hazard ratios into a data frame
sex_coef_df <- as.data.frame(cox_summary_sex$coefficients)
colnames(sex_coef_df) <- c("coef", "exp(coef)", "se(coef)", "z", "p-value")

# Convert the confidence intervals into a data frame
sex_confint_df <- as.data.frame(cox_summary_sex$conf.int)
colnames(sex_confint_df) <- c("exp(coef)", "exp(-coef)", "lower .95", "upper .95")

# Combine and extract relevant columns
sex_combined_df <- cbind(sex_coef_df, sex_confint_df)
sex_selected_columns <- sex_combined_df[, c("exp(coef)", "lower .95", "upper .95", "p-value")]
colnames(sex_selected_columns)[colnames(sex_selected_columns) == "exp(coef)"] <- "Hazard Ratio"

# Save
write.csv(sex_selected_columns,
          "insert_filepath_here",
          row.names = TRUE)

####
# Plot Survival Curves
# Produces: Figure 1b
####

# Fit separate Cox models by sex
cox_model_male <- coxph(Surv(time_to_death, mortality_status) ~ age, data = filter(mort_df, sex == 'Male'))
cox_model_female <- coxph(Surv(time_to_death, mortality_status) ~ age, data = filter(mort_df, sex == 'Female'))

# Generate survival curves for both sexes
surv_fit_male <- survfit(cox_model_male, data = filter(mort_df, sex == 'Male'))
surv_fit_female <- survfit(cox_model_female, data = filter(mort_df, sex == 'Female'))

survival_curves <- ggsurvplot_combine(
  list(Male = surv_fit_male, Female = surv_fit_female),
  conf.int = TRUE,
  ggtheme = theme_minimal(base_size = 14) + theme(
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", size = 0.75),
    panel.grid = element_blank()
  ),
  xlab = "Time (months)",
  ylab = "Survival Probability",
  ylim = c(0.825, 1),
  palette = c("#0072B2", "#FF7F0E"),
  font.title = c(22, "black"),
  font.x = c(22),
  font.y = c(22),
  font.tickslab = c(18),
  risk.table = FALSE,
  legend = "none"
)

survival_curves

ggsave("insert_filepath_here",
       survival_curves$plot,
       width = 180,
       height = 120,
       units = "mm",
       dpi = 600,
       device = "tiff",
       compression = "lzw")

####
# Plot Cumulative Hazard
# Produces: Figure 1c
####

cumulative_hazard <- ggsurvplot_combine(
  list(Male = surv_fit_male, Female = surv_fit_female),
  conf.int = TRUE,
  fun = "cumhaz",
  ggtheme = theme_minimal(base_size = 14) + theme(
    plot.title = element_text(hjust = 0.5),
    axis.line = element_line(color = "black", size = 0.75),
    panel.grid = element_blank()
  ),
  xlab = "Time (months)",
  ylab = "Cumulative Mortality Risk",
  ylim = c(0, NA),
  palette = c("#0072B2", "#FF7F0E"),
  font.title = c(22, "black"),
  font.x = c(22),
  font.y = c(22),
  font.tickslab = c(18),
  risk.table = FALSE,
  legend = "none"
)

cumulative_hazard

ggsave("insert_filepath_here",
       cumulative_hazard$plot,
       width = 180,
       height = 120,
       units = "mm",
       dpi = 600,
       device = "tiff",
       compression = "lzw")

####
# Plot Mortality Probability vs Age
# Produces: Figure 1a
####

# Logistic regression with age, RIAGENDR, and their interaction
mort_logit_model <- glm(mortality_status ~ age * RIAGENDR, family = binomial, data = mort_df)

# Define age range for x-axis
age_range <- seq(min(mort_df$age), max(mort_df$age), by = 1)

# Predicted probabilities with 95% CI for males
pred_male <- predict(mort_logit_model, newdata = data.frame(age = age_range, RIAGENDR = 1),
                     type = "response", se.fit = TRUE)
upper_male <- pred_male$fit + 1.96 * pred_male$se.fit
lower_male <- pred_male$fit - 1.96 * pred_male$se.fit

# Predicted probabilities with 95% CI for females
pred_female <- predict(mort_logit_model, newdata = data.frame(age = age_range, RIAGENDR = 2),
                       type = "response", se.fit = TRUE)
upper_female <- pred_female$fit + 1.96 * pred_female$se.fit
lower_female <- pred_female$fit - 1.96 * pred_female$se.fit

# Combine into data frame for ggplot
mort_plot_data <- data.frame(
  age_range = rep(age_range, 2),
  pred_prob = c(pred_male$fit, pred_female$fit),
  upper = c(upper_male, upper_female),
  lower = c(lower_male, lower_female),
  sex = rep(c("Male", "Female"), each = length(age_range))
)

mortality_plot <- ggplot(mort_plot_data, aes(x = age_range, y = pred_prob, color = sex)) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sex), alpha = 0.2) +
  geom_line(size = 1.2) +
  scale_color_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  scale_fill_manual(values = c("Male" = "#0072B2", "Female" = "#FF7F0E")) +
  labs(x = "Chronological Age (years)",
       y = "Probability of Death") +
  theme_minimal(base_size = 14) +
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
    breaks = seq(0, max(mort_plot_data$upper), by = 0.1),
    labels = scales::label_number(accuracy = 0.1),
    expand = expansion(mult = 0.05)
  ) +
  scale_x_continuous(
    breaks = seq(min(mort_plot_data$age_range),
                 max(mort_plot_data$age_range),
                 by = 10),
    expand = expansion(mult = 0.05)
  )

mortality_plot

ggsave("insert_filepath_here",
       mortality_plot,
       width = 180,
       height = 120,
       units = "mm",
       dpi = 600,
       device = "tiff",
       compression = "lzw")