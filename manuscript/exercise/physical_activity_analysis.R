################################################################################

### Male and Female Physical Activity Analysis

################################################################################

# Dependency: reads male_bioage.csv and female_bioage.csv produced by
# bioage_analysis.R — run that script first.

# Produces:
#   exercise_hazard_ratio_df.csv       — Cox HRs for age + MET-min/week, full cohort
#   older_exercise_hazard_ratio_df.csv — Cox HRs for age + MET-min/week, age 60+ cohort
#   Figure 8 panels a-b                — mortality risk vs MET-min/week by age group
#   Figure 8 panels c-d                — BioAge advance vs MET-min/week (age 60+ scatter)
#   Figure 8 panels e-f                — BioAge advance boxplot: sedentary vs active
#                                        Active threshold: >600 MET-min/week
#   Wilcoxon + Cliff's Delta           — sedentary vs active group comparison

################################################################################
### 1. Libraries
################################################################################

library(tidyverse)    # dplyr, ggplot2, and more
library(effsize)      # Cliff's Delta effect size
library(mgcv)         # GAMs (required by geom_smooth method = "gam")
library(survival)     # Cox models, survival objects

################################################################################
### 2. Import Key Functions
################################################################################

source("insert_filepath_here")


################################################################################
### 3. Import Data
################################################################################

male_bioage   <- read.csv("insert_filepath_here")
female_bioage <- read.csv("insert_filepath_here")


pa_df <- read.csv("insert_filepath_here") %>%
  select(all_of(c("SEQN", "met_minutes_week"))) %>%
  na.omit()

male_exercise   <- inner_join(male_bioage,   pa_df, by = "SEQN")
female_exercise <- inner_join(female_bioage, pa_df, by = "SEQN")

################################################################################
### 4. Cox Regression: Age + MET-min/week (Full Cohort)
### Produces: exercise_hazard_ratio_df.csv
################################################################################

# Helper: tidy Cox results into a data frame
extract_cox_df <- function(model, sex_label) {
  s  <- summary(model)
  df <- cbind(data.frame(s$conf.int), data.frame(s$coefficients)) %>%
    select(all_of(c("exp.coef.", "lower..95", "upper..95", "Pr...z.."))) %>%
    rename(hazard_ratio = exp.coef., lower_95 = lower..95,
           upper_95 = upper..95, p_value = Pr...z..)
  df$sex <- sex_label
  df
}

cox_exercise_male   <- coxph(Surv(time, status) ~ age + met_minutes_week, data = male_exercise)
cox_exercise_female <- coxph(Surv(time, status) ~ age + met_minutes_week, data = female_exercise)

print(summary(cox_exercise_male))
print(summary(cox_exercise_female))

exercise_hazard_ratio_df <- rbind(
  extract_cox_df(cox_exercise_male,   "Male"),
  extract_cox_df(cox_exercise_female, "Female")
)

write.csv(exercise_hazard_ratio_df,
          "insert_filepath_here",
          row.names = FALSE)

################################################################################
### 5. Mortality Risk vs MET-min/week by Age Group
### Produces: Figure 8 panels a-b
################################################################################

#### Male ####

male_mort <- glm(status ~ age + met_minutes_week, family = binomial, data = male_exercise)
male_exercise$mortality_risk <- predict(male_mort, type = "response")

male_exercise <- male_exercise %>%
  mutate(age_group = case_when(
    age >= 18 & age <= 39 ~ "18-39",
    age >= 40 & age <= 59 ~ "40-59",
    age >= 60 & age <= 79 ~ "60-79"
  ))

male_exercise_mortality <- ggplot(male_exercise,
                                  aes(x = met_minutes_week, y = mortality_risk, color = age_group)) +
  geom_point(alpha = 0.6, size = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, size = 1.3) +
  scale_color_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +
  labs(x = "Weekly Metabolic Minutes", y = "Male Mortality Risk", color = "Age Group") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16))

print(male_exercise_mortality)
ggsave("insert_filepath_here",
       male_exercise_mortality, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# Interaction model: confirms older age groups have stronger exercise-mortality relationship
# Note: lm() does not take a family argument — removed spurious family = Gaussian
male_age_model <- lm(mortality_risk ~ met_minutes_week * age_group, data = male_exercise)
summary(male_age_model)

#### Female ####

female_mort <- glm(status ~ age + met_minutes_week, family = binomial, data = female_exercise)
female_exercise$mortality_risk <- predict(female_mort, type = "response")

female_exercise <- female_exercise %>%
  mutate(age_group = case_when(
    age >= 18 & age <= 39 ~ "18-39",
    age >= 40 & age <= 59 ~ "40-59",
    age >= 60 & age <= 79 ~ "60-79"
  ))

female_exercise_mortality <- ggplot(female_exercise,
                                    aes(x = met_minutes_week, y = mortality_risk, color = age_group)) +
  geom_point(alpha = 0.6, size = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, size = 1.3) +
  scale_color_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +
  labs(x = "Weekly Metabolic Minutes", y = "Female Mortality Risk", color = "Age Group") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16))

print(female_exercise_mortality)
ggsave("insert_filepath_here",
       female_exercise_mortality, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# Note: lm() does not take a family argument — removed spurious family = Gaussian
female_age_model <- lm(mortality_risk ~ met_minutes_week * age_group, data = female_exercise)
summary(female_age_model)

################################################################################
### 6. BioAge Advance vs MET-min/week (Age 60+ Scatter + Linear Regression)
### Produces: Figure 8 panels c-d
################################################################################

male_old   <- male_exercise   %>% filter(age >= 60)
female_old <- female_exercise %>% filter(age >= 60)

#### Male ####

male_exercise_bioage <- ggplot(male_old, aes(x = met_minutes_week, y = phenoage_advance)) +
  geom_point(color = "black", alpha = 0.6, size = 0.5) +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(x = "Weekly Metabolic Minutes", y = "Male BioAge Advance") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  scale_y_continuous(limits = c(-10, 10))

print(male_exercise_bioage)
ggsave("insert_filepath_here",
       male_exercise_bioage, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

male_pa_lm <- lm(phenoage_advance ~ met_minutes_week, data = male_old)
print(summary(male_pa_lm))

#### Female ####

female_exercise_bioage <- ggplot(female_old, aes(x = met_minutes_week, y = phenoage_advance)) +
  geom_point(color = "black", alpha = 0.6, size = 0.5) +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(x = "Weekly Metabolic Minutes", y = "Female BioAge Advance") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  scale_y_continuous(limits = c(-10, 10))

print(female_exercise_bioage)
ggsave("insert_filepath_here",
       female_exercise_bioage, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# Fixed: was running on full female_exercise cohort, now age 60+ to match male
female_pa_lm <- lm(phenoage_advance ~ met_minutes_week, data = female_old)
print(summary(female_pa_lm))

################################################################################
### 7. BioAge Advance by Activity Bin (Sedentary vs Active >600 MET-min/week)
### Produces: Figure 8 panels e-f, Wilcoxon, Cliff's Delta
### NOTE: figure legend threshold is 600 MET-min/week (not 500)
################################################################################

#### Male (age 60+) ####

male_activity <- male_old %>%
  mutate(activity_bin = case_when(
    met_minutes_week == 0             ~ "Sedentary",
    met_minutes_week > 0   & met_minutes_week <= 100 ~ "Inactive",
    met_minutes_week > 100 & met_minutes_week <= 300 ~ "Low Active",
    met_minutes_week > 300 & met_minutes_week <= 600 ~ "Moderately Active",
    met_minutes_week > 600            ~ "Active"
  )) %>%
  mutate(activity_bin = factor(activity_bin,
                               levels = c("Sedentary", "Inactive", "Low Active",
                                          "Moderately Active", "Active")))

male_compare <- male_activity %>%
  filter(activity_bin %in% c("Sedentary", "Active"))

male_activity_boxplot <- ggplot(male_compare, aes(x = activity_bin, y = phenoage_advance)) +
  geom_boxplot(fill = "grey", color = "black", outlier.shape = 16, outlier.size = 2, alpha = 0.7) +
  labs(x = "Physical Activity", y = "Male BioAge Advance") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line  = element_line(color = "black", size = 0.75),
        panel.grid = element_blank())

print(male_activity_boxplot)
ggsave("insert_filepath_here",
       male_activity_boxplot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

male_wilcox <- wilcox.test(phenoage_advance ~ activity_bin, data = male_compare)
print(male_wilcox)

# Recode to binary factor for Cliff's Delta
male_compare <- male_compare %>%
  mutate(activity_binary = factor(
    case_when(activity_bin == "Sedentary" ~ 0, activity_bin == "Active" ~ 1),
    levels = c(0, 1), labels = c("Sedentary", "Active")
  ))

male_cliff_delta <- cliff.delta(phenoage_advance ~ activity_binary, data = male_compare)
print(male_cliff_delta)

#### Female ####

# Note: female comparison uses age > 50 filter; male uses age >= 60.
# The female activity_bin factor includes "Inactive" as a declared level
# even though only Sedentary/Active rows are retained in female_compare —
# this is intentional for consistent factor ordering if the full binned
# data frame is used elsewhere.
female_activity <- female_old %>%
  mutate(activity_bin = factor(case_when(
    met_minutes_week == 0  ~ "Sedentary",
    met_minutes_week > 600 ~ "Active"
  ), levels = c("Sedentary", "Inactive", "Active")))

female_compare <- female_activity %>%
  filter(activity_bin %in% c("Sedentary", "Active"))

female_activity_boxplot <- ggplot(female_compare, aes(x = activity_bin, y = phenoage_advance)) +
  geom_boxplot(fill = "grey", color = "black", outlier.shape = 16, outlier.size = 2, alpha = 0.7) +
  labs(x = "Physical Activity", y = "Female BioAge Advance") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line  = element_line(color = "black", size = 0.75),
        panel.grid = element_blank())

print(female_activity_boxplot)
ggsave("insert_filepath_here",
       female_activity_boxplot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# W = 256291, p-value = 1.841e-07
female_wilcox <- wilcox.test(phenoage_advance ~ activity_bin, data = female_compare)
print(female_wilcox)

# Recode to binary factor for Cliff's Delta
female_compare <- female_compare %>%
  mutate(activity_binary = factor(
    case_when(activity_bin == "Sedentary" ~ 0, activity_bin == "Active" ~ 1),
    levels = c(0, 1), labels = c("Sedentary", "Active")
  ))

female_cliff_delta <- cliff.delta(phenoage_advance ~ activity_binary, data = female_compare)
print(female_cliff_delta)

################################################################################
### 8. Cox Hazard Ratios: Age 60+ Cohort
### Produces: older_exercise_hazard_ratio_df.csv
################################################################################

cox_exercise_older_male   <- coxph(Surv(time, status) ~ age + met_minutes_week, data = male_old)
cox_exercise_older_female <- coxph(Surv(time, status) ~ age + met_minutes_week, data = female_old)

print(summary(cox_exercise_older_male))
print(summary(cox_exercise_older_female))

older_exercise_hazard_ratio_df <- rbind(
  extract_cox_df(cox_exercise_older_male,   "Male"),
  extract_cox_df(cox_exercise_older_female, "Female")
)

write.csv(older_exercise_hazard_ratio_df,
          "insert_filepath_here",
          row.names = FALSE)


