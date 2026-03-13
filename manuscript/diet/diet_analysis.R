################################################################################

### Male and Female Diet Analysis

################################################################################

# Dependency: reads male_bioage.csv and female_bioage.csv produced by
# bioage_analysis.R — run that script first.

# Produces:
#   male/female_diet_cox_df.csv   — Cox HRs for age + HEI score (age 40+ cohort)
#   Figure 6 panels a-b           — mortality risk vs HEI score by age group
#   Figure 6 panels c-d           — BioAge advance vs HEI score (age 40+ scatter)
#   Figure 6 panels e-f           — BioAge advance boxplot by diet bin
#   Wilcoxon + Cliff's Delta      — unhealthy vs healthy diet group comparison

################################################################################
### 1. Libraries
################################################################################

library(tidyverse)    # dplyr, ggplot2, and more
library(data.table)   # rbindlist used for HEI concatenation
library(effsize)      # Cliff's Delta effect size
library(mgcv)         # GAMs (required by geom_smooth method = "gam")
library(survival)     # Cox models, survival objects
library(heiscore)     # Healthy Eating Index scoring

################################################################################
### 2. Import Key Functions
################################################################################

source("insert_filepath_here")

################################################################################
### 3. Import BioAge Data
################################################################################

male_bioage   <- read.csv("insert_filepath_here")
female_bioage <- read.csv("insert_filepath_here")

################################################################################
### 4. Build HEI Diet Score (NHANES 2005-2018)
################################################################################

diet_2005_2006 <- score(method = "simple", years = "0506", component = "total score", demo = NULL)
diet_2007_2008 <- score(method = "simple", years = "0708", component = "total score", demo = NULL)
diet_2009_2010 <- score(method = "simple", years = "0910", component = "total score", demo = NULL)
diet_2011_2012 <- score(method = "simple", years = "1112", component = "total score", demo = NULL)
diet_2013_2014 <- score(method = "simple", years = "1314", component = "total score", demo = NULL)
diet_2015_2016 <- score(method = "simple", years = "1516", component = "total score", demo = NULL)
diet_2017_2018 <- score(method = "simple", years = "1718", component = "total score", demo = NULL)

diet <- rbindlist(list(diet_2005_2006, diet_2007_2008, diet_2009_2010,
                       diet_2011_2012, diet_2013_2014, diet_2015_2016,
                       diet_2017_2018))

diet_score <- diet %>% select(all_of(c("SEQN", "score")))

# Merge with BioAge data frames
male_diet   <- inner_join(male_bioage,   diet_score, by = "SEQN")
female_diet <- inner_join(female_bioage, diet_score, by = "SEQN")

# save
write.csv(male_diet,
          "insert_filepath_here",
          row.names = FALSE)

write.csv(female_diet,
          "insert_filepath_here",
          row.names = FALSE)

################################################################################
### 5. Validation: Diet Score vs Mortality and BioAge Advance
################################################################################

# Logistic regression: mortality ~ age + HEI score + interaction
male_diet_mort_model <- glm(status ~ age + score + age * score,
                            family = binomial, data = male_diet)
print(summary(male_diet_mort_model))

female_diet_mort_model <- glm(status ~ age + score + age * score,
                              family = binomial, data = female_diet)
print(summary(female_diet_mort_model))

# Linear regression: BioAge advance ~ HEI score (full cohort)
male_pa_diet <- lm(phenoage_advance ~ score, data = male_diet)
print(summary(male_pa_diet))

female_pa_diet <- lm(phenoage_advance ~ score, data = female_diet)
print(summary(female_pa_diet))

################################################################################
### 6. Mortality Risk vs HEI Score by Age Group
### Produces: Figure 6 panels a-b
################################################################################

# Helper: Cox extraction
extract_cox_df <- function(model) {
  s  <- summary(model)
  df <- data.frame(s$conf.int) %>%
    select(-`exp..coef.`) %>%
    rownames_to_column(var = "Variable") %>%
    rename(hazard_ratio = exp.coef., lower_95 = lower..95, upper_95 = upper..95)
  df$p_value <- data.frame(s$coefficients)[, 5]
  df
}

#### Male ####

male_mort <- glm(status ~ age + score, family = binomial, data = male_diet)
male_diet$mortality_risk <- predict(male_mort, type = "response")

male_diet <- male_diet %>%
  mutate(age_group = case_when(
    age >= 18 & age <= 39 ~ "18-39",
    age >= 40 & age <= 59 ~ "40-59",
    age >= 60 & age <= 79 ~ "60-79"
  ))

male_diet_mortality <- ggplot(male_diet, aes(x = score, y = mortality_risk, color = age_group)) +
  geom_point(alpha = 0.6, size = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, size = 1.3) +
  scale_color_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +
  labs(x = "Healthy Eating Score", y = "Male Mortality Risk", color = "Age Group") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16))

print(male_diet_mortality)
ggsave("insert_filepath_here",
       male_diet_mortality, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# Interaction model: confirms older age groups have stronger diet-mortality relationship
# Note: lm() does not take a family argument — removed spurious family = Gaussian
male_age_model <- lm(mortality_risk ~ score * age_group, data = male_diet)
summary(male_age_model)

#### Female ####

female_mort <- glm(status ~ age + score, family = binomial, data = female_diet)
female_diet$mortality_risk <- predict(female_mort, type = "response")

female_diet <- female_diet %>%
  mutate(age_group = case_when(
    age >= 18 & age <= 39 ~ "18-39",
    age >= 40 & age <= 59 ~ "40-59",
    age >= 60 & age <= 79 ~ "60-79"
  ))

female_diet_mortality <- ggplot(female_diet, aes(x = score, y = mortality_risk, color = age_group)) +
  geom_point(alpha = 0.6, size = 0.7) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, size = 1.3) +
  scale_color_manual(values = c("#E69F00", "#56B4E9", "#009E73")) +
  labs(x = "Healthy Eating Score", y = "Female Mortality Risk", color = "Age Group") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text  = element_text(size = 16))

print(female_diet_mortality)
ggsave("insert_filepath_here",
       female_diet_mortality, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# Note: lm() does not take a family argument — removed spurious family = Gaussian
female_age_model <- lm(mortality_risk ~ score * age_group, data = female_diet)
summary(female_age_model)

################################################################################
### 7. BioAge Advance vs HEI Score (Age 40+ Scatter + Linear Regression)
### Produces: Figure 6 panels c-d
################################################################################

#### Male ####

male_old <- male_diet %>% filter(age >= 40)

male_diet_bioage <- ggplot(male_old, aes(x = score, y = phenoage_advance)) +
  geom_point(color = "black", alpha = 0.6, size = 0.5) +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(x = "Healthy Eating Score", y = "Male BioAge Advance") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  scale_y_continuous(limits = c(-10, 10))

print(male_diet_bioage)
ggsave("insert_filepath_here",
       male_diet_bioage, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

# Coefficients: Estimate -0.053412, p = 2.79e-13
male_pa_lm <- lm(phenoage_advance ~ score, data = male_old)
print(summary(male_pa_lm))

male_diet_cox_df <- extract_cox_df(coxph(Surv(time, status) ~ age + score, data = male_old))
print(male_diet_cox_df)
write.csv(male_diet_cox_df,
          "insert_filepath_here",
          row.names = FALSE)

#### Female ####

female_old <- female_diet %>% filter(age >= 40)

female_diet_bioage <- ggplot(female_old, aes(x = score, y = phenoage_advance)) +
  geom_point(color = "black", alpha = 0.6, size = 0.5) +
  geom_smooth(method = "lm", color = "red", se = TRUE) +
  labs(x = "Healthy Eating Score", y = "Female BioAge Advance") +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  scale_y_continuous(limits = c(-10, 10))

print(female_diet_bioage)
ggsave("insert_filepath_here",
       female_diet_bioage, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

female_pa_lm <- lm(phenoage_advance ~ score, data = female_old)
print(summary(female_pa_lm))

female_diet_cox_df <- extract_cox_df(coxph(Surv(time, status) ~ age + score, data = female_old))
print(female_diet_cox_df)
write.csv(female_diet_cox_df,
          "insert_filepath_here",
          row.names = FALSE)

################################################################################
### 8. BioAge Advance by Diet Bin (Unhealthy HEI<=40 vs Healthy HEI>=75)
### Produces: Figure 6 panels e-f, Wilcoxon, Cliff's Delta
################################################################################

#### Male ####

male_diet <- male_diet %>%
  mutate(healthy_diet = case_when(
    score <= 40 ~ "Unhealthy",
    score >= 75 ~ "Healthy",
    TRUE ~ NA_character_
  )) %>%
  drop_na(healthy_diet) %>%
  mutate(diet_bin = factor(healthy_diet, levels = c("Unhealthy", "Healthy"), labels = c(0, 1)))

male_compare <- male_diet %>%
  filter(healthy_diet %in% c("Unhealthy", "Healthy"))

male_diet_boxplot <- ggplot(male_diet, aes(x = diet_bin, y = phenoage_advance)) +
  geom_boxplot(fill = "grey", color = "black", outlier.shape = 16, outlier.size = 2, alpha = 0.7) +
  scale_x_discrete(labels = c("Unhealthy", "Healthy")) +
  labs(x = "Diet", y = "Male BioAge Advance") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line  = element_line(color = "black", size = 0.75),
        panel.grid = element_blank())

print(male_diet_boxplot)
ggsave("insert_filepath_here",
       male_diet_boxplot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")


male_wilcox <- wilcox.test(phenoage_advance ~ healthy_diet, data = male_compare)
print(male_wilcox)

male_cliff_delta <- cliff.delta(phenoage_advance ~ healthy_diet, data = male_compare)
print(male_cliff_delta)

#### Female ####

female_diet <- female_diet %>%
  mutate(healthy_diet = case_when(
    score <= 40 ~ "Unhealthy",
    score >= 75 ~ "Healthy",
    TRUE ~ NA_character_
  )) %>%
  drop_na(healthy_diet) %>%
  mutate(diet_bin = factor(healthy_diet, levels = c("Unhealthy", "Healthy"), labels = c(0, 1)))

female_compare <- female_diet %>%
  filter(healthy_diet %in% c("Unhealthy", "Healthy"))

female_diet_boxplot <- ggplot(female_diet, aes(x = diet_bin, y = phenoage_advance)) +
  geom_boxplot(fill = "grey", color = "black", outlier.shape = 16, outlier.size = 2, alpha = 0.7) +
  scale_x_discrete(labels = c("Unhealthy", "Healthy")) +
  labs(x = "Diet", y = "Female BioAge Advance") +
  theme_classic(base_size = 14) +
  theme(axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18),
        legend.position = "none",
        axis.line  = element_line(color = "black", size = 0.75),
        panel.grid = element_blank())

print(female_diet_boxplot)
ggsave("insert_filepath_here",
       female_diet_boxplot, width = 180, height = 120, units = "mm",
       dpi = 600, device = "tiff", compression = "lzw")

female_wilcox <- wilcox.test(phenoage_advance ~ healthy_diet, data = female_compare)
print(female_wilcox)

female_cliff_delta <- cliff.delta(phenoage_advance ~ healthy_diet, data = female_compare)
print(female_cliff_delta)