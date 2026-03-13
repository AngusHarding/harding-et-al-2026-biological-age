################################################################################

### Male and Female BioAge vs Insomnia

################################################################################

# Dependency: reads male_bioage.csv and female_bioage.csv produced by
# bioage_analysis.R — run that script first.

# Produces:
#   insomnia_hazard_ratio_df.csv         — Cox HRs for age + insomnia, both sexes
#   Full cohort: survival curves, boxplots, Wilcoxon, Cliff's Delta (male + female)
#   Age 60+ cohort: boxplots, Wilcoxon, Cliff's Delta (male + female)

################################################################################
### 1. Libraries
################################################################################

library(tidyverse)    # dplyr, ggplot2, and more
library(effsize)      # Cliff's Delta effect size
library(survival)     # Cox models, survival objects
library(survminer)    # ggsurvplot

################################################################################
### 2. Import Key Functions
################################################################################

source("insert_filepath_here")

################################################################################
### 3. Import Data
################################################################################

male_bioage   <- read.csv("insert_filepath_here")
female_bioage <- read.csv("insert_filepath_here")

insomnia <- read.csv("insert_filepath_here") %>%
  select(all_of(c("SEQN", "insomnia"))) %>%
  na.omit()

male_insomnia   <- inner_join(male_bioage,   insomnia, by = "SEQN")
female_insomnia <- inner_join(female_bioage, insomnia, by = "SEQN")

################################################################################
### 4. Cox Regression: Age + Insomnia
### Produces: insomnia_hazard_ratio_df.csv
################################################################################

cox_insomnia_male   <- coxph(Surv(time, status) ~ age + insomnia, data = male_insomnia)
cox_insomnia_female <- coxph(Surv(time, status) ~ age + insomnia, data = female_insomnia)

cox_insomnia_male_summary   <- summary(cox_insomnia_male)
cox_insomnia_female_summary <- summary(cox_insomnia_female)

print(cox_insomnia_male_summary)
print(cox_insomnia_female_summary)

# Tidy male Cox results
male_insomnia_df <- cbind(
  data.frame(cox_insomnia_male_summary$conf.int),
  data.frame(cox_insomnia_male_summary$coefficients)
) %>%
  select(all_of(c("exp.coef.", "lower..95", "upper..95", "Pr...z.."))) %>%
  rename(hazard_ratio = exp.coef., lower_95 = lower..95,
         upper_95 = upper..95, p_value = Pr...z..)
male_insomnia_df$sex <- "Male"

# Tidy female Cox results
female_insomnia_df <- cbind(
  data.frame(cox_insomnia_female_summary$conf.int),
  data.frame(cox_insomnia_female_summary$coefficients)
) %>%
  select(all_of(c("exp.coef.", "lower..95", "upper..95", "Pr...z.."))) %>%
  rename(hazard_ratio = exp.coef., lower_95 = lower..95,
         upper_95 = upper..95, p_value = Pr...z..)
female_insomnia_df$sex <- "Female"

insomnia_hazard_ratio_df <- rbind(male_insomnia_df, female_insomnia_df)

print(insomnia_hazard_ratio_df)

write.csv(insomnia_hazard_ratio_df,
          "insert_filepath_here",
          row.names = FALSE)

################################################################################
### 5. Full Cohort: Survival Curves, Boxplots, Wilcoxon, Cliff's Delta
################################################################################

#### Male ####

male_insomnia$insomnia <- as.factor(male_insomnia$insomnia)

cox_model_male_insomnia    <- coxph(Surv(time, status) ~ age,
                                    data = male_insomnia %>% filter(insomnia == 1))
cox_model_male_sound_sleep <- coxph(Surv(time, status) ~ age,
                                    data = male_insomnia %>% filter(insomnia == 0))

male_survival_curves <- ggsurvplot_combine(
  list(insomnia = survfit(cox_model_male_insomnia),
       sound_sleeper = survfit(cox_model_male_sound_sleep)),
  conf.int = TRUE,
  ggtheme = theme_classic(base_size = 14) + theme(
    plot.title = element_text(hjust = 0.5),
    axis.line  = element_line(color = "black", size = 0.75),
    panel.grid = element_blank()
  ),
  xlab = "Time (months)", ylab = "Male Survival Probability",
  ylim = c(0.5, 1), palette = c("#4DBBD5", "#E64B35"),
  font.title = c(22, "black"), font.x = c(22), font.y = c(22), font.tickslab = c(18),
  risk.table = FALSE, legend = "none"
)

print(male_survival_curves)
ggsave("insert_filepath_here",
       male_survival_curves$plot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

male_insomnia_boxplot <- ggplot(male_insomnia,
                                aes(x = factor(insomnia), y = phenoage_advance,
                                    fill = factor(insomnia))) +
  geom_boxplot(outlier.shape = NA) +
  labs(x = "Insomnia", y = "Male BioAge Advance") +
  scale_fill_manual(values = c("grey", "grey")) +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  guides(fill = FALSE) +
  scale_y_continuous(limits = c(-10, 10))

print(male_insomnia_boxplot)
ggsave("insert_filepath_here",
       male_insomnia_boxplot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

male_wilcox_full <- wilcox.test(phenoage_advance ~ insomnia, data = male_insomnia)
print(male_wilcox_full)

male_cliff_delta_full <- cliff.delta(phenoage_advance ~ insomnia, data = male_insomnia)
print(male_cliff_delta_full)

#### Female ####

female_insomnia$insomnia <- as.factor(female_insomnia$insomnia)

cox_model_female_insomnia    <- coxph(Surv(time, status) ~ age,
                                      data = female_insomnia %>% filter(insomnia == 1))
cox_model_female_sound_sleep <- coxph(Surv(time, status) ~ age,
                                      data = female_insomnia %>% filter(insomnia == 0))

female_survival_curves <- ggsurvplot_combine(
  list(insomnia = survfit(cox_model_female_insomnia),
       sound_sleeper = survfit(cox_model_female_sound_sleep)),
  conf.int = TRUE,
  ggtheme = theme_classic(base_size = 14) + theme(
    plot.title = element_text(hjust = 0.5),
    axis.line  = element_line(color = "black", size = 0.75),
    panel.grid = element_blank()
  ),
  xlab = "Time (months)", ylab = "Female Survival Probability",
  ylim = c(0.75, 1), palette = c("#4DBBD5", "#E64B35"),
  font.title = c(22, "black"), font.x = c(22), font.y = c(22), font.tickslab = c(18),
  risk.table = FALSE, legend = "none"
)

print(female_survival_curves)
ggsave("insert_filepath_here",
       female_survival_curves$plot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

female_insomnia_boxplot <- ggplot(female_insomnia,
                                  aes(x = factor(insomnia), y = phenoage_advance,
                                      fill = factor(insomnia))) +
  geom_boxplot(outlier.shape = NA) +
  labs(x = "Insomnia", y = "Female BioAge Advance") +
  scale_fill_manual(values = c("grey", "grey")) +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  guides(fill = FALSE) +
  scale_y_continuous(limits = c(-10, 10))

print(female_insomnia_boxplot)
ggsave("insert_filepath_here",
       female_insomnia_boxplot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

female_wilcox_full <- wilcox.test(phenoage_advance ~ insomnia, data = female_insomnia)
print(female_wilcox_full)

female_cliff_delta_full <- cliff.delta(phenoage_advance ~ insomnia, data = female_insomnia)
print(female_cliff_delta_full)

################################################################################
### 6. Age 60+ Sub-Cohort: Boxplots, Wilcoxon, Cliff's Delta
################################################################################

male_old   <- male_insomnia   %>% filter(age >= 60)
female_old <- female_insomnia %>% filter(age >= 60)

#### Male 60+ ####

male_old_boxplot <- ggplot(male_old,
                           aes(x = factor(insomnia), y = phenoage_advance,
                               fill = factor(insomnia))) +
  geom_boxplot(outlier.shape = NA) +
  labs(x = "Insomnia", y = "Male BioAge Advance") +
  scale_fill_manual(values = c("grey", "grey")) +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  guides(fill = FALSE) +
  scale_y_continuous(limits = c(-10, 10))

print(male_old_boxplot)
ggsave("insert_filepath_here",
       male_old_boxplot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

male_wilcox_old <- wilcox.test(phenoage_advance ~ insomnia, data = male_old)
print(male_wilcox_old)

male_cliff_delta_old <- cliff.delta(phenoage_advance ~ insomnia, data = male_old)
print(male_cliff_delta_old)

#### Female 60+ ####

female_old_boxplot <- ggplot(female_old,
                             aes(x = factor(insomnia), y = phenoage_advance,
                                 fill = factor(insomnia))) +
  geom_boxplot(outlier.shape = NA) +
  labs(x = "Insomnia", y = "Female BioAge Advance") +
  scale_fill_manual(values = c("grey", "grey")) +
  theme_classic(base_size = 12) +
  theme(title        = element_text(size = 20),
        axis.title.x = element_text(size = 22),
        axis.title.y = element_text(size = 22),
        axis.text.x  = element_text(size = 18),
        axis.text.y  = element_text(size = 18)) +
  guides(fill = FALSE) +
  scale_y_continuous(limits = c(-10, 10))

print(female_old_boxplot)
ggsave("insert_filepath_here",
       female_old_boxplot,
       width = 180, height = 120, units = "mm", dpi = 600, device = "tiff", compression = "lzw")

# W = 5014, p-value = 0.06526
female_wilcox_old <- wilcox.test(phenoage_advance ~ insomnia, data = female_old)
print(female_wilcox_old)

# delta estimate: -0.214476 (small), 95% CI: [-0.375, -0.042]
female_cliff_delta_old <- cliff.delta(phenoage_advance ~ insomnia, data = female_old)
print(female_cliff_delta_old)

