################################################################################

####  Menopausal Age Stratification: Cox Hazard by Sex and Age Group  ##########

################################################################################

# Libraries
library(dplyr)
library(survival)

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
# Cox proportional hazards stratified by age group (<60 vs ≥60)
# ≥60 cohort is predominantly post-menopausal
# Produces: Table 3
#####

# Create binary age groups
mort_df$age_group <- ifelse(mort_df$age < 60, "<60 years", "≥60 years")

# Fit Cox model for each age group and extract female HR vs male reference
age_comparison_results <- data.frame()

for (group in c("<60 years", "≥60 years")) {
  subset_data <- mort_df %>% filter(age_group == group)
  
  cox_model <- coxph(Surv(time_to_death, mortality_status) ~ age + sex,
                     data = subset_data)
  cox_sum <- summary(cox_model)
  
  age_comparison_results <- rbind(age_comparison_results,
                                  data.frame(
                                    age_group  = group,
                                    n_total    = nrow(subset_data),
                                    n_male     = sum(subset_data$sex == "Male"),
                                    n_female   = sum(subset_data$sex == "Female"),
                                    n_deaths   = sum(subset_data$mortality_status),
                                    female_HR  = cox_sum$conf.int["sexFemale", "exp(coef)"],
                                    lower_95   = cox_sum$conf.int["sexFemale", "lower .95"],
                                    upper_95   = cox_sum$conf.int["sexFemale", "upper .95"],
                                    p_value    = cox_sum$coefficients["sexFemale", "Pr(>|z|)"]
                                  ))
}

print(age_comparison_results)

write.csv(age_comparison_results,
          "insert_filepath_here",
          row.names = FALSE)