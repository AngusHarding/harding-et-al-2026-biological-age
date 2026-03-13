#####################

#### Physical Activity

#Total physical activity MET-minutes/week ( = the sum of the total MET minutes of activity computed for each setting)

#A population's physical activity (or inactivity) can be described in different ways.
#The two most common ways are
#(1) to estimate a population's mean or median physical activity using a
#continuous indicator such as MET-minutes per week or time spent in
#physical activity, and
#(2) to classify a certain percentage of a population as 'inactive' or
#'insufficiently active' by setting up a cut-point for a specific amount of
#physical activity.

######  Equation:  #####
#Total Physical Activity MET-minutes/week = [(P2 * P3 * 8) + (P5 * P6 * 4) + (P8 * P9 * 4) + (P11 * P12 * 8) + (P14 * P15* 4)]

#Total Physical Activity MET-minutes/week = [(PAQ610 * PAD615 * 8) + (PAQ625 * PAD630 * 4) + (PAQ640 * PAD645 * 4) + (PAQ655 * PAD660 * 8) + (PAQ670 * PAD675* 4)]

# Question/Column 

### Vigorous work activity: Met score = 8 ###
# PAQ605 - Vigorous work activity 1 = Yes 2 = No
# PAQ610 - Days vigorous work 1-7
# PAD615 - Minutes vigorous-intensity work

### Moderate Work Activity: Met Score = 4 ###
# PAQ620 - Moderate work activity 1 = Yes 2 = No
# PAQ625 - Number of days moderate work 1-7
# PAD630 - Minutes moderate-intensity work 10 - 1440

### Walk or Bicycle to Work Met Score = 4 ###
# PAQ635 - Walk or bicycle 1 = Yes 2 = No
# PAQ640 - Number of days walk or bicycle 1-7
# PAD645 - Minutes walk/bicycle for transportation

### Vigorous recreational activities Met Score = 8 ###
# PAQ650 - Vigorous recreational activities 1 = Yes 2 = No
# PAQ655 - Days vigorous recreational activities 1-7
# PAD660 - Minutes vigorous recreational activities 10 to 990

### PAQ665 - Moderate recreational activities Met Score = 4
# PAQ665 - Moderate recreational activities 1 = Yes 2 = No
# PAQ670 - Days moderate recreational activities 1-7
# PAD675 - Minutes moderate recreational activities 10 - 720

#####################

#install.packages("haven")

library(haven)
library(tidyverse)

# === SET THESE PATHS BEFORE RUNNING ===
RAW_DATA_PATH <- "insert_filepath_here"
CLEAN_DATA_PATH <- "insert_filepath_here"
# ======================================

# Read the .XPT files

PA_2007_2008 <- read_xpt(file.path(RAW_DATA_PATH, "2007-2008", "questionnaire", "PAQ_E.XPT"))

PA_2009_2010 <- read_xpt(file.path(RAW_DATA_PATH, "2009-2010", "questionnaire", "PAQ_F.XPT"))

PA_2011_2012 <- read_xpt(file.path(RAW_DATA_PATH, "2011-2012", "questionnaire", "PAQ_G.XPT"))

PA_2013_2014 <- read_xpt(file.path(RAW_DATA_PATH, "2013-2014", "questionnaire", "PAQ_H.XPT"))

PA_2015_2016 <- read_xpt(file.path(RAW_DATA_PATH, "2015-2016", "questionnaire", "PAQ_I.XPT"))

PA_2017_2018 <- read_xpt(file.path(RAW_DATA_PATH, "2017-2018", "questionnaire", "PAQ_J.XPT"))

# concatenate dataframes

# create data frame list
df_list <- list(PA_2007_2008,
                PA_2009_2010,
                PA_2011_2012,
                PA_2013_2014,
                PA_2015_2016,
                PA_2017_2018)

# create column vector
select_columns <- c("SEQN",
                    "PAQ605", #- Vigorous work activity
                    "PAQ610", #- Days vigorous work
                    "PAD615", #- Minutes vigorous-intensity work
                    "PAQ620", #- Moderate work activity
                    "PAQ625", #- Number of days moderate work
                    "PAD630", #- Minutes moderate-intensity work
                    "PAQ635", #- Walk or bicycle
                    "PAQ640", #- Number of days walk or bicycle
                    "PAD645", #- Minutes walk/bicycle for transportation
                    "PAQ650", #- Vigorous recreational activities
                    "PAQ655", #- Days vigorous recreational activities
                    "PAD660", #- Minutes vigorous recreational activities
                    "PAQ665", #- Moderate recreational activities
                    "PAQ670", #- Days moderate recreational activities
                    "PAD675", #- Minutes moderate recreational activities
                    "PAD680" #- Minutes sedentary activity
)

# Initialize an empty list to store the processed data frames
processed_df_list <- list()

# Loop through the list and select the required columns
for (i in seq_along(df_list)) {
  processed_df_list[[i]] <- df_list[[i]] %>%
    select(all_of(select_columns))
}

# Combine all the data frames into one using rbind
physical_activity <- do.call(rbind, processed_df_list)

# Filter data frame to select for responders who answered 1 (yes) or 2 (no)
pa_df <- physical_activity %>%
  filter(PAQ605 <= 2 & PAQ620 <= 2 & PAQ635 <= 2 & PAQ650 <= 2 & PAQ665 <= 2)

# Replace all NA values with 0 in the entire data frame: responders who answered No skipped and have NA values, need to replace with 0 to indicate 0 minutes
pa_df[is.na(pa_df)] <- 0

# calculate met score
# Total Physical Activity MET-minutes/week = [(PAQ610 * PAD615 * 8) + (PAQ625 * PAD630 * 4) + (PAQ640 * PAD645 * 4) + (PAQ655 * PAD660 * 8) + (PAQ670 * PAD675* 4)]
pa_df$met_minutes_week <- 
  (pa_df$PAQ610 * pa_df$PAD615 * 8) +
  (pa_df$PAQ625 * pa_df$PAD630 * 4) +
  (pa_df$PAQ640 * pa_df$PAD645 * 4) +
  (pa_df$PAQ655 * pa_df$PAD660 * 8) +
  (pa_df$PAQ670 * pa_df$PAD675* 4)

# density plot of met_minutes_week
ggplot(pa_df, aes(x = met_minutes_week)) +
  geom_density(fill = "blue", alpha = 0.5) +
  labs(title = "Density Plot of Met Minutes/Week",
       x = "Met Minutes/Week",
       y = "Density") +
  theme_minimal()

# trim outliers
trimmed_pa_df <- pa_df %>%
  filter(met_minutes_week <= 10000)

# density plot of met_minutes_week
ggplot(trimmed_pa_df, aes(x = met_minutes_week)) +
  geom_density(fill = "blue", alpha = 0.5) +
  labs(title = "Density Plot of Met Minutes/Week",
       x = "Met Minutes/Week",
       y = "Density") +
  theme_minimal()

# save physical activity data frame
write.csv(trimmed_pa_df,
          file.path(CLEAN_DATA_PATH, "physical_activity.csv"),
          row.names = FALSE)





