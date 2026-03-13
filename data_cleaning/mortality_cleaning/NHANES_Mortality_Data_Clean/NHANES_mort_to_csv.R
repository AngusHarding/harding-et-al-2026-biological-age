# *****************************************************************************************
# May 2022
#
# ** PUBLIC-USE LINKED MORTALITY FOLLOW-UP THROUGH DECEMBER 31, 2019 **
#
# The following R code can be used to read the fixed-width format ASCII public-use Linked
# Mortality Files (LMFs) from a stored location into a R data frame.  Basic frequencies
# are also produced.
#
# NOTE:   With the exception of linkage eligibility-status (ELIGSTAT), the other discrete
#         variables (e.g., MORTSTAT) are designated as integers. We provide the definitions
#         of the variable values in the comments but leave it up to the user to decide
#         whether integer or factor variables is/are preferred for their analyses.
#
# NOTE:   As some variables are survey specific, we have created two versions of the program:
#         one for NHIS and another for NHANES.
#
# *****************************************************************************************
#
# NOTE:   To download and save the public-use LMFs to your hard-drive, follow these steps:
#
# (1)     Designate a folder on your hard-drive to download the public-use LMF.  In this example,
#         the data will be saved to "C:\PUBLIC USE DATA\".
#
# (2)     To download the public-use LMF, go to the website:
#         https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/
#
#         Right-click on the desired survey link and select "Save target as...".  A "Save As"
#         screen will appear where you will need to select and input a location where to
#         save the data file on your hard drive.
#
#         Also note that the "Save as type:" box should read "DAT File (*.dat)".  This will ensure
#         that the data file is saved to your hard drive in the correct format.
#
#         In this example, the data file is saved in the folder, "C:\PUBLIC USE DATA\", and the
#         data file is saved as "<SURVEYNAME>_MORT_2019_PUBLIC.DAT".
#
# *****************************************************************************************
#
# R NOTES:
# (1)     For convenience, the user can place the name of the public-use LMF they are reading
#         in and creating as a R data frame in just two places: (1) the line beginning with
#         srvyin; and (2) the line beginning with srvyout. The resulting R data frame
#         will have the shorthand name assigned in the srvyout line.
#
# (2)     Variable labels are not provided. Please see the public-use LMF codebook for
#         this information.
#
# (3)     Variable value formats are not attached to the variables. The value formats,
#         however, are included in comment blocks in the Variable Frequencies section.
#
# *****************************************************************************************

library(readr)
library(dplyr)

# === SET THESE PATHS BEFORE RUNNING ===
RAW_DATA_PATH <- "insert_filepath_here"
CLEAN_DATA_PATH <- "insert_filepath_here"
# ======================================


################
#NHANES VERSION#
################

###
#1999-2000
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_1999_2000_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_1999_2000_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_1999_2000_MORT_has_duplicates <- any(duplicated(NHANES_1999_2000_MORT$seqn))
print(NHANES_1999_2000_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_1999_2000_MORT, file.path(CLEAN_DATA_PATH, "NHANES_1999_2000_MORT.csv"), row.names = FALSE)

###
#2001-2002
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2001_2002_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2001_2002_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2001_2002_MORT_has_duplicates <- any(duplicated(NHANES_2001_2002_MORT$seqn))
print(NHANES_2001_2002_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2001_2002_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2001_2002_MORT.csv"), row.names = FALSE)

###
#2003-2004
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2003_2004_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2003_2004_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2003_2004_MORT_has_duplicates <- any(duplicated(NHANES_2003_2004_MORT$seqn))
print(NHANES_2003_2004_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2003_2004_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2003_2004_MORT.csv"), row.names = FALSE)

###
#2005-2006
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2005_2006_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2005_2006_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2005_2006_MORT_has_duplicates <- any(duplicated(NHANES_2005_2006_MORT$seqn))
print(NHANES_2005_2006_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2005_2006_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2005_2006_MORT.csv"), row.names = FALSE)

###
#2007-2008
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2007_2008_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2007_2008_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2007_2008_MORT_has_duplicates <- any(duplicated(NHANES_2007_2008_MORT$seqn))
print(NHANES_2007_2008_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2007_2008_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2007_2008_MORT.csv"), row.names = FALSE)

###
#2009-2010
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2009_2010_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2009_2010_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2009_2010_MORT_has_duplicates <- any(duplicated(NHANES_2009_2010_MORT$seqn))
print(NHANES_2009_2010_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2009_2010_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2009_2010_MORT.csv"), row.names = FALSE)

###
#2011-2012
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2011_2012_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2011_2012_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2011_2012_MORT_has_duplicates <- any(duplicated(NHANES_2011_2012_MORT$seqn))
print(NHANES_2011_2012_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2011_2012_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2011_2012_MORT.csv"), row.names = FALSE)

###
#2013-2014
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2013_2014_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2013_2014_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2013_2014_MORT_has_duplicates <- any(duplicated(NHANES_2013_2014_MORT$seqn))
print(NHANES_2013_2014_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2013_2014_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2013_2014_MORT.csv"), row.names = FALSE)

###
#2015-2016
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2015_2016_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2015_2016_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2015_2016_MORT_has_duplicates <- any(duplicated(NHANES_2015_2016_MORT$seqn))
print(NHANES_2015_2016_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2015_2016_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2015_2016_MORT.csv"), row.names = FALSE)

###
#2017-2018
###

srvyin <- file.path(RAW_DATA_PATH, "NHANES_2017_2018_MORT_2019_PUBLIC.dat")
srvyout <- "NHANES_2017_2018_MORT" # shorthand dataset name here

# read in the fixed-width format ASCII file
dsn <- read_fwf(file=srvyin,
                col_types = "iiiiiiii",
                fwf_cols(seqn = c(1,6),
                         eligstat = c(15,15),
                         mortstat = c(16,16),
                         ucod_leading = c(17,19),
                         diabetes = c(20,20),
                         hyperten = c(21,21),
                         permth_int = c(43,45),
                         permth_exm = c(46,48)
                ),
                na = c("", ".")
)

# Re-name the dataset, DSN, to the short survey name then remove other R objects
assign(paste0(srvyout), dsn)
rm(dsn, srvyin, srvyout)

#check for duplicate rows using SEQN as identifier
NHANES_2017_2018_MORT_has_duplicates <- any(duplicated(NHANES_2017_2018_MORT$seqn))
print(NHANES_2017_2018_MORT_has_duplicates)

#save dataframe as csv file
#write.csv(NHANES_2017_2018_MORT, file.path(CLEAN_DATA_PATH, "NHANES_2017_2018_MORT.csv"), row.names = FALSE)

####
#concatenate dataframes
####

# Vector of data frame names
dataframe_names <- c("NHANES_1999_2000_MORT", "NHANES_2001_2002_MORT", "NHANES_2003_2004_MORT",
                     "NHANES_2005_2006_MORT", "NHANES_2007_2008_MORT", "NHANES_2009_2010_MORT",
                     "NHANES_2011_2012_MORT", "NHANES_2013_2014_MORT", "NHANES_2015_2016_MORT",
                     "NHANES_2017_2018_MORT")

# Get the list of data frames from their names
dataframe_list <- mget(dataframe_names)

# Concatenate all data frames in the list
mortality_all <- do.call(rbind, dataframe_list)

#check for duplicate rows using seqn as identifier
mortality_all_has_duplicates <- any(duplicated(mortality_all$seqn))
print(mortality_all_has_duplicates)
sum(is.na(mortality_all$seqn))

### Inspect concatenated dataframe ###

# Structure and contents of data
str(mortality_all)

# Variable frequencies

#ELIGSTAT: Eligibility Status for Mortality Follow-up
table(mortality_all$eligstat)
#1 = "Eligible"
#2 = "Under age 18, not available for public release"
#3 = "Ineligible"

#MORTSTAT: Final Mortality Status
table(mortality_all$mortstat, useNA="ifany")
# 0 = Assumed alive
# 1 = Assumed deceased
# <NA> = Ineligible or under age 18

#UCOD_LEADING: Underlying Cause of Death: Recode
table(mortality_all$ucod_leading, useNA="ifany")
# 1 = Diseases of heart (I00-I09, I11, I13, I20-I51)
# 2 = Malignant neoplasms (C00-C97)
# 3 = Chronic lower respiratory diseases (J40-J47)
# 4 = Accidents (unintentional injuries) (V01-X59, Y85-Y86)
# 5 = Cerebrovascular diseases (I60-I69)
# 6 = Alzheimer's disease (G30)
# 7 = Diabetes mellitus (E10-E14)
# 8 = Influenza and pneumonia (J09-J18)
# 9 = Nephritis, nephrotic syndrome and nephrosis (N00-N07, N17-N19, N25-N27)
# 10 = All other causes (residual)
# <NA> = Ineligible, under age 18, assumed alive, or no cause of death data available

#DIABETES: Diabetes Flag from Multiple Cause of Death (MCOD)
table(mortality_all$diabetes, useNA="ifany")
# 0 = No - Condition not listed as a multiple cause of death
# 1 = Yes - Condition listed as a multiple cause of death
# <NA> = Assumed alive, under age 18, ineligible for mortality follow-up, or MCOD not available

#HYPERTEN: Hypertension Flag from Multiple Cause of Death (MCOD)
table(mortality_all$hyperten, useNA="ifany")
# 0 = No - Condition not listed as a multiple cause of death
# 1 = Yes - Condition listed as a multiple cause of death
# <NA> = Assumed alive, under age 18, ineligible for mortality follow-up, or MCOD not available

###
# clean mortality_all data frame
###

### select all eligible participants
mort_eligible <- mortality_all[mortality_all$eligstat == 1, ]
table(mort_eligible$eligstat, useNA="ifany")

#check for duplicates
mort_eligible_has_duplicates <- any(duplicated(mort_eligible$seqn))
print(mort_eligible_has_duplicates)
sum(is.na(mort_eligible$seqn))

#### Remove accidental deaths ####

# first, recode NA values to stop them screwing with the selection and creating duplicates!
mort_eligible$ucod_leading[is.na(mort_eligible$ucod_leading)] <- 11

# Now remove rows where ucod_leading is 4 (accidental deaths)
mort_disease <- mort_eligible[mort_eligible$ucod_leading != 4, ]

# Re-check for duplicates
mort_disease_has_duplicates <- any(duplicated(mort_disease$seqn))
print(mort_disease_has_duplicates)

# Re-check for NA values in seqn
sum(is.na(mort_disease$seqn))

#extract columns of interest i.e., seqn and mortstat
mortality_1999_2018 <- mort_disease[, c('seqn', 'mortstat', "permth_int")]

#change seqn to SEQN
colnames(mortality_1999_2018)[colnames(mortality_1999_2018) == "seqn"] <- "SEQN"

#check for duplicate rows using SEQN as identifier one last time....
mortality_1999_2018_has_duplicates <- any(duplicated(mortality_1999_2018$SEQN))
print(mortality_1999_2018_has_duplicates)

#check for NA
has_NA <- any(is.na(mortality_1999_2018))
print(has_NA)

#save mortality data frame
write.csv(mortality_1999_2018, file.path(CLEAN_DATA_PATH, "mortality_1999_2018_clean.csv"), row.names=FALSE)
