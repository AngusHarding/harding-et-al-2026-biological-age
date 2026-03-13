"""
Created on Friday 21 June 2024

Demographic data wrangling for NHANES 1999-2018

@author: Gus
"""

#import libraries
import pandas as pd

#import numpy as np

# === SET THESE PATHS BEFORE RUNNING ===
RAW_DATA_PATH = r"insert_filepath_here"
CLEAN_DATA_PATH = r"insert_filepath_here"
# ======================================

#####
# Create data frame quality control function to check data frames for duplicates and NaN values
#####

def df_qc(dataframe, seqn_col='SEQN'):
    """
    Performs various quality checks on a dataframe and prints a summary message.

    Args:
        dataframe (pd.DataFrame): The dataframe to be checked.
        seqn_col (str, optional): The column name for unique identifier(s). Defaults to 'SEQN'.
    """

    results = {}

    # Check for duplicates
    duplicates = dataframe.duplicated(subset=seqn_col, keep=False)
    results['duplicates'] = duplicates.sum()

    # Check for NaN values
    results['nan_counts'] = dataframe.isna().sum()

    # Generate and print summary message
    if not results['duplicates'] and not results['nan_counts'].any():
        message = "Dataframe appears clean: No duplicates or NaN values detected."
    else:
        warnings = []
        if results['duplicates']:
            warnings.append(f"{results['duplicates']} duplicate rows found")
        if results['nan_counts'].any():
            nan_cols = results['nan_counts'].index[results['nan_counts'] > 0]
            warnings.append(f"NaN values found in columns: {', '.join(nan_cols)}")
        message = "Dataframe quality check warnings:\n" + "\n".join(warnings)

    print(message)

###############################################################################

#################### wrangle demographics  ####################################

###############################################################################

#import demographic dataframes
demographic_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/demographics/DEMO.XPT")

demographic_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/demographics/DEMO_B.XPT")

demographic_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/demographics/DEMO_C.XPT")

demographic_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/demographics/DEMO_D.XPT")

demographic_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/demographics/DEMO_E.XPT")

demographic_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/demographics/DEMO_F.XPT")

demographic_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/demographics/DEMO_G.XPT")

demographic_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/demographics/DEMO_H.XPT")

demographic_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/demographics/DEMO_I.XPT")

demographic_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/demographics/DEMO_J.XPT")

#concatenate demographic dataframe
demographics = pd.concat([demographic_1999_2000, demographic_2001_2002, demographic_2003_2004, demographic_2005_2006, demographic_2007_2008, demographic_2009_2010,
                          demographic_2011_2012, demographic_2013_2014, demographic_2015_2016, demographic_2017_2018], ignore_index=True)

#select columns from demographic dataframes do not drop NaN because 'RIDEXPRG' column has many NaN as they
#didn't test children, males, post-menopausal women for pregnancy
demographics = demographics[['SEQN', 'RIAGENDR', 'RIDRETH1', 'RIDAGEYR', 'RIDEXPRG']]

# Create a copy of the DataFrame to reduce fragmentation
demographics = demographics.copy()

#Call data frame QC function: noting that 'RIDEXPRG' column has many NaN 
df_qc(demographics)

###############################################################################

##############  wrangle acute health conditions ##############################

###############################################################################

#import acute illness dataframe
acute_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/questionnaire/HSQ.XPT")

acute_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/questionnaire/HSQ_B.XPT")

acute_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/questionnaire/HSQ_C.XPT")

acute_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/questionnaire/HSQ_D.XPT")

acute_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/questionnaire/HSQ_E.XPT")

acute_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/questionnaire/HSQ_F.XPT")

acute_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/questionnaire/HSQ_G.XPT")

acute_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/questionnaire/HSQ_H.XPT")

acute_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/questionnaire/HSQ_I.XPT")

acute_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/questionnaire/HSQ_J.XPT")

#concatenate acute illness
acute = pd.concat([acute_1999_2000, acute_2001_2002, acute_2003_2004, acute_2005_2006, acute_2007_2008, acute_2009_2010, acute_2011_2012, acute_2013_2014, acute_2015_2016,
                   acute_2017_2018], ignore_index = True)

#select acute columns of interest, drop nan
acute = acute[['SEQN', 'HSQ500', 'HSQ510', 'HSQ520']].dropna()

# Create a copy of the DataFrame to reduce fragmentation
acute = acute.copy()

#Call data frame QC function
df_qc(acute)

###############################################################################

########## remove pregnant, remove acutely ill, select age range ##############

###############################################################################

#merge acute and demographic
demo_acute = demographics.merge(acute, on = 'SEQN')

# select age >= 18 years and <= 79 old into age_df
da_1 = demo_acute.loc[(demo_acute['RIDAGEYR'] >= 18) & (demo_acute['RIDAGEYR'] < 80), : ]

# remove acutely ill participants
da_2 = da_1.loc[(da_1['HSQ500'] == 2) & (da_1['HSQ510'] == 2) & (da_1['HSQ520'] == 2), : ]

# remove pregnant patients
da_3 = da_2.loc[da_2['RIDEXPRG'] != 1, : ]

#select final demographic 
demo = da_3[['SEQN', 'RIAGENDR', 'RIDAGEYR']].dropna()

# Creat e copy to reduce fragmentation
demo = demo.copy()

#Call data frame QC function
df_qc(demo)

######
# save demographics data frame
######

demo.to_csv(f"{CLEAN_DATA_PATH}/demographics_dataframe.csv", index=False)





