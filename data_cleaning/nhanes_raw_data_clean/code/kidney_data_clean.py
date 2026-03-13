"""
Created on Friday 21 June 2024

Kidney data wrangling for NHANES 1999-2018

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

#####################  Data Import  ###########################################

###############################################################################

kidney_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/questionnaire/KIQ.XPT")
kidney_1999_2000 = kidney_1999_2000[['SEQN', 'KIQ020']].dropna()
kidney_1999_2000.rename(columns={'KIQ020': 'KIQ022'}, inplace=True)

kidney_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/questionnaire/KIQ_U_B.XPT")
kidney_2001_2002 = kidney_2001_2002[['SEQN', 'KIQ022']].dropna()

kidney_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/questionnaire/KIQ_U_C.XPT")
kidney_2003_2004 = kidney_2003_2004[['SEQN', 'KIQ022']].dropna()

kidney_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/questionnaire/KIQ_U_D.XPT")
kidney_2005_2006 = kidney_2005_2006[['SEQN', 'KIQ022']].dropna()

kidney_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/questionnaire/KIQ_U_E.XPT")
kidney_2007_2008 = kidney_2007_2008[['SEQN', 'KIQ022']].dropna()

kidney_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/questionnaire/KIQ_U_F.XPT")
kidney_2009_2010 = kidney_2009_2010[['SEQN', 'KIQ022']].dropna()

kidney_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/questionnaire/KIQ_U_G.XPT")
kidney_2011_2012 = kidney_2011_2012[['SEQN', 'KIQ022']].dropna()

kidney_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/questionnaire/KIQ_U_H.XPT")
kidney_2013_2014 = kidney_2013_2014[['SEQN', 'KIQ022']].dropna()

kidney_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/questionnaire/KIQ_U_I.XPT")
kidney_2015_2016 = kidney_2015_2016[['SEQN', 'KIQ022']].dropna()

kidney_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/questionnaire/KIQ_U_J.XPT")
kidney_2017_2018 = kidney_2017_2018[['SEQN', 'KIQ022']].dropna()

#####  concatenate data frames, rename column, transform into 1 = Yes 0 = No and drop others  #####

# concatenate
kidney = pd.concat([kidney_1999_2000,
                    kidney_2001_2002,
                    kidney_2003_2004,
                    kidney_2005_2006,
                    kidney_2007_2008,
                    kidney_2009_2010,
                    kidney_2011_2012,
                    kidney_2013_2014,
                    kidney_2015_2016,
                    kidney_2017_2018])

# rename
kidney.rename(columns={'KIQ022': 'kidney_fail'}, inplace=True)

# drop non yes-no answers (1 = Yes, 2 = No)
# Filter the DataFrame to keep rows where kidney_fail <= 2
kidney = kidney[kidney['kidney_fail'] <= 2]

# conver No (2) to zero
kidney['kidney_fail'].replace(2, 0, inplace=True)

# check data quality
df_qc(kidney)

kidney.head(20)

# save csv file
kidney.to_csv(f"{CLEAN_DATA_PATH}/kidney_health.csv", index=False)





