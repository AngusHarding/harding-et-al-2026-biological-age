"""
Created on Friday 21 June 2024

db data wrangling for NHANES 1999-2018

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

db_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/questionnaire/DIQ.XPT")
db_1999_2000 = db_1999_2000[['SEQN', 'DIQ010']].dropna()

db_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/questionnaire/DIQ_B.XPT")
db_2001_2002 = db_2001_2002[['SEQN', 'DIQ010']].dropna()

db_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/questionnaire/DIQ_C.XPT")
db_2003_2004 = db_2003_2004[['SEQN', 'DIQ010']].dropna()

db_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/questionnaire/DIQ_D.XPT")
db_2005_2006 = db_2005_2006[['SEQN', 'DIQ010']].dropna()

db_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/questionnaire/DIQ_E.XPT")
db_2007_2008 = db_2007_2008[['SEQN', 'DIQ010']].dropna()

db_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/questionnaire/DIQ_F.XPT")
db_2009_2010 = db_2009_2010[['SEQN', 'DIQ010']].dropna()

db_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/questionnaire/DIQ_G.XPT")
db_2011_2012 = db_2011_2012[['SEQN', 'DIQ010']].dropna()

db_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/questionnaire/DIQ_H.XPT")
db_2013_2014 = db_2013_2014[['SEQN', 'DIQ010']].dropna()

db_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/questionnaire/DIQ_I.XPT")
db_2015_2016 = db_2015_2016[['SEQN', 'DIQ010']].dropna()

db_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/questionnaire/DIQ_J.XPT")
db_2017_2018 = db_2017_2018[['SEQN', 'DIQ010']].dropna()

#####  concatenate data frames, rename column, transform into 1 = Yes 0 = No and drop others  #####

# concatenate
db = pd.concat([db_1999_2000,
                    db_2001_2002,
                    db_2003_2004,
                    db_2005_2006,
                    db_2007_2008,
                    db_2009_2010,
                    db_2011_2012,
                    db_2013_2014,
                    db_2015_2016,
                    db_2017_2018])

# rename
db.rename(columns={'DIQ010': 'diabetes'}, inplace=True)

# drop non yes-no answers (1 = Yes, 2 = No)
# Filter the DataFrame to keep rows where diabetes <= 2
db = db[db['diabetes'] <= 2]

# conver No (2) to zero
db['diabetes'].replace(2, 0, inplace=True)

# check data quality
df_qc(db)

db.head(20)

# save csv file
db.to_csv(f"{CLEAN_DATA_PATH}/diabetes.csv", index=False)





