
"""
Created on Friday 21 June 2024

LDL & Triglycerides data wrangling for NHANES 1999-2018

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

############   Cholesterol - LDL & Triglycerides    ###########################

###############################################################################

# import and extract 1999-2000
ldl_triglyc_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB13AM.XPT")
ldl_triglyc_1999_2000 = ldl_triglyc_1999_2000[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2001-2002
ldl_triglyc_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L13AM_B.XPT")
ldl_triglyc_2001_2002 = ldl_triglyc_2001_2002[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2003-2004
ldl_triglyc_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L13AM_C.XPT")
ldl_triglyc_2003_2004 = ldl_triglyc_2003_2004[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2005-2006
ldl_triglyc_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/TRIGLY_D.XPT")
ldl_triglyc_2005_2006 = ldl_triglyc_2005_2006[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2007-2008
ldl_triglyc_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/TRIGLY_E.XPT")
ldl_triglyc_2007_2008 = ldl_triglyc_2007_2008[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2009-2010
ldl_triglyc_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/TRIGLY_F.XPT")
ldl_triglyc_2009_2010 = ldl_triglyc_2009_2010[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2011-2012
ldl_triglyc_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/TRIGLY_G.XPT")
ldl_triglyc_2011_2012 = ldl_triglyc_2011_2012[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2013-2014
ldl_triglyc_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/TRIGLY_H.XPT")
ldl_triglyc_2013_2014 = ldl_triglyc_2013_2014[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extract 2015-2016
ldl_triglyc_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/TRIGLY_I.XPT")
ldl_triglyc_2015_2016 = ldl_triglyc_2015_2016[['SEQN', 'LBXTR',  'LBDLDL']]

#import and extracrt 2017-2018
ldl_triglyc_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/TRIGLY_J.XPT")
ldl_triglyc_2017_2018 = ldl_triglyc_2017_2018[['SEQN', 'LBXTR',  'LBDLDL']]


#concatenate data frames
ldl_triglycerides = pd.concat([ldl_triglyc_1999_2000, ldl_triglyc_2001_2002, ldl_triglyc_2003_2004,
                               ldl_triglyc_2005_2006, ldl_triglyc_2007_2008, ldl_triglyc_2009_2010,
                               ldl_triglyc_2011_2012, ldl_triglyc_2013_2014, ldl_triglyc_2015_2016,
                               ldl_triglyc_2017_2018])
#drop NaN
ldl_triglycerides.dropna(inplace = True)

#qc test
df_qc(ldl_triglycerides)

#####
# save ldl & triglycerides data as csv file
#####

ldl_triglycerides.to_csv(f"{CLEAN_DATA_PATH}/ldl_triglycerides_dataframe.csv", index=False)