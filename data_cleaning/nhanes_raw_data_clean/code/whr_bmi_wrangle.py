"""
Created on Friday 21 June 2024

Biomarker data wrangling for NHANES 1999-2018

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

############### body metrics ##################################################

###############################################################################

#import dataframes
bmx_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/examination/BMX.XPT")
bmx_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/examination/BMX_B.XPT")
bmx_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/examination/BMX_C.XPT")
bmx_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/examination/BMX_D.XPT")
bmx_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/examination/BMX_E.XPT")
bmx_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/examination/BMX_F.XPT")
bmx_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/examination/BMX_G.XPT")
bmx_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/Examination/BMX_H.XPT")
bmx_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/Examination/BMX_I.XPT")
bmx_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/Examination/BMX_J.XPT")

#concatenate
bmx = pd.concat([bmx_1999_2000, bmx_2001_2002, bmx_2003_2004, bmx_2005_2006, bmx_2007_2008, bmx_2009_2010, bmx_2011_2012,
                 bmx_2013_2014, bmx_2015_2016, bmx_2017_2018], ignore_index = True)

# calculate waist-to-height ratio
bmx['WHR'] = bmx['BMXWAIST'] / bmx['BMXHT']

#extract columns of interest
bmx = bmx[['SEQN', 'BMXBMI', 'WHR']].dropna()

# create copy to reduce fragmentation
bmx = bmx.copy()

#Call data frame QC function
df_qc(bmx)

####
# save body metrics data frame as csv
####

bmx.to_csv(f"{CLEAN_DATA_PATH}/whr_bmi_dataframe.csv", index=False)