"""
Created on Friday 21 June 2024

Urine Albumin and Creatine data wrangling for NHANES 1999-2018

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

################       Albumin & Creatinine - Urine   #########################

###############################################################################

'''
One variable was created in this data file. The variable URDACT (urine albumin/creatinine ratio) was created using the following formula:

URDACT = URXUMA/URXUCR x 100, round to .01

'''

#import urine data frames
urine_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB16.XPT")

urine_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L16_B.XPT")

urine_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L16_C.XPT")

urine_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/ALB_CR_D.XPT")

urine_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/ALB_CR_E.XPT")

urine_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/ALB_CR_F.XPT")

urine_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/ALB_CR_G.XPT")

urine_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/ALB_CR_H.XPT")

urine_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/ALB_CR_I.XPT")

urine_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/ALB_CR_J.XPT")

# concatenate 

urine = pd.concat([urine_1999_2000, urine_2001_2002, urine_2003_2004, urine_2005_2006,
             urine_2007_2008, urine_2009_2010, urine_2011_2012, urine_2013_2014,
             urine_2015_2016, urine_2017_2018], ignore_index = True)

#extract columns
urine = urine[['SEQN', 'URXUMS', 'URXUCR']]

# drop NaN
urine.dropna(inplace=True)

'''
albumin to creatine ratio = URXUMS: albumin concentration (mg/L) divided by URXUCR: Creatinine, urine (mg/dL) * 100
'''

#calculate albumin to creatine ratio
urine['Alb_Cr'] = (urine['URXUMS'] / (urine['URXUCR'])) * 100

# Create a copy of the DataFrame to reduce fragmentation
urine = urine.copy()

#Call data frame QC function
df_qc(urine)

#####
# save dataframe to csv file
#####

urine.to_csv(f"{CLEAN_DATA_PATH}/urine_albumin_creatine_dataframe.csv", index=False)