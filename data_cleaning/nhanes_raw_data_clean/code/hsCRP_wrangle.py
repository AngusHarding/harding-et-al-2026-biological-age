
"""
Created on Friday 21 June 2024

hsCRP data wrangling for NHANES 1999-2018

@author: Gus
"""

#import libraries
import pandas as pd

import numpy as np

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

########################  C-reactive Protein  #################################

###############################################################################

#Import CRP dataframes
crp_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB11.XPT")

crp_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L11_B.XPT")

crp_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L11_C.XPT")

crp_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/CRP_D.XPT")

crp_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/CRP_E.XPT")

crp_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/CRP_F.XPT")

crp_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/HSCRP_I.XPT")

crp_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/HSCRP_J.XPT")

#select columns of interest
crp_1999_2000 = crp_1999_2000[['SEQN', 'LBXCRP']].dropna()

crp_2001_2002 = crp_2001_2002[['SEQN', 'LBXCRP']].dropna()

crp_2003_2004 = crp_2003_2004[['SEQN', 'LBXCRP']].dropna()

crp_2015_2016.drop(['LBDHRPLC'], axis = 1, inplace = True)

crp_2015_2016.dropna(inplace = True)

crp_2017_2018.drop(['LBDHRPLC'], axis = 1, inplace = True)

crp_2017_2018.dropna(inplace = True)

#CRP concatenation
crp = pd.concat([crp_1999_2000, crp_2001_2002, crp_2003_2004, crp_2005_2006, crp_2007_2008, crp_2009_2010], ignore_index = True)

#convert CRP to hs-CRP
crp['LBXHSCRP'] = crp['LBXCRP'] * 10

#drop CRP column
crp.drop(['LBXCRP'], axis = 1, inplace = True)


"""

repeat for 2015-2018!!

"""

#CRP concatenation
crp = pd.concat([crp, crp_2015_2016, crp_2017_2018], ignore_index = True)

#replace null values with np.nan
crp.fillna(value=np.nan, inplace = True)

#drop NaN
crp.dropna(axis = 0, how = 'any', inplace = True)

# create a data frame copy to reduce fragmentation
crp = crp.copy()

#call QC function
df_qc(crp)

#####
# save CRP dataframe as csv file
#####

crp.to_csv(f"{CLEAN_DATA_PATH}/hsCRP_dataframe.csv", index=False)






