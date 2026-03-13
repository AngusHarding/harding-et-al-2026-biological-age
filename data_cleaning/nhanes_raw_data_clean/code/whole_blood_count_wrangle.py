"""
Created on Friday 21 June 2024

Whole Blood Cell Count data wrangling for NHANES 1999-2018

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

############## whole blood count wrangle ######################################

###############################################################################

#import data
wbc_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB25.XPT")

wbc_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L25_B.XPT")

wbc_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L25_C.XPT")

wbc_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/CBC_D.XPT")

wbc_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/CBC_E.XPT")

wbc_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/CBC_F.XPT")

wbc_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/CBC_G.XPT")

wbc_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/CBC_H.XPT")

wbc_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/CBC_I.XPT")

wbc_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/CBC_J.XPT")

#extract columns of interest
wbc_lst = ['SEQN', 'LBXWBCSI', 'LBDLYMNO', 'LBDMONO', 'LBDNENO', 'LBDEONO', 'LBDBANO', 'LBXRBCSI', 'LBXHGB',
           'LBXHCT', 'LBXMCVSI', 'LBXMCHSI', 'LBXMC', 'LBXRDW', 'LBXPLTSI', 'LBXMPSI']

wbc_1999_2000 = wbc_1999_2000[wbc_lst].dropna()

wbc_2001_2002 = wbc_2001_2002[wbc_lst].dropna()
wbc_2003_2004 = wbc_2003_2004[wbc_lst].dropna()
wbc_2005_2006 = wbc_2005_2006[wbc_lst].dropna()
wbc_2007_2008 = wbc_2007_2008[wbc_lst].dropna()
wbc_2009_2010 = wbc_2009_2010[wbc_lst].dropna()
wbc_2011_2012 = wbc_2011_2012[wbc_lst].dropna()
wbc_2013_2014 = wbc_2013_2014[wbc_lst].dropna()
wbc_2015_2016 = wbc_2015_2016[wbc_lst].dropna()
wbc_2017_2018 = wbc_2017_2018[wbc_lst].dropna()

wbc = pd.concat([wbc_1999_2000, wbc_2001_2002, wbc_2003_2004, wbc_2005_2006,
                 wbc_2007_2008, wbc_2009_2010, wbc_2011_2012, wbc_2013_2014,
                 wbc_2015_2016, wbc_2017_2018], ignore_index = True)

# Create a copy of the DataFrame to reduce fragmentation
wbc = wbc.copy()

#Call data frame QC function
df_qc(wbc)

#######
# Calculate Metrics from Whole Blood Count
#######

# Calculate simple inflammatory indices: NLR, PLR, LMR, MLR, SII, SIRI
wbc['NLR'] = wbc['LBDNENO'] / wbc['LBDLYMNO']
wbc['NPR'] = wbc['LBDNENO'] / wbc['LBXPLTSI']
wbc['PLR'] = wbc['LBXPLTSI'] / wbc['LBDLYMNO']
wbc['LMR'] = wbc['LBDLYMNO'] / wbc['LBDMONO']
wbc['MLR'] = wbc['LBDMONO'] / wbc['LBDLYMNO']
wbc['SII'] = (wbc['LBXPLTSI'] * wbc['LBDNENO']) / wbc['LBDLYMNO']
wbc['SIRI'] = (wbc['LBDNENO'] * wbc['LBDMONO']) / wbc['LBDLYMNO']

#Plateletcrit (PCT): Platelet count x Mean platelet volume / 10,000 LBXPLTSI - Platelet count (1000 cells/uL) LBXMPSI - Mean platelet volume (fL)
wbc['PCT'] = (wbc['LBXPLTSI'] * wbc['LBXMPSI'])/10000

#####
# Save whole blood cell count as csv file
#####

wbc.to_csv(f"{CLEAN_DATA_PATH}/whole_blood_count_dataframe.csv", index=False)

