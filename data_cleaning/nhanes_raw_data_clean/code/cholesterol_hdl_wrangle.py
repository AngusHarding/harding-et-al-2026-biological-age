"""
Created on Friday 21 June 2024

Cholesterol & LDL data wrangling for NHANES 1999-2018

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

######################  Cholesterol - Total & HDL   ###########################

###############################################################################

###
# 1999-2004
###

# 1999-2000 import, select, rename
chol_hdl_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB13.XPT")
chol_hdl_1999_2000 = chol_hdl_1999_2000[['SEQN', 'LBXTC', 'LBDHDL']]
chol_hdl_1999_2000.rename(columns = {'LBDHDL' : 'LBDHDD'}, inplace = True)

# 2001-2002 import, select, rename
chol_hdl_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L13_B.XPT")
chol_hdl_2001_2002 = chol_hdl_2001_2002[['SEQN', 'LBXTC', 'LBDHDL']]
chol_hdl_2001_2002.rename(columns = {'LBDHDL' : 'LBDHDD'}, inplace = True)

# 2003-2004 import, select
chol_hdl_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L13_C.XPT")
chol_hdl_2003_2004 = chol_hdl_2003_2004[['SEQN', 'LBXTC', 'LBXHDD']]
chol_hdl_2003_2004.rename(columns = {'LBXHDD' : 'LBDHDD'}, inplace = True)

# 2005-2006 import, merge and select
hdl_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/HDL_D.XPT")
chol_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/TCHOL_D.XPT")
chol_hdl_2005_2006 = chol_2005_2006.merge(hdl_2005_2006, on = 'SEQN', how = 'inner')
chol_hdl_2005_2006 = chol_hdl_2005_2006[['SEQN', 'LBXTC', 'LBDHDD']]

# 2007-2008 import, merge, and select
chol_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/TCHOL_E.XPT")
hdl_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/HDL_E.XPT")
chol_hdl_2007_2008 = chol_2007_2008.merge(hdl_2007_2008, on = 'SEQN', how = 'inner')
chol_hdl_2007_2008 = chol_hdl_2007_2008[['SEQN', 'LBXTC', 'LBDHDD']]

# 2009-2010 import, merge, and select
chol_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/TCHOL_F.XPT")
hdl_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/HDL_F.XPT")
chol_hdl_2009_2010 = chol_2009_2010.merge(hdl_2009_2010, on = 'SEQN', how = 'inner')
chol_hdl_2009_2010 = chol_hdl_2009_2010[['SEQN', 'LBXTC', 'LBDHDD']]

#2011-2012 import, merge, and select
chol_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/TCHOL_G.XPT")
hdl_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/HDL_G.XPT")
chol_hdl_2011_2012 = chol_2011_2012.merge(hdl_2011_2012, on = 'SEQN', how = 'inner')
chol_hdl_2011_2012 = chol_hdl_2011_2012[['SEQN', 'LBXTC', 'LBDHDD']]

#2013-2014 import, merge, and select
chol_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/TCHOL_H.XPT")
hdl_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/HDL_H.XPT")
chol_hdl_2013_2014 = chol_2013_2014.merge(hdl_2013_2014, on = 'SEQN', how = 'inner')
chol_hdl_2013_2014 = chol_hdl_2013_2014[['SEQN', 'LBXTC', 'LBDHDD']]

#2015-2016 import, merge, and select
chol_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/TCHOL_I.XPT")
hdl_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/HDL_I.XPT")
chol_hdl_2015_2016 = chol_2015_2016.merge(hdl_2015_2016, on = 'SEQN', how = 'inner')
chol_hdl_2015_2016 = chol_hdl_2015_2016[['SEQN', 'LBXTC', 'LBDHDD']]

# 2017-2018 import, merge, and select
chol_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/TCHOL_J.XPT")
hdl_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/HDL_J.XPT")
chol_hdl_2017_2018 = chol_2017_2018.merge(hdl_2017_2018, on = 'SEQN', how = 'inner')
chol_hdl_2017_2018 = chol_hdl_2017_2018[['SEQN', 'LBXTC', 'LBDHDD']]

####
# concatenate
####

hdl_cholesterol = pd.concat([chol_hdl_1999_2000, chol_hdl_2001_2002, chol_hdl_2003_2004,
                             chol_hdl_2005_2006, chol_hdl_2007_2008, chol_hdl_2009_2010,
                             chol_hdl_2011_2012, chol_hdl_2013_2014, chol_hdl_2015_2016,
                             chol_hdl_2017_2018])

# create copy to reduce fragmentation
hdl_cholesterol = hdl_cholesterol.copy()

#remove NaN
hdl_cholesterol.dropna(inplace = True)

df_qc(hdl_cholesterol)

####
# save cholesterol & HDL data frame as csv
####

hdl_cholesterol.to_csv(f"{CLEAN_DATA_PATH}/hdl_cholesterol_dataframe.csv", index=False)




