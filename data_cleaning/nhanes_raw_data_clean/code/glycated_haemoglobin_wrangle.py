
"""
Created on Friday 21 June 2024

Glycated Haemoglobin data wrangling for NHANES 1999-2018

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

################ glycated haemoglobin #########################################

###############################################################################

'''
Analytic note for analysis of Hemoglobin A1c (Glycohemoglobin) data for 1999-2010:

Removal of cross-over regression to compare Hemoglobin A1c data from 2005-2006 to 2003-2004:
The recommendation to use the Hemoglobin A1c (Glycohemoglobin) cross-over study regression equation to compare 2005-2006
(GHB_D) data to 2003-2004 (GHB_C) data has been withdrawn. Analyses of Hemoglobin A1c, including trend analysis, should
use the original data without the use of the cross-over regression. A correction to the documentation for 2005-2006 (GHB_D)
removing this cross-over regression equation was posted on the NHANES web site in November 2011.

Re-Release of 2007-2010 Hemoglobin A1c data:

Hemoglobin A1c results for 2007-2008 (GHB_E) and 2009-2010 (GHB_F) were temporarily withdrawn in November 2011 to evaluate a
shift to the right (increased values) in the distribution of Hemoglobin A1c in 2007-2010 compared to 1999-2006. After careful
evaluation of participant data, laboratory quality control data and non-NHANES A1c studies, a cause for this shift in the distribution
of Hemoglobin A1c could not be identified. Therefore, the Hemoglobin A1c data for 2007-2008 (GHB_E) and 2009-2010 (GHB_F) were
re-released in March 2012 without changes to the data. The user will need to carefully consider the information presented in this
analytic note when analyzing Hemoglobin A1c data from 1999-2010.

'''

# import data frames

ghg_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB10.XPT")

ghg_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L10_B.XPT")

ghg_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L10_C.XPT")

ghg_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/GHB_D.XPT")

ghg_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/GHB_E.XPT")

ghg_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/GHB_F.XPT")

ghg_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/GHB_G.XPT")

ghg_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/GHB_H.XPT")

ghg_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/GHB_I.XPT")

ghg_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/GHB_J.XPT")

#concatenate note: these data frames only have two columns ['SEQN', 'LBXGH'] so don't need to column select!
glycohaemoglobin = pd.concat([ghg_1999_2000, ghg_2001_2002, ghg_2003_2004, ghg_2005_2006, ghg_2007_2008, ghg_2009_2010, ghg_2011_2012,
                              ghg_2013_2014, ghg_2015_2016, ghg_2017_2018], ignore_index = True)

#drop NaN
glycohaemoglobin.dropna(inplace = True)

# create a data fram copy to reduce fragmentation
glycohaemoglobin = glycohaemoglobin.copy()

#Call data frame QC function
df_qc(glycohaemoglobin)

######
# save data frame as csv file
######

glycohaemoglobin.to_csv(f"{CLEAN_DATA_PATH}/glycated_haemoglobin.csv", index=False)