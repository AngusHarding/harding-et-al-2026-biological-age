"""
Created on Friday 21 June 2024

Folate data wrangling for NHANES 1999-2018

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

#####################  folate  ################################################

###############################################################################

sf_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB06.XPT")

sf_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L06_B.XPT")

sf_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L06NB_C.XPT")

sf_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/FOLATE_D.XPT")

sf_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/FOLATE_E.XPT")

sf_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/FOLATE_F.XPT")

sf_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/FOLATE_G.XPT")

sf_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/FOLATE_H.XPT")

sf_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/FOLATE_I.XPT")

sf_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/FOLATE_J.XPT")

'''
Red Blood Cell Folate - Comparison of 2007-2008 and 1999-2006 Data

Forward regression of 1999-2006 BR results (nmol/L) to match 2007-2008 MA results (nmol/L):

Since the Fazili crossover study presents WBF data rather than RBC folate data, it is necessary to first
convert RBC folate data to WBF data before applying any regression equation to make the data sets comparable.

The following algorithm is recommended:
1) Convert the 1999-2006 BR RBC folate (RBF, nmol/L) to whole-blood folate (WBF, nmol/L) using the hematocrit (HCT, %)
    and the BR serum folate (FOL, nmol/L) in the following equation:

WBF = (RBF * HCT/100) + FOL * [1.0 - (HCT/100)]

The hematocrit can be obtained from the NHANES hematology files containing the complete blood count.

2) Apply the following forward linear regression to obtain an adjusted WBF (WBFadjusted) using WBF from step 1 to match the 2007-2008 MA WBF:

WBFadjusted = 10**[0.2204 + (1.017 * Log10WBF)]

3) Convert the 1999-2006 BR serum folate (FOL, nmol/L) results to 2007-2008 equivalent values to match the MA serum folate (FOLadjusted, nmol/L) results using the forward fractional polynomial regression equation specified in the analytic note on serum folate:

FOLadjusted = 10**(0.0188 * X3 – 2.7109 * X-1/2 + 3.8276), where X = Log10FOL

4) Calculate RBFadjusted by using WBFadjusted (from step 2) and FOLadjusted (from step 3):

RBFadjusted = {WBFadjusted – [FOLadjusted * (1.0 - (HCT/100))]} / (HCT/100)

Example calculation:

1) WBF = (378.3* 41.4/100) + 30.4 * [1.0 - (41.4/100)]
            = 174.4306 nmol/L

2) WBFadjusted = 10**(0.2204 + 1.017 * Log10174.4306)
                          = 10**(0.2204 + 1.017 * 2.24162)
                          = 316.323 nmol/L

3) FOLadjusted = 10**[0.0188 * (Log1030.4)3 – 2.7109 * (Log1030.4)-1/2 + 3.8276]
                         = 10**(0.0188 * 1.482873 – 2.7109 * 1.48287-1/2 + 3.8276)
                         = 45.9955 nmol/L

4) RBFadjusted = {316.323 – [45.9955 * (1.0 - (41.4/100))]} / (41.4/100)
                         ≈ 699 nmol/L
'''

#extract columns of interest
sf_1999_2000 = sf_1999_2000[['SEQN', 'LBDFOLSI', 'LBDRBFSI']].dropna()
sf_2001_2002 = sf_2001_2002[['SEQN', 'LBDFOLSI', 'LBDRBFSI']].dropna()
sf_2003_2004 = sf_2003_2004[['SEQN', 'LBDFOLSI', 'LBDRBFSI']].dropna()
sf_2005_2006 = sf_2005_2006[['SEQN', 'LBDFOLSI', 'LBDRBFSI']].dropna()

sf_2007_2008 = sf_2007_2008[['SEQN', 'LBXRBFSI']].dropna()
sf_2009_2010 = sf_2009_2010[['SEQN', 'LBXRBFSI']].dropna()
sf_2011_2012 = sf_2011_2012[['SEQN', 'LBDRFOSI']].dropna()
sf_2013_2014 = sf_2013_2014[['SEQN', 'LBDRFOSI']].dropna()
sf_2015_2016 = sf_2015_2016[['SEQN', 'LBDRFOSI']].dropna()
sf_2017_2018 = sf_2017_2018[['SEQN', 'LBDRFOSI']].dropna()

# import whole blood cell dataframes for hematocrit data
wbc_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB25.XPT")
wbc_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L25_B.XPT")
wbc_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L25_C.XPT")
wbc_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/CBC_D.XPT")

# extract SEQN and hemocrit columns, drop NaN values
hc_1999_2000 = wbc_1999_2000[['SEQN', 'LBXHCT']].dropna()
hc_2001_2002 = wbc_2001_2002[['SEQN', 'LBXHCT']].dropna()
hc_2003_2004 = wbc_2003_2004[['SEQN', 'LBXHCT']].dropna()
hc_2005_2006 = wbc_2005_2006[['SEQN', 'LBXHCT']].dropna()

#merge 1999-2006 folate and hematocrit dataframes
fol_1999_2000 = sf_1999_2000.merge(hc_1999_2000, on = 'SEQN')
fol_2001_2002 = sf_2001_2002.merge(hc_2001_2002, on = 'SEQN')
fol_2003_2004 = sf_2003_2004.merge(hc_2003_2004, on = 'SEQN')
fol_2005_2006 = sf_2005_2006.merge(hc_2005_2006, on = 'SEQN')

#concatenate 1999-2002 and 2005-2006 dataframes for forward calculation
fol_1999_2006 = pd.concat([fol_1999_2000, fol_2001_2002, fol_2003_2004, fol_2005_2006], ignore_index=True)

#perform forward calculation to transform data

# 1) Convert the 1999-2006 BR RBC folate (RBF, nmol/L) to whole-blood folate (WBF, nmol/L) using the hematocrit (HCT, %) and the BR serum folate (FOL, nmol/L) in the following equation:
# WBF = (RBF * HCT/100) + FOL * [1.0 - (HCT/100)]
fol_1999_2006['WBF'] = fol_1999_2006['LBDRBFSI'] * (fol_1999_2006['LBXHCT']/100) + fol_1999_2006['LBDFOLSI'] * (1 - fol_1999_2006['LBXHCT']/100)

# 2) Apply the following forward linear regression to obtain an adjusted WBF (WBFadjusted) using WBF from step 1 to match the 2007-2008 MA WBF:
# WBFadjusted = 10**[0.2204 + (1.017 * Log10WBF)]
fol_1999_2006['WBFadjusted'] = 10**(0.2204 + (1.017 * np.log10(fol_1999_2006['WBF'])))


# 3) Convert the 1999-2006 BR serum folate (FOL, nmol/L) results to 2007-2008 equivalent values to match the MA serum folate (FOLadjusted, nmol/L) results using the forward fractional polynomial regression equation specified in the analytic note on serum folate:
# FOLadjusted = 10**(0.0188 * X3 – 2.7109 * X-1/2 + 3.8276), where X = Log10FOL
fol_1999_2006['FOLadjusted'] = 10**(0.0188 * np.log10(fol_1999_2006['LBDFOLSI'])**3 - 2.7109 * np.log10(fol_1999_2006['LBDFOLSI'])**(-0.5) + 3.8276)


# 4) Calculate RBFadjusted by using WBFadjusted (from step 2) and FOLadjusted (from step 3):
#RBFadjusted = {WBFadjusted – [FOLadjusted * (1.0 - (HCT/100))]} / (HCT/100)
fol_1999_2006['RBC_folate'] = (fol_1999_2006['WBFadjusted'] - (fol_1999_2006['FOLadjusted'] * (1.0 - (fol_1999_2006['LBXHCT']/100)))) / (fol_1999_2006['LBXHCT']/100)

#extract columns of interest
fol_1999_2006 = fol_1999_2006[['SEQN', 'RBC_folate']]

#rename columns
sf_2007_2008.rename(columns = {'LBXRBFSI' : 'RBC_folate'}, inplace = True)
sf_2009_2010.rename(columns = {'LBXRBFSI' : 'RBC_folate'}, inplace = True)

sf_2011_2012.rename(columns = {'LBDRFOSI' : 'RBC_folate'}, inplace = True)
sf_2013_2014.rename(columns = {'LBDRFOSI' : 'RBC_folate'}, inplace = True)
sf_2015_2016.rename(columns = {'LBDRFOSI' : 'RBC_folate'}, inplace = True)
sf_2017_2018.rename(columns = {'LBDRFOSI' : 'RBC_folate'}, inplace = True)

#concatenate
RBC_folate = pd.concat([fol_1999_2006, sf_2007_2008, sf_2009_2010, sf_2011_2012, sf_2013_2014, sf_2015_2016, sf_2017_2018], ignore_index = True)

# create a copy to reduce fragmentation
RBC_folate = RBC_folate.copy()

#Call data frame QC function
df_qc(RBC_folate)

#####
# save folate data framse as csv
#####

RBC_folate.to_csv(f"{CLEAN_DATA_PATH}/folate_dataframe.csv", index=False)
