"""
Created on Friday 21 June 2024

Standard Biochemistry Laboratory data wrangling for NHANES 1999-2018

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

############## wrangle standard biochemistry laboratory #######################

###############################################################################

#import 1999-2018 SAS files
biochem_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB18.XPT")

biochem_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L40_B.XPT")

biochem_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L40_C.XPT")

biochem_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/BIOPRO_D.XPT")

biochem_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/BIOPRO_E.XPT")

biochem_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/BIOPRO_F.XPT")

biochem_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/BIOPRO_G.XPT")

biochem_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/BIOPRO_H.XPT")

biochem_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/BIOPRO_I.XPT")

biochem_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/BIOPRO_J.XPT")

#rename columns 2001-2002 LBDSAPSI -> LBXSAPSI, LBDSLDSI -> LBXSLDSI, LBDHDLSI -> LBDHDDSI, LBDFOLSI -> LBDFOTSI, LBDSPH -> LBXSPH, LBDSTB -> LBXSTB
biochem_2001_2002.rename(columns = {'LBDSAPSI' : 'LBXSAPSI', 'LBDSLDSI' : 'LBXSLDSI', 'LBDSCR' : 'LBXSCR', 'LBDSPH' : 'LBXSPH', 'LBDSTB' : 'LBXSTB'}, inplace = True)

#create lists to select columns
col_lst = ['SEQN' , 'LBXSAL' , 'LBXSATSI', 'LBXSASSI', 'LBXSAPSI', 'LBXSBU', 'LBXSCA', 'LBXSC3SI' , 'LBXSCR' , 'LBXSGTSI' , 'LBXSIR' , 'LBXSLDSI', 'LBXSPH', 'LBXSTB', 'LBXSTP',
           'LBXSUA' , 'LBXSNASI', 'LBXSKSI', 'LBXSCLSI', 'LBXSOSSI', 'LBXSGB', 'LBXSCH', 'LBXSTR', 'LBXSGL', 'LBDSCASI', 'LBDSPHSI']

#create new dataframes with selected columns and drop nan
bc1 = biochem_1999_2000[col_lst].dropna()
bc2 = biochem_2001_2002[col_lst].dropna()
bc3 = biochem_2003_2004[col_lst].dropna()
bc4 = biochem_2005_2006[col_lst].dropna()
bc5 = biochem_2007_2008[col_lst].dropna()
bc6 = biochem_2009_2010[col_lst].dropna()
bc7 = biochem_2011_2012[col_lst].dropna()
bc8 = biochem_2013_2014[col_lst].dropna()
bc9 = biochem_2015_2016[col_lst].dropna()
bc10 = biochem_2017_2018[col_lst].dropna() 

####
# NHANES Corrections
####

# 1999-2001 Standard Creatinine (Y) = 1.013*NHANES Creatinine (X) + 0.147 (r = 0.984)
bc1['LBXSCR'] = 1.013 * bc1['LBXSCR'] + 0.147

#2005-2006 creatine correction Standard creatinine (mg/dL) = -0.016 + 0.978 X (NHANES 05-06 uncalibrated serum creatinine, mg/dL)
bc4['LBXSCR'] = 0.978 * bc4['LBXSCR'] - 0.016

##### normalize 2017-2018 readings based on NHANES corrections ################

#LBXSAL (g/dL) X (DxC 660i) = 1.044 [95%CI: 1.011 to 1.076] * Y (Cobas 6000) + 0.01128 [95%CI: -0.1247 to 0.1473]
bc10['LBXSAL'] = 1.044 * bc10['LBXSAL'] + 0.01128

#LBXSAPSI (U/L) Log10 X (DxC 660i) = 1.001 [95%CI: 0.9943 to 1.009] * Log10 Y (Cobas 6000) - 0.04294 [95%CI: -0.05678 to -0.02911]

# Perform the log transformation directly in the original DataFrame
bc10['LogY'] = np.log10(bc10['LBXSAPSI'])

# Apply the regression formula to get the predicted LogX
bc10['LogX'] = 1.001 * bc10['LogY'] - 0.04294

# Convert the predicted LogX back to the original scale
bc10['LBXSAPSI'] = 10 ** bc10['LogX']

#drop the LogX and LogY columns
bc10.drop(['LogY', 'LogX'], axis=1, inplace=True)

#LBXSASSI (U/L) X (DxC 660i) = 1.018 [95%CI: 1.003 to 1.034] * Y (Cobas 6000) + 3.762 [95%CI: 3.409 to 4.115]
bc10['LBXSASSI'] = 1.018 * bc10['LBXSASSI'] + 3.762

#LBXSATSI (U/L) X (DxC 660i) = 1.013 [95%CI: 1.002 to 1.024] * Y (Cobas 6000) + 2.688 [95%CI: 2.443 to 2.934]
bc10['LBXSATSI'] = 1.013 * bc10['LBXSATSI'] + 2.688

#LBXSBU (g/dL) X (DxC 660i) = 1.001 [95%CI: 0.9843 to 1.017] * Y (Cobas 6000) + 0.4488 [95%CI: 0.2207 to 0.6768]
bc10['LBXSBU'] = 1.001 * bc10['LBXSBU'] + 0.4488

#LBXSCR (mg/dL) X (DxC 660i) = 1.051 [95%CI: 1.034 to 1.068] * Y (Cobas 6000) - 0.06945 [95%CI: -0.08474 to -0.05415]
bc10['LBXSCR'] = 1.051 * bc10['LBXSCR'] - 0.06945 

#LBXSGTSI (U/L) X (DxC 660i) = 0.8042 [95%CI: 0.7913 to 0.8172] * Y (Cobas 6000) + 2.363 [95%CI: 2.066 to 2.660]
bc10['LBXSGTSI'] = 0.8042 * bc10['LBXSGTSI'] + 2.363

#LBXSIR (ug/dL) X (DxC 660i) = 0.9776 [95%CI: 0.9678 to 0.9873] * Y (Cobas 6000) - 4.494 [95%CI: -5.275 to -3.712]
bc10['LBXSIR'] = 0.9776 * bc10['LBXSIR'] - 4.494

#LBXSLDSI (U/L) X (DxC 660i) = 0.8568 [95%CI: 0.8373 to 0.8762] * Y (Cobas 6000) + 2.062 [95%CI: -0.7646 to 4.890]
bc10['LBXSLDSI'] = 0.8568 * bc10['LBXSLDSI'] + 2.062

#LBXSUA (mg/dL) X (DxC 660i) = 0.9323 [95%CI: 0.9212 to 0.9435] * Y (Cobas 6000) + 0.2326 [95%CI: 0.1727 to 0.2925]
bc10['LBXSUA'] = 0.9323 * bc10['LBXSUA'] + 0.2326

#LBXSTR (mg/dL) X (DxC 660i) = 0.9655 [95%CI: 0.9293 to 1.002] * Y (Cobas 6000) - 7.020 [95%CI: -11.09 to -2.945]
bc10['LBXSTR'] = 0.9655 * bc10['LBXSTR'] - 7.020

#LBXSCH (mg/dL) X (DxC 660i) = 1.046 [95%CI: 1.031 to 1.062] * Y (Cobas 6000) - 2.203 [95%CI: -4.560 to 0.1550]
bc10['LBXSCH'] = 1.046 * bc10['LBXSCH'] - 2.203

#concatenate biochemistry dataframes
biochem = pd.concat([bc1, bc2, bc3, bc4, bc5, bc6, bc7, bc8, bc9, bc10], ignore_index = True)

#LBXSAL conversion to LBDSALSI: Albumin in g/dL (LBXSAL) was converted to g/L (LBDSALSI) by multiplying by 10
biochem['LBDSALSI'] = biochem['LBXSAL'] * 10

# Create a copy of the DataFrame to reduce fragmentation
biochem = biochem.copy()

#Call data frame QC function
df_qc(biochem)

####
# calculate health indices
####

#AST/ALT ratio: Liver Function: LBXSASSI - Aspartate Aminotransferase (AST) (U/L)/LBXSATSI - Alanine Aminotransferase (ALT) (U/L)
biochem['AST_ALT'] = biochem['LBXSASSI']/biochem['LBXSATSI']

#Calcium to Phosphorus Ratio (Ca:P ratio): Note need SI values in molarity for calculation 
#LBDSCASI - Total Calcium (mmol/L) LBDSPHSI - Phosphorus (mmol/L)
biochem['Ca_P'] = biochem['LBDSCASI']/biochem['LBDSPHSI']

#Anion Gap: (Na⁺ - (Cl⁻ + HCO₃⁻)). LBXSNASI - (LBXSCLSI + LBXSC3SI): Helps identify metabolic abnormalities like acidosis or alkalosis
# LBXSNASI - Sodium (mmol/L), LBXSCLSI - Chloride (mmol/L), LBXSC3SI - Bicarbonate (mmol/L)
biochem['anion_gap'] = biochem['LBXSNASI'] - (biochem['LBXSCLSI'] + biochem['LBXSC3SI'])


#####
# save standard biochemistry lab data frame to a csv file
#####

biochem.to_csv(f"{CLEAN_DATA_PATH}/standard_biochemistry_dataframe.csv", index=False)

