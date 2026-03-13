"""
Created on Friday 21 June 2024

Cardio Biomarker data wrangling for NHANES 1999-2018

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

############### cardio biomarkers #############################################

###############################################################################

#systolic and diastolic functions
def syscalc(x):
    if (x['BPXSY2'] > 0):
        return (x['BPXSY2'] + x['BPXSY3']) / 2
    else:
        return (x['BPXSY3'] + x['BPXSY4']) / 2
    
def diascalc(x):
   if (x['BPXDI2'] > 0):
        return (x['BPXDI2'] + x['BPXDI3']) / 2
   else:
        return (x['BPXDI3'] + x['BPXDI4']) / 2
    
#import dataframes and call functions
pulse_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/examination/BPX.XPT")
pulse_1999_2000['systolic'] = pulse_1999_2000.apply(syscalc, axis = 1)
pulse_1999_2000['diastolic'] = pulse_1999_2000.apply(diascalc, axis = 1)

pulse_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/examination/BPX_B.XPT")
pulse_2001_2002['systolic'] = pulse_2001_2002.apply(syscalc, axis = 1)
pulse_2001_2002['diastolic'] = pulse_2001_2002.apply(diascalc, axis = 1)

pulse_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/examination/BPX_C.XPT")
pulse_2003_2004['systolic'] = pulse_2003_2004.apply(syscalc, axis = 1)
pulse_2003_2004['diastolic'] = pulse_2003_2004.apply(diascalc, axis = 1)

pulse_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/examination/BPX_D.XPT")
pulse_2005_2006['systolic'] = pulse_2005_2006.apply(syscalc, axis = 1)
pulse_2005_2006['diastolic'] = pulse_2005_2006.apply(diascalc, axis = 1)

pulse_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/examination/BPX_E.XPT")
pulse_2007_2008['systolic'] = pulse_2007_2008.apply(syscalc, axis = 1)
pulse_2007_2008['diastolic'] = pulse_2007_2008.apply(diascalc, axis = 1)

pulse_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/examination/BPX_F.XPT")
pulse_2009_2010['systolic'] = pulse_2009_2010.apply(syscalc, axis = 1)
pulse_2009_2010['diastolic'] = pulse_2009_2010.apply(diascalc, axis = 1)

pulse_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/examination/BPX_G.XPT")
pulse_2011_2012['systolic'] = pulse_2011_2012.apply(syscalc, axis = 1)
pulse_2011_2012['diastolic'] = pulse_2011_2012.apply(diascalc, axis = 1)

pulse_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/examination/BPX_H.XPT")
pulse_2013_2014['systolic'] = pulse_2013_2014.apply(syscalc, axis = 1)
pulse_2013_2014['diastolic'] = pulse_2013_2014.apply(diascalc, axis = 1)

pulse_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/examination/BPX_I.XPT")
pulse_2015_2016['systolic'] = pulse_2015_2016.apply(syscalc, axis = 1)
pulse_2015_2016['diastolic'] = pulse_2015_2016.apply(diascalc, axis = 1)

pulse_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/examination/BPX_J.XPT")
pulse_2017_2018['systolic'] = pulse_2017_2018.apply(syscalc, axis = 1)
pulse_2017_2018['diastolic'] = pulse_2017_2018.apply(diascalc, axis = 1)

#concatenate dataframes then extract columns of interest
pulse = pd.concat([pulse_1999_2000, pulse_2001_2002, pulse_2003_2004, pulse_2005_2006, pulse_2007_2008, pulse_2009_2010,
                   pulse_2011_2012, pulse_2013_2014, pulse_2015_2016, pulse_2017_2018], ignore_index = True)

pulse = pulse[['SEQN', 'systolic', 'diastolic', 'BPXPLS', 'BPXPULS']].dropna()

#convert BPXPULS from 1 and 2 into 0 and 1 (more appropriate for categorical variables)

# BPXPULS conversion lambda
pulse_reg = lambda x: 0 if x == 1 else 1

# Call pulse_reg function using apply
pulse['BPXPULS'] = pulse['BPXPULS'].apply(pulse_reg)

# create copy to reduce fragmentation
pulse = pulse.copy()

#Call data frame QC function
df_qc(pulse)

####
# save cardio biomarker data as csv file
####

pulse.to_csv(f"{CLEAN_DATA_PATH}/cardio_biomarkers_dataframe.csv", index=False)




