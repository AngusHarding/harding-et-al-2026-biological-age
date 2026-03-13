"""
Created on Friday 21 June 2024

Fasted Plasma Glucose and Insulin data wrangling for NHANES 1999-2018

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

############  Plasma Fasting Glucose & Insulin  ###############################

###############################################################################

'''
Note: An additional regression equations are needed to compare glucose and insulin data. See Analytical Notes.
'''

### import and transform 1999-2002

# import 1999-2000
fgi_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/laboratory/LAB10AM.XPT")

#extract columns
fgi_1999_2000 = fgi_1999_2000[['SEQN', 'LBXGLU', 'LBXIN']].dropna()

# convert serum insulin to 2003-2004: Tosoh-equivalent = 1.0027 * Pharmacia
fgi_1999_2000['LBXIN'] = (fgi_1999_2000['LBXIN'] * 1.0027) - 2.2934

# import 2001_2002
fgi_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/laboratory/L10AM_B.XPT")

# extract columns
fgi_2001_2002 = fgi_2001_2002[['SEQN', 'LBXGLU', 'LBXIN']].dropna()

# transform column to 2003-2004 equivalent
fgi_2001_2002['LBXIN'] = (fgi_2001_2002['LBXIN'] * 1.0027) - 2.2934

'''

Comparison of NHANES 2003-2004 to NHANES 1999-2002 Insulin Values:
The serum insulin method changed for NHANES in 2003. A Pharmacia method (see above)
was used for NHANES 1999-2002 and a Tosoh method (see above) was used for NHANES 2003-2004.
The mean value for the Tosoh method was about 11% lower than the Pharmacia method mean value.
Two crossover studies were performed comparing the Pharmacia to the Tosoh values on split specimens.

The following “backward” linear regression was obtained for LBXIN (µU/mL):
Pharmacia-equivalent = 0.96006 * Tosoh + 3.23663; n=245; r=0.981

The following “forward” linear regression was obtained for LBXIN (µU/mL):
Tosoh-equivalent = 1.0027 * Pharmacia - 2.2934; n=245; r=0.981
'''

# import 2003-2004
fgi_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/laboratory/L10AM_C.XPT")

# extract columns
fgi_2003_2004 = fgi_2003_2004[['SEQN', 'LBXGLU', 'LBXIN']].dropna()

# concatenate 1999-2004
fgi_1999_2004 = pd.concat([fgi_1999_2000, fgi_2001_2002, fgi_2003_2004])

df_qc(fgi_1999_2004)

'''

Glucose regression equation to compare 2005-2006 and 2003-2004 data 

A crossover study was performed to compare the 2005-2006 Roche/Hitachi 911 glucose
method to the 2003-2004 Roche Cobas Mira glucose method.

A linear regression analysis was done and the following regressions were obtained for glucose (mg/dL):

Y (Cobas Mira) = 0.9835*X (Hitachi 911), n=92, r=0.9993, intercept not significant.

Y (Hitachi 911) = 0.9815*X (Cobas Mira) + 3.5707, n=92, r=0.9919

Insulin regression equation to compare 2005-2006 data and 2003-2004 data:

A crossover study was performed to compare the 2005-2006 Mercodia insulin method and the
2003-2004 Tosoh insulin method. A Deming backward regression analysis was done and the
following regression was obtained for insulin (µU/mL):

Y(Tosoh-equivalent) = 1.0526 *X(Mercodia) – 1.5674, n=189, r=0.9870

A Deming “forward” regression analysis was done and the following regression was obtained
for insulin (µU/mL):

Y(Mercodia-equivalent) = 0.9501*X(TOSOH) + 1.4890
'''
# transform 1999-2004 glucose and insulin to 2005 equivalent values using forward regression models
fgi_1999_2004['LBXGLU'] = (fgi_1999_2004['LBXGLU'] * 0.9815) + 3.5707
fgi_1999_2004['LBXIN'] = (fgi_1999_2004['LBXIN'] * 0.9501) + 1.4890

# import 2005-2006
fgi_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/laboratory/GLU_D.XPT")

# select columns
fgi_2005_2006 = fgi_2005_2006[['SEQN', 'LBXGLU', 'LBXIN']]

# concatenate
fgi_1999_2006 = pd.concat([fgi_1999_2004, fgi_2005_2006])

# drop NaN
fgi_1999_2006.dropna(inplace = True)

df_qc(fgi_1999_2006)

'''
Glucose regression equations to compare 2007-2008 and 2005-2006 data:

A crossover study was performed to compare the 2007-2008 glucose data to the 2005-2006 glucose data.
The Roche/Hitachi 911 was used in 2005-2006 and the Roche ModP was used in 2007-2008.
A Deming regression analysis was done and the following regressions were obtained for glucose (mg/dL):

Y (Roche 911) = X (Roche ModP) – 1.139, n=143, r=0.997, slope was not significant.

Y (Roche ModP) = X (Roche 911) + 1.148, n=143, r=0.997, slope was not significant.
'''
# apply forward transformation on 1999-2006 glucose 
fgi_1999_2006['LBXGLU'] = fgi_1999_2006['LBXGLU'] + 1.148

#import 2007-2008, extract columns
fgi_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/laboratory/GLU_E.XPT")
fgi_2007_2008 = fgi_2007_2008[['SEQN', 'LBXGLU', 'LBXIN']]

# import 2009-2010, extract columns
fgi_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/laboratory/GLU_F.XPT")
fgi_2009_2010 = fgi_2009_2010[['SEQN', 'LBXGLU', 'LBXIN']]

#import 2011-2012, exract columns
fgi_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/laboratory/GLU_G.XPT")
fgi_2011_2012 = fgi_2011_2012[['SEQN', 'LBXGLU', 'LBXIN']]

#import 2013-2014, exract columns
glucose_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/GLU_H.XPT")
insulin_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/laboratory/INS_H.XPT")

fgi_2013_2014 = glucose_2013_2014.merge(insulin_2013_2014, on = 'SEQN', how = 'inner')

fgi_2013_2014 = fgi_2013_2014[['SEQN', 'LBXGLU', 'LBXIN']]

fgi_1999_2014 = pd.concat([fgi_1999_2006, fgi_2007_2008, fgi_2009_2010, fgi_2011_2012, fgi_2013_2014])

fgi_1999_2014.dropna(inplace = True)

df_qc(fgi_1999_2014)

'''
Glucose regression equations to compare 2015-16 and 2013-14 data:

A method validation (bridging) study was performed to compare results from an instrument change
in 2015-2016 cycle with earlier data.
Regression analyses were performed using Analyse-it, v4.30.4. 
Given that the data showed proportional differences in variability, a weighted 
Deming regression was chosen to adjust the plasma glucose results (mg/dL).
The forward and backward equations are below:

Forward:   Y (C311) = 1.023 (95%CI: 1.014 – 1.032) * X (C501) - 0.5108 (95%CI: -1.441 – 0.4197)

Backward:Y (C501) = 0.9776 (95%CI: 0.9692 - 0.9860) * X (C311) + 0.4994 (95%CI: -0.4064 - 1.405)
'''

# apply forward transformation on 1999-2014 glucose values
fgi_1999_2014['LBXGLU'] = (fgi_1999_2014['LBXGLU'] * 1.023) - 0.5108

# import 2015-2016 fasting glucose and fasting insulin
glucose_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/GLU_I.XPT")
insulin_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/laboratory/INS_I.XPT")

# merge fasting glucose and insulin
fgi_2015_2016 = glucose_2015_2016.merge(insulin_2015_2016, on = 'SEQN', how = 'inner')

#extract columns of interest
fgi_2015_2016 = fgi_2015_2016[['SEQN', 'LBXGLU', 'LBXIN']]

#import fasted glucose and insulin
glucose_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/GLU_J.XPT")
insulin_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/laboratory/INS_J.XPT")

# merge and extract columns
fgi_2017_2018 = glucose_2017_2018.merge(insulin_2017_2018, on = 'SEQN', how = 'inner')

# extract
fgi_2017_2018 = fgi_2017_2018[['SEQN', 'LBXGLU', 'LBXIN']]

# final concatenation
fasting_glucose_insulin = pd.concat([fgi_1999_2014, fgi_2015_2016, fgi_2017_2018])

# drop NaN
fasting_glucose_insulin.dropna(inplace = True)

# call data frame qc function
df_qc(fasting_glucose_insulin)

#####
# save fasted glucose/insulin as data frame csv
#####

fasting_glucose_insulin.to_csv(f"{CLEAN_DATA_PATH}/fasted_glucose_insulin_dataframe.csv", index=False)

