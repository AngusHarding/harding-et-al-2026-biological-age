"""
Created on Satruday 22 June 2024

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

################# Age-Related Non-Communicable Disease Disease ################

###############################################################################

'''
'MCQ010':'asthma'
'MCQ092':'anemia'
'MCQ160A':'arthritis'
'MCQ160B':'congestive_heart_failure'
'MCQ160C':'coronary_heart_disease'
'MCQ160D':'angina'
'MCQ160E':'heart_attack'
'MCQ160F':'stroke'
'MCQ160G':'emphysema'
'MCQ160M':'thyroid_disease' MCQ160I 1999-2000,  MCD160M 2001-2002
'MCQ160K':'chronic_bronchitis'
'MCQ160L':'liver_condition'
'MCQ220':'cancer'

'''

# import medical condition questionnaire data

mcq_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/questionnaire/MCQ.XPT")
mcq_1999_2000.rename(columns = {'MCQ160I': 'MCQ160M'}, inplace = True)

mcq_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/questionnaire/MCQ_B.XPT")
mcq_2001_2002.rename(columns = {'MCD160M' : 'MCQ160M'}, inplace = True)

mcq_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/questionnaire/MCQ_C.XPT")

mcq_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/questionnaire/MCQ_D.XPT")

mcq_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/questionnaire/MCQ_E.XPT")

mcq_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/questionnaire/MCQ_F.XPT")

mcq_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/questionnaire/MCQ_G.XPT")

mcq_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/questionnaire/MCQ_H.XPT")

mcq_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/questionnaire/MCQ_I.XPT")

mcq_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/questionnaire/MCQ_J.XPT")

####
# extract columns from each data frame, then concatenate
####

df_lst = [mcq_1999_2000, mcq_2001_2002, mcq_2003_2004, mcq_2005_2006, mcq_2007_2008, 
          mcq_2009_2010, mcq_2011_2012, mcq_2013_2014, mcq_2015_2016, mcq_2017_2018]

columns_of_interest = ['SEQN', 'MCQ092', 'MCQ160A', 'MCQ160B', 'MCQ160C',
                       'MCQ160D', 'MCQ160E', 'MCQ160F', 'MCQ160G', 'MCQ160M',
                       'MCQ160K', 'MCQ160L', 'MCQ220']

# use list comprehension to extract columns of interest
df_lst = [df[columns_of_interest] for df in df_lst]

# create new data frame by concatenating trimmed dataframes
medical_conditions = pd.concat(df_lst, ignore_index=True)

# check data frame for duplicates and NaN values
df_qc(medical_conditions)

# drop Nan values
medical_conditions.dropna(inplace = True)

# re-check for duplicates and NaN values
df_qc(medical_conditions)

####
# transform questionnaire data into binary data (0 or 1 to reflect presence or absence of disease)
# drop refused and don't know
####

# Binary transformation function
def binary_funct(x):
    if x == 1: 
        return 1
    elif x == 2:
        return 0
    else:
        return np.nan # replace refused, don't know, and unanswered with NaN

# column list to transform
binary_lst = ['MCQ092', 'MCQ160A', 'MCQ160B', 'MCQ160C',
                       'MCQ160D', 'MCQ160E', 'MCQ160F', 'MCQ160G', 'MCQ160M',
                       'MCQ160K', 'MCQ160L', 'MCQ220']

# apply the binary function
for column_name in binary_lst:
    medical_conditions[column_name] = medical_conditions[column_name].apply(binary_funct)

# drop NaN
medical_conditions.dropna(inplace = True)

# create copy to reduce fragmentation
medical_conditions = medical_conditions.copy()

####
# create chronic disease index
####

medical_conditions['chronic_disease'] = medical_conditions[binary_lst].sum(axis=1)

# plot distribution of chronic disease index

# import pyplot
import matplotlib.pyplot as plt

# Density plot disease index
medical_conditions['chronic_disease'].plot(kind='hist', bins = 12)
plt.title('Density Plot of Chronic Disease Index')
plt.xlabel('Disease Index')
plt.ylabel('Density')
plt.xlim(min(medical_conditions['chronic_disease']), max(medical_conditions['chronic_disease']))
plt.show()

# save data frame
medical_conditions.to_csv(f"{CLEAN_DATA_PATH}/age_related_disease.csv", index=False)


