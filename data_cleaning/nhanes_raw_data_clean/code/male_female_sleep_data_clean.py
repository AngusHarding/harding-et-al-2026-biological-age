# -*- coding: utf-8 -*-
"""
Created on Mon Nov  7 09:16:50 2022
NHANES clean and prep sleep data
@author: Gus
"""
#import pandas

import pandas as pd

# === SET THESE PATHS BEFORE RUNNING ===
RAW_DATA_PATH = r"insert_filepath_here"
CLEAN_DATA_PATH = r"insert_filepath_here"
# ======================================

#import dataframes

sleep_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006\questionnaire\SLQ_D.xpt")

sleep_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/questionnaire/SLQ_E.xpt")

sleep_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/questionnaire/SLQ_F.XPT")

sleep_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/questionnaire/SLQ_G.XPT")

sleep_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/questionnaire/SLQ_H.XPT")

#concatenate 2005-2014

concat_lst = [sleep_2005_2006, sleep_2007_2008, sleep_2009_2010, sleep_2011_2012, sleep_2013_2014]

sleep = pd.concat(concat_lst)

#extract clumns of interest from sleep

sleep_2 = sleep.loc[ : , ['SEQN', 'SLD010H', 'SLQ050', 'SLQ060']]

#remove non-respondents and over-sleepers

sleep_3 = sleep_2.loc[(sleep_2['SLD010H'] >= 2) & (sleep_2['SLD010H'] <= 10) , :]

sleep_4 = sleep_3.loc[(sleep_3['SLQ050'] <= 2 ), :]

sleep_5 = sleep_4.loc[(sleep_4['SLQ060'] <= 2 ), :]

#drop nan

sleep_5 = sleep_5.dropna()

#poor sleep quality booleans

sleep_5['low_sleep'] = sleep_5['SLD010H'].apply(lambda x: False if x >= 7 else True)

sleep_5['self_report'] = sleep_5['SLQ050'].apply(lambda x: True if x == 1 else False)

sleep_5['doctor'] = sleep_5['SLQ060'].apply(lambda x: True if x == 1 else False)

#sleep quality function

import numpy as np

def sleep_qual(x):
    if (x['low_sleep'] == True) & (x['self_report'] == True) & (x['doctor'] == True):
        return 1
    elif (x['low_sleep'] == False) & (x['self_report'] == False) & (x['doctor'] == False):
        return 0
    else:
        return np.nan
    
#call sleep quality function

sleep_5['sleep_quality'] = sleep_5.apply(sleep_qual, axis = 1)

#select columns of interest

insomnia = sleep_5[['SEQN', 'sleep_quality']]

insomnia.rename(columns = {'sleep_quality':'insomnia'}, inplace = True)

#drop nan

insomnia.dropna(inplace = True)

#####
# save insomnia data as csv file
#####

insomnia.to_csv(f"{CLEAN_DATA_PATH}/insomnia_dataframe.csv", index=False)


