"""
Table 1: Study Population Summary
Produces: Table 1 (demographic summary) and Table 1 effect sizes

Pipeline:
    1. Load raw NHANES demographic and acute health XPT files (1999-2018)
    2. Load cleaned mortality CSV
    3. Filter: age 18-79, exclude acutely ill, exclude pregnant
    4. Save cleaned demographics CSV
    5. Merge with mortality, recode variables, compute Table 1 and effect sizes

@author: Gus writes working sphaghetti code -> Claude creates beautiful code
"""

# %%
# Libraries
import os
import pandas as pd
import numpy as np
from tableone import TableOne
from scipy.stats import chi2_contingency

# === SET THESE PATHS BEFORE RUNNING ===
RAW_DATA_PATH = r"insert_filepath_here"
CLEAN_DATA_PATH = r"insert_filepath_here"
# ======================================

###############################################################################
# Quality control function
###############################################################################

def df_qc(dataframe, seqn_col='SEQN'):
    """
    Performs quality checks on a dataframe and prints a summary message.

    Args:
        dataframe (pd.DataFrame): The dataframe to be checked.
        seqn_col (str): Column name for unique identifier. Defaults to 'SEQN'.
    """
    results = {}
    duplicates = dataframe.duplicated(subset=seqn_col, keep=False)
    results['duplicates'] = duplicates.sum()
    results['nan_counts'] = dataframe.isna().sum()

    if not results['duplicates'] and not results['nan_counts'].any():
        print("Dataframe appears clean: No duplicates or NaN values detected.")
    else:
        warnings = []
        if results['duplicates']:
            warnings.append(f"{results['duplicates']} duplicate rows found")
        if results['nan_counts'].any():
            nan_cols = results['nan_counts'].index[results['nan_counts'] > 0]
            warnings.append(f"NaN values found in columns: {', '.join(nan_cols)}")
        print("Dataframe quality check warnings:\n" + "\n".join(warnings))

###############################################################################
# Recode functions
###############################################################################

def recode_sex(df):
    return df.assign(Sex=df["RIAGENDR"].map({1: "Male", 2: "Female"}))

def recode_death(df):
    return df.assign(
        died=df["mortstat"].astype("Int64"),
        **{"Death during follow-up": df["mortstat"].map({0: "No", 1: "Yes"})}
    )

def recode_race_ethnicity(df):
    # RIDRETH1: 1=Mexican American, 2=Other Hispanic, 3=NH White, 4=NH Black, 5=Other/Multiracial
    return df.assign(**{
        "Race/Ethnicity": df["RIDRETH1"].map({
            1: "Hispanic", 2: "Hispanic",
            3: "Non-Hispanic White",
            4: "Non-Hispanic Black",
            5: "Other/Multiracial"
        })
    })

def recode_education(df):
    # DMDEDUC2: 1=<9th, 2=9-11th, 3=HS/GED, 4=Some college/AA, 5=College+, 7=Refused, 9=Don't know
    code2label = {
        1: "<High School", 2: "<High School", 3: "High School/GED",
        4: "Some College/AA", 5: "College Graduate",
        7: "Non-responder", 9: "Non-responder"
    }
    return df.assign(Education=df["DMDEDUC2"].map(code2label))

def recode_pir(df):
    # INDFMPIR is top-coded at 5.0
    bins = pd.cut(
        df["INDFMPIR"], bins=[0, 1.0, 1.85, 3.0, 5.0, np.inf],
        labels=["<100% FPL", "100–<185% FPL", "185–<300% FPL",
                "300–<500% FPL", "≥500% FPL"], right=False
    )
    return df.assign(**{"Poverty-to-Income Ratio (PIR)": bins.astype("object")})

###############################################################################
# Effect size functions
###############################################################################

def smd_cont(x, g):
    """Hedges' g standardized mean difference for continuous variables."""
    x1, x2 = x[g == "Male"].dropna(), x[g == "Female"].dropna()
    n1, n2 = len(x1), len(x2)
    if n1 < 2 or n2 < 2:
        return np.nan
    s1, s2 = x1.std(ddof=1), x2.std(ddof=1)
    sp = np.sqrt(((n1 - 1) * s1**2 + (n2 - 1) * s2**2) / (n1 + n2 - 2))
    if sp == 0:
        return 0.0
    d = (x1.mean() - x2.mean()) / sp
    J = 1 - 3 / (4 * (n1 + n2) - 9)
    return float(J * d)

def std_diff_prop(x, g):
    """Standardized difference of proportions for binary variables."""
    x = pd.Series(x).astype("Int64")
    p1, p2 = x[g == "Male"].mean(), x[g == "Female"].mean()
    p = x.mean()
    if pd.isna(p) or p in [0, 1]:
        return np.nan
    return float((p1 - p2) / np.sqrt(p * (1 - p)))

def cramers_v(cat, g):
    """Cramér's V for categorical variables. Includes Non-responder as a level."""
    tab = pd.crosstab(g, cat)
    chi2, _, _, _ = chi2_contingency(tab, correction=False)
    n = tab.values.sum()
    r, k = tab.shape
    return float(np.sqrt(chi2 / (n * max(1, min(r - 1, k - 1)))))

def interpret(val, kind):
    """Interpret effect size magnitude."""
    if pd.isna(val):
        return ""
    cuts = (0.10, 0.20, 0.30) if kind == "v" else (0.10, 0.20, 0.50)
    a = abs(val)
    return ("Negligible" if a < cuts[0] else
            "Small"      if a < cuts[1] else
            "Moderate"   if a < cuts[2] else "Large")

###############################################################################
# Load raw NHANES demographic files (1999-2018)
###############################################################################

# %%
#import demographic dataframes
demographic_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/demographics/DEMO.XPT")

demographic_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/demographics/DEMO_B.XPT")

demographic_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/demographics/DEMO_C.XPT")

demographic_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/demographics/DEMO_D.XPT")

demographic_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/demographics/DEMO_E.XPT")

demographic_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/demographics/DEMO_F.XPT")

demographic_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/demographics/DEMO_G.XPT")

demographic_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/demographics/DEMO_H.XPT")

demographic_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/demographics/DEMO_I.XPT")

demographic_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/demographics/DEMO_J.XPT")

demographics_raw = pd.concat([
    demographic_1999_2000, demographic_2001_2002, demographic_2003_2004,
    demographic_2005_2006, demographic_2007_2008, demographic_2009_2010,
    demographic_2011_2012, demographic_2013_2014, demographic_2015_2016,
    demographic_2017_2018
], ignore_index=True).copy()

df_qc(demographics_raw)

###############################################################################
# Load raw NHANES acute health files (1999-2018)
###############################################################################

#import acute illness dataframe
acute_1999_2000 = pd.read_sas(f"{RAW_DATA_PATH}/1999-2000/questionnaire/HSQ.XPT")

acute_2001_2002 = pd.read_sas(f"{RAW_DATA_PATH}/2001-2002/questionnaire/HSQ_B.XPT")

acute_2003_2004 = pd.read_sas(f"{RAW_DATA_PATH}/2003-2004/questionnaire/HSQ_C.XPT")

acute_2005_2006 = pd.read_sas(f"{RAW_DATA_PATH}/2005-2006/questionnaire/HSQ_D.XPT")

acute_2007_2008 = pd.read_sas(f"{RAW_DATA_PATH}/2007-2008/questionnaire/HSQ_E.XPT")

acute_2009_2010 = pd.read_sas(f"{RAW_DATA_PATH}/2009-2010/questionnaire/HSQ_F.XPT")

acute_2011_2012 = pd.read_sas(f"{RAW_DATA_PATH}/2011-2012/questionnaire/HSQ_G.XPT")

acute_2013_2014 = pd.read_sas(f"{RAW_DATA_PATH}/2013-2014/questionnaire/HSQ_H.XPT")

acute_2015_2016 = pd.read_sas(f"{RAW_DATA_PATH}/2015-2016/questionnaire/HSQ_I.XPT")

acute_2017_2018 = pd.read_sas(f"{RAW_DATA_PATH}/2017-2018/questionnaire/HSQ_J.XPT")

acute = pd.concat([
    acute_1999_2000, acute_2001_2002, acute_2003_2004, acute_2005_2006,
    acute_2007_2008, acute_2009_2010, acute_2011_2012, acute_2013_2014,
    acute_2015_2016, acute_2017_2018
], ignore_index=True)

acute = acute[['SEQN', 'HSQ500', 'HSQ510', 'HSQ520']].dropna().copy()
df_qc(acute)

###############################################################################
# Load cleaned mortality data
###############################################################################

mortality = pd.read_csv(r"insert_filepath_here")

###############################################################################
# Wrangle: filter age, remove acutely ill, remove pregnant
# Saves enriched demographics CSV (used by downstream scripts)
###############################################################################

# %%
# Merge demographics with acute health data
demo_acute = demographics_raw.merge(acute, on='SEQN')

# Filter age 18-79
da_1 = demo_acute.loc[(demo_acute['RIDAGEYR'] >= 18) & (demo_acute['RIDAGEYR'] < 80)]

# Remove acutely ill participants (HSQ500/510/520 == 2 means "No")
da_2 = da_1.loc[(da_1['HSQ500'] == 2) & (da_1['HSQ510'] == 2) & (da_1['HSQ520'] == 2)]

# Remove pregnant participants
da_3 = da_2.loc[da_2['RIDEXPRG'] != 1]

# Select and save enriched demographics — includes table 1 variables
# Note: RIDEXPRG has many NaN (males + non-pregnant-age females); NaN != 1 so filter is safe
demo_clean = da_3[['SEQN', 'RIAGENDR', 'RIDAGEYR', 'RIDRETH1', 'DMDEDUC2', 'INDFMPIR']].dropna().copy()
df_qc(demo_clean)

demo_clean.to_csv(
    os.path.join(CLEAN_DATA_PATH, "demographics_dataframe.csv"),
    index=False
)

###############################################################################
# Build Table 1: merge demographics with mortality, recode, summarise
# Produces: Table 1 summary CSV and effect size CSV
###############################################################################

# %%
# Merge cleaned demographics with mortality
demo_table = demo_clean.merge(mortality[['SEQN', 'mortstat', 'permth_int']], on='SEQN', how='inner').dropna()

# Recode variables
df = (demo_table
      .pipe(recode_sex)
      .pipe(recode_death)
      .pipe(recode_race_ethnicity)
      .pipe(recode_education)
      .pipe(recode_pir))

# Category display order
categorical = ["Death during follow-up", "Education", "Poverty-to-Income Ratio (PIR)", "Race/Ethnicity"]
continuous   = ["RIDAGEYR"]
rename       = {"RIDAGEYR": "Age (years)"}

order = {
    "Education": ["<High School", "High School/GED", "Some College/AA", "College Graduate", "Non-responder"],
    "Poverty-to-Income Ratio (PIR)": ["<100% FPL", "100–<185% FPL", "185–<300% FPL", "300–<500% FPL", "≥500% FPL"],
    "Race/Ethnicity": ["Hispanic", "Non-Hispanic Black", "Non-Hispanic White", "Other/Multiracial"],
    "Death during follow-up": ["No", "Yes"]
}

t1 = TableOne(
    data=df,
    columns=continuous + categorical,
    categorical=categorical,
    nonnormal=[],           # Age as mean ± SD; change to ["RIDAGEYR"] for median [IQR]
    groupby="Sex",
    rename=rename,
    order=order,
    pval=False,
    missing=False           # Non-responder shown as explicit category level
)

print(t1.tabulate(tablefmt="grid"))

t1.to_csv(
    os.path.join(CLEAN_DATA_PATH, "table1_summary.csv")
)

# Effect sizes for table caption
sex = df["Sex"]

fx = pd.DataFrame({
    "Variable":       ["Age (years)", "Death during follow-up", "Education", "Poverty-to-Income Ratio (PIR)", "Race/Ethnicity"],
    "Effect size":    [smd_cont(df["RIDAGEYR"], sex),
                       std_diff_prop(df["died"], sex),
                       cramers_v(df["Education"], sex),
                       cramers_v(df["Poverty-to-Income Ratio (PIR)"], sex),
                       cramers_v(df["Race/Ethnicity"], sex)],
    "Metric":         ["SMD (Hedges g)", "Std diff (proportion)", "Cramér's V", "Cramér's V", "Cramér's V"],
    "Interpretation": [interpret(smd_cont(df["RIDAGEYR"], sex), "smd"),
                       interpret(std_diff_prop(df["died"], sex), "smd"),
                       interpret(cramers_v(df["Education"], sex), "v"),
                       interpret(cramers_v(df["Poverty-to-Income Ratio (PIR)"], sex), "v"),
                       interpret(cramers_v(df["Race/Ethnicity"], sex), "v")]
})

fx.to_csv(
    os.path.join(CLEAN_DATA_PATH, "table1_effect_sizes.csv"),
    index=False
)
print(fx)

# %%