#This script is to obtain baseline characteristics summary data from HRCT and CTPA 
# patients, to produce a table for manuscript write up 

#Load data ####
library(dplyr)
library(tidyr)
library(gtsummary)
library(flextable)
library(stringr)
library(forcats)

combined_radio <- read.csv("combinedRadio_clinical.csv", stringsAsFactors=T) 
hrct <- read.csv("combined_data.csv", stringsAsFactors=T) 
ctpa <- read.csv("combined_ctpa_clinical_data.csv", stringsAsFactors=T)  

colnames(hrct)

clinical_cols <- c(
  "age_diagnosis", "sex", "bs_bmi", "CCI_adj_score", "cfh_smoking_history.y",
  "diagnosis_verified", "smwd",
  "lf_fvc_pc", "lf_tlc_pc", "lf_fev1_pc", "lf_dlco", 
  "hb_rap_m", "hb_pap_m", "hb_pawp_m", "hb_cardiac_index_value_1", "hb_pvr_calc"
)

#one unknwon age 
ctpa %>%
  filter(is.na(age_diagnosis)) %>%
  select(id)
summary(ctpa$age_diagnosis)

hrct <- hrct %>% mutate(Cohort = "HRCT")
ctpa <- ctpa %>% mutate(Cohort = "CTPA")
combined_radio <- combined_radio %>% mutate (Cohort = "HRCT/CTPA Combined")

# Combine both datasets
combined_df <- bind_rows(ctpa, hrct, combined_radio)

combined_df <- combined_df %>%
  mutate(Cohort = factor(Cohort, levels = c("HRCT", "CTPA", "HRCT/CTPA Combined"))) 


# Relabel factor levels before summary
combined_df <- combined_df %>%
  mutate(
    sex = fct_recode(sex, 
                     "Female" = "female",
                     "Male" = "male"),
    diagnosis_verified = fct_recode(diagnosis_verified,
                                    "Congenital heart disease PAH" = "APAH:CHD_PAH",
                                    "Connective tissue disease PAH" = "APAH:CTD_PAH",
                                    "Portal hypertension PAH" = "APAH:PH_PAH",
                                    "Chronic thromboembolic pulmonary hypertension" = "CTEPH",
                                    "Heritable PAH" = "HPAH",
                                    "Idiopathic PAH" = "IPAH",
                                    "Pulmonary capillary haemangiomatosis" = "PCH",
                                    "PH due to left heart disease" = "PH_left_heart",
                                    "PH due to lung disease" = "PH_lung",
                                    "PH due to multiple factors" = "PH_multifactorial",
                                    "Pulmonary veno-occlusive disease" = "PVOD"
    )
  )


# gtsummary
tbl <- combined_df %>%
  select(Cohort, all_of(clinical_cols)) %>%  
  tbl_summary(
    by = Cohort,  # Compare HRCT vs. CTPA cohorts
    statistic = list(all_continuous() ~ "{median} ({p25} - {p75})"),
    label = list(age_diagnosis ~ "Age at Diagnosis",
                 bs_bmi ~ "Body Mass Index, kg/m2",
                 sex ~  "Sex",
                 diagnosis_verified ~ "Type of PAH",
                 smwd ~ "6-minute walking distance, m",
                 lf_tlc_pc ~ "TLC, % predicted",
                 lf_fvc_pc ~ "FVC, % predicted",
                 lf_fev1_pc ~ "FEV1, % predicted",
                 lf_dlco ~ "DLCO, % predicted",
                 `cfh_smoking_history.y` ~ "Smoking history, ever smoked",
                 hb_rap_m ~ "RAP, mmHg",
                 hb_pap_m ~ "PAP, mmHg", 
                 hb_pawp_m ~ "PAWP, mmHg",
                 hb_pvr_calc ~ "PVR, wood units",
                 hb_cardiac_index_value_1	 ~ "Cardiac index, L/min/m2",
                 CCI_adj_score ~ "Charlson Comorbidity Index"
                 )
  ) 

tbl


as_flex_table(tbl) %>%
  save_as_docx(path = "hrct_ctpa_combined_analyses.docx")

