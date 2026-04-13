#This script is for joining CTPA and clinical data ####

#Load data ####
library(dplyr)
library(tidyr)

ctpa <- read.csv("ctpa_clean_withEurope.csv", stringsAsFactors=T)

#Import clinical data####
clinical_data <- readRDS(temp_file) #n=1206
combined_data <- left_join(ctpa, clinical_data, by = "id") #n=758 

# Unique rows in clinical_data
unique_clinical_data <- anti_join(clinical_data, ctpa, by = "id")
num_unique_clinical <- nrow(unique_clinical_data)
print(num_unique_clinical)
#Number of rows unique to clinical_data:  468 

# Unique rows in ctpa
unique_ctpa <- anti_join(ctpa, clinical_data, by = "id")
num_unique_ctpa <- nrow(unique_ctpa)
print(num_unique_ctpa)
#Number of rows unique to ctpa: 20 
comorb <- readRDS(temp_file) 
combined_data <- left_join(combined_data, comorb, by = "id") 

smoking <- readRDS(temp_file) #n=1192
combined_data <- left_join(combined_data, smoking, by = "id") 

#Autoantibody data 
autoantibodies <- readRDS(temp_file)
autoantibodies_conversion_key <- readRDS(temp_file)

autoantibodies <- autoantibodies %>% rename(id_cohort = sample)
autoantibodies <- left_join(autoantibodies_conversion_key, autoantibodies, by = "id_cohort") 
combined_data <- left_join(combined_data, autoantibodies, by = "id")  

#Unlog the AAB columns 
AAB_columns <- c("Cardiolipin_norm", "Centromere.Protein.B..CENP.B._norm", 
                 "H2a.F2a2..and.H4.F2a1._norm", "Histone.type.IIA_norm", "Jo.1_norm", 
                 "La.SS.B.Antigen_norm", "Mi.2b_norm", "Myeloperoxidase_norm", 
                 "Proteinase.3_norm", "Pyruvate.Dehydrogenase.from.porcine.hear_norm", 
                 "RNP.complex_norm", "Ro.SS.A..Antigen_norm", "SCL.70.Antigen_norm", 
                 "Scl.34..Fibrillarin.his.tag._norm", "Smith.antigen..Sm._norm", 
                 "Thyroglobulin_norm", "Thyroid.peroxidase_norm", "Transglutaminase_norm", 
                 "U1.snRNP.68_norm")
combined_data <- combined_data %>%
  mutate_at(AAB_columns, exp)

#remove empty smoking columns 
combined_data <- combined_data %>%
  select(-cfh_smoking_history.x, -cfh_smoking_amount.x, -cfh_smoking_current.x)

levels(combined_data$cfh_smoking_amount.y)
combined_data <- combined_data %>%
  mutate(cfh_smoking_amount.y = as.character(cfh_smoking_amount.y)) %>%            
  mutate(cfh_smoking_amount.y = ifelse(cfh_smoking_amount.y == "NULL", NA, cfh_smoking_amount.y)) %>%  
  mutate(cfh_smoking_amount.y = as.numeric(cfh_smoking_amount.y))                   

str(combined_data$cfh_smoking_history.y)
combined_data$cfh_smoking_history.y <- factor(combined_data$cfh_smoking_history.y)
str(combined_data$cfh_smoking_history.y)
levels(combined_data$cfh_smoking_history.y)
combined_data <- combined_data %>%
  mutate(cfh_smoking_history.y = as.character(cfh_smoking_history.y)) %>% 
  mutate(cfh_smoking_history.y = ifelse(cfh_smoking_history.y %in% c("NULL", "UNK"), NA, cfh_smoking_history.y)) %>% 
  mutate(cfh_smoking_history.y = factor(cfh_smoking_history.y)) 
str(combined_data$cfh_smoking_history.y)

str(combined_data$cfh_smoking_current.y)
combined_data$cfh_smoking_current.y <- factor(combined_data$cfh_smoking_current.y)
str(combined_data$cfh_smoking_current.y)
levels(combined_data$cfh_smoking_current.y)
combined_data <- combined_data %>%
  mutate(cfh_smoking_current.y = as.character(cfh_smoking_current.y)) %>% 
  mutate(cfh_smoking_current.y = ifelse(cfh_smoking_current.y %in% c("NULL", "UNK"), NA, cfh_smoking_current.y)) %>% 
  mutate(cfh_smoking_current.y = factor(cfh_smoking_current.y)) 
str(combined_data$cfh_smoking_current.y)

#diagnosis date 

diagnosis_date_file <- readRDS(temp_file)
diagnosis_date_data <- diagnosis_date_file[, c("id", "diagnosis_date")] 
print(diagnosis_date_data)
combined_data <- left_join(combined_data, diagnosis_date_data, by = "id") 
combined_data <- combined_data %>% rename(diagnosis_date = diagnosis_date.y)
combined_data$diagnosis_date <- as.Date(combined_data$diagnosis_date)

#subsetting out shuttle distance vs corridor smwd 
combined_data <- combined_data %>%
  mutate(
    shuttle_distance = if_else(is.na(smwd), ep_1_distance_meters, NA_real_)
  )

#calculating DLCO 
combined_data$lf_dlco <- combined_data$lf_kco_pc * combined_data$lf_va_pc /100

#changing centre names into factor levels 
combined_data <- combined_data %>%
  mutate(centre_name = as.factor(centre_name))


#remove those from international centres ie centre_name = NA 
uk_patients <- combined_data %>% 
  filter(!is.na(centre_name))

# keep only those in ctpa from uk, where centre_name is not NA (ctpa data)
ctpa_uk <- ctpa %>%
  semi_join(uk_patients, by = "id")
# write cleaned ctpa data 
write.csv(ctpa_uk,"ctpa_clean.csv", row.names = FALSE)

# keep only those in ctpa from uk (combined_data)
combined_data <- combined_data %>%
  filter(!is.na(centre_name))

write.csv(combined_data,"combined_ctpa_clinical_data.csv", row.names = FALSE)

#clinical data only without ctpa (combining CCI, clinical covariates and updated smoking)
radiological_cols <- colnames(ctpa)
all_clinical_data <- combined_data %>% select(-all_of(radiological_cols))
colnames(all_clinical_data)

write.csv(all_clinical_data,"all_clinical_data_for_ctpas.csv", row.names = FALSE)
