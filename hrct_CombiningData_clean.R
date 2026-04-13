# ~/Desktop/hrct/hrct_CombiningData_081024.R
#Load data ####
library(dplyr)
library(tidyr)
library(gtsummary)
library(stringr)
library(forcats)

hrct <- read.csv("hrct.csv", stringsAsFactors=T)

#Check data ####
head(hrct,1)
ncol(hrct)
sapply(hrct, class)

#Summary of data####
lapply(hrct[,3:86], summary)

#Converting required columns to numeric ####
sapply(hrct,class)
cbind(names(hrct)) 
#columns to be numeric = 32, 33, 56,58,60,77
cols.num <- c(32,33,56,58,60,77)
hrct[cols.num] <- lapply(hrct[cols.num], function(x) {
  if (is.factor(x)) {
    as.numeric(as.character(x)) 
  } else {
    as.numeric(x) 
  }
})
sapply(hrct,class)

#converting PA to AA ratio to decimal number instead of fraction 
hrct$PA_AA_num <- ifelse(
  grepl("/", hrct$PA_to_AA_ratio), 
  {
    split_columns <- str_split_fixed(hrct$PA_to_AA_ratio, '/', 2)
    as.numeric(split_columns[, 1]) / as.numeric(split_columns[, 2])
  }, 
  as.numeric(hrct$PA_to_AA_ratio) 
)

print(hrct$PA_AA_num)


#checking factor levels ####
levels(hrct$Mosaic_location)
hrct <- hrct %>%
  mutate(Mosaic_location = case_when(
    Mosaic_location == "N" ~ NA_character_,  
    TRUE ~ as.character(Mosaic_location)     
  ))
hrct$Mosaic_location <- factor(hrct$Mosaic_location)

levels(hrct$Mosaic_laterality)
hrct <- hrct %>%
  mutate(Mosaic_laterality = case_when(
    Mosaic_laterality == "N" ~ NA_character_,  
    TRUE ~ as.character(Mosaic_laterality)     
  ))
hrct$Mosaic_laterality <- factor(hrct$Mosaic_laterality)

levels(hrct$Groundglass_nodules_location)
hrct <- hrct %>%
  mutate(Groundglass_nodules_location = case_when(
    Groundglass_nodules_location == "N" ~ NA_character_,  
    TRUE ~ as.character(Groundglass_nodules_location)     
  ))
hrct$Groundglass_nodules_location <- factor(hrct$Groundglass_nodules_location)

levels(hrct$Groundglass_nodules_laterality)
hrct <- hrct %>%
  mutate(Groundglass_nodules_laterality = case_when(
    Groundglass_nodules_laterality == "N" ~ NA_character_,  
    TRUE ~ as.character(Groundglass_nodules_laterality)     
  ))
hrct$Groundglass_nodules_laterality <- factor(hrct$Groundglass_nodules_laterality)

levels(hrct$Groundglass_opacity_location)
hrct <- hrct %>%
  mutate(Groundglass_opacity_location = case_when(
    Groundglass_opacity_location == "N" ~ NA_character_,  
    TRUE ~ as.character(Groundglass_opacity_location)     
  ))
hrct$Groundglass_opacity_location <- factor(hrct$Groundglass_opacity_location)

levels(hrct$Groundglass_opacity_laterality)
hrct <- hrct %>%
  mutate(Groundglass_opacity_laterality = case_when(
    Groundglass_opacity_laterality == "N" ~ NA_character_,  
    TRUE ~ as.character(Groundglass_opacity_laterality)     
  ))
hrct$Groundglass_opacity_laterality <- factor(hrct$Groundglass_opacity_laterality)


levels(hrct$Undefined_parenchyma_location)
hrct <- hrct %>%
  mutate(Undefined_parenchyma_location = case_when(
    Undefined_parenchyma_location == "N" ~ NA_character_,  
    TRUE ~ as.character(Undefined_parenchyma_location)     
  ))
hrct$Undefined_parenchyma_location <- factor(hrct$Undefined_parenchyma_location)

levels(hrct$Undefined_parenchyma_laterality)
hrct <- hrct %>%
  mutate(Undefined_parenchyma_laterality = case_when(
    Undefined_parenchyma_laterality == "N" ~ NA_character_,  
    TRUE ~ as.character(Undefined_parenchyma_laterality)     
  ))
hrct$Undefined_parenchyma_laterality <- factor(hrct$Undefined_parenchyma_laterality)


levels(hrct$Emphysema_location)
hrct <- hrct %>%
  mutate(Emphysema_location = case_when(
    Emphysema_location == "N" ~ NA_character_,  
    TRUE ~ as.character(Emphysema_location)     
  ))
hrct$Emphysema_location <- factor(hrct$Emphysema_location)

levels(hrct$Emphysema_laterality)
hrct <- hrct %>%
  mutate(Emphysema_laterality = case_when(
    Emphysema_laterality == "N" ~ NA_character_,  
    TRUE ~ as.character(Emphysema_laterality)     
  ))
hrct$Emphysema_laterality <- factor(hrct$Emphysema_laterality)

levels(hrct$Emphysema_type)
hrct <- hrct %>%
  mutate(Emphysema_type = case_when(
    Emphysema_type == "" ~ NA_character_,  
    TRUE ~ as.character(Emphysema_type)     
  ))
hrct$Emphysema_type <- factor(hrct$Emphysema_type)

levels(hrct$Fibrosis_location)
hrct <- hrct %>%
  mutate(Fibrosis_location = case_when(
    Fibrosis_location == "N" ~ NA_character_,  
    TRUE ~ as.character(Fibrosis_location)     
  ))
hrct$Fibrosis_location <- factor(hrct$Fibrosis_location)


levels(hrct$Fibrosis_laterality)
hrct <- hrct %>%
  mutate(Fibrosis_laterality = case_when(
    Fibrosis_laterality == "N" ~ NA_character_,  
    TRUE ~ as.character(Fibrosis_laterality)     
  ))
hrct$Fibrosis_laterality <- factor(hrct$Fibrosis_laterality)

levels(hrct$Renal_abnormality)
hrct <- hrct %>%
  mutate(Renal_abnormality = case_when(
    Renal_abnormality == "" ~ NA_character_,  
    TRUE ~ as.character(Renal_abnormality)     
  ))
hrct$Renal_abnormality <- factor(hrct$Renal_abnormality)


colnames(hrct)
unwanted_radiological_cols <- c("Sex")
hrct <- hrct %>% select(-all_of(unwanted_radiological_cols))

#Replacing all NA with N in hrct columns to be analysed ####
radio_cols_to_be_analysed <- c("Normal.parenchyma", 
                                  "Heterogeneous_density", 
                                  "Mosaic_pattern", 
                                  "Groundglass_nodules", 
                                  "Groundglass_opacity", 
                                  "Reticular_shadowing", 
                                  "Undefined_parenchyma", 
                                  "Emphysema", 
                                  "Bronchiectasis", 
                                  "Bronchial_wall_thickening", 
                                  "Fibrosis", 
                                  "Lung_nodule", 
                                  "Interlobular_septal_lines", 
                                  "Atelectasis", 
                                  "Scarring", 
                                  "Air_trapping", 
                                  "Small_airways_disease", 
                                  "Interstitial_disease", 
                                  "Bronchial_compression__or_small", 
                                  "Pulmonary_venoocclusive", 
                                  "Hypoxic_lung_disease", 
                                  "Asbestos_related", 
                                  "Smoking_related", 
                                  "Consolidation_or_inflammatory_change", 
                                  "Interstitial_pathology", 
                                  "Granuloma", 
                                  "ASD", 
                                  "PFO_or_PDA", 
                                  "Pulmonary_outflow_tract_or_infundibulum_dilated_or_hypertrophied", 
                                  "Coronary_calcified", 
                                  "PE.VTE", 
                                  "CTE", 
                                  "Hilar_lymphadenopathy", 
                                  "Mediastinal_lymphadenopathy",
                                  "Other_lymphadenopathy", 
                                  "Cardiac_dilatation", 
                                  "RV_hypertrophy", 
                                  "RV_dilation", 
                                  "Contrast_refluxing_into_IVC", 
                                  "RA_dilation", 
                                  "Interventricular_septum_deviation", 
                                  "Left_chambers_compressed_or_displaced", 
                                  "Tricuspid_Regurgitation", 
                                  "Pericardial.effusion", 
                                  "Hepatic_abnormality", 
                                  "Renal_abnormality", 
                                  "Spleen_abnormality", 
                                  "Pleural_effusion", 
                                  "Mosaic_perfusion",
                                  "Pulmonary_trunk_dilated", 
                                  "PA_to_AA_ratio_.1", 
                                  "PA_larger_than_aorta", 
                                  "PA_calcified", 
                                  "pulmonary_arteries_enlarged", 
                                  "Bronchial_arteries_hypertrophy", 
                                  "Bronchial_arteries_dilation", 
                                  "Small_peripheral_pulmonary_arteries",
                                  "Renal_abnormality",
                                  "Hepatic_abnormality",
                                  "Spleen_abnormality"
                                  )

hrct <- hrct %>%
  mutate(across(all_of(radio_cols_to_be_analysed), 
                ~ factor(ifelse(is.na(.), "N", as.character(.)), levels = c("N", "Y"))))

summary(hrct)

# Making radiological groups ####
#1. Fibrotic disease: fibrosis, reticular_shadowing, Interstitial_disease ####
fibrotic_disease_columns <- c("Fibrosis", 
                              "Reticular_shadowing", 
                              "Interstitial_disease")

# create the new column with 'Y' if any of the specified columns have 'Y'
hrct$fibrotic_disease <- apply(hrct[fibrotic_disease_columns], 1, function(row) {
  if (any(row == "Y", na.rm = TRUE)) {
    return("Y")
  } else {
    return("N")
  }
})
hrct$fibrotic_disease <- factor(hrct$fibrotic_disease, levels = c("Y", "N"))
summary(hrct$fibrotic_disease)


#2. Interstitial change (labelled with parenchymal changes which could be ILD but non-specific) ####
#Any one of "Groundglass_nodules", "Groundglass_opacity", "Lung_nodule", "Interlobular_septal_lines", 
#bronchiectasis, bronchial wall thickening 
# List of columns to check
interstitial_like_columns <- c("Groundglass_nodules", 
                               "Groundglass_opacity",
                               "Bronchiectasis", 
                               "Lung_nodule", 
                               "Interlobular_septal_lines", 
                               "Bronchial_wall_thickening")

# Create the new column with 'Y' if any of the specified columns have 'Y'
hrct$interstitial_like_change <- apply(hrct[interstitial_like_columns], 1, function(row) {
  if (any(row == "Y", na.rm = TRUE)) {
    return("Y")
  } else {
    return("N")
  }
})
hrct$interstitial_like_change <- factor(hrct$interstitial_like_change, levels = c("Y", "N"))
summary(hrct$interstitial_like_change)

#3. Emphysema ####
summary(hrct$Emphysema)

#Import clinical data####
clinical_data <- readRDS(temp_file)
combined_data <- left_join(hrct, clinical_data, by = "id")

# Unique rows in clinical_data
unique_clinical_data <- anti_join(clinical_data, hrct, by = "id")
num_unique_clinical <- nrow(unique_clinical_data)
print(num_unique_clinical)

# Unique rows in hrct
unique_hrct <- anti_join(hrct, clinical_data, by = "id")
num_unique_hrct <- nrow(unique_hrct)
print(num_unique_hrct)

#comorbidity data 
comorb <- readRDS(temp_file) 
combined_data <- left_join(combined_data, comorb, by = "id") 

#smoking data 
smoking <- readRDS(temp_file) 
combined_data <- left_join(combined_data, smoking, by = "id") 

#Autoantibody data 
autoantibodies <- readRDS(temp_file)
autoantibodies_conversion_key <- readRDS(temp_file)
autoantibodies <- autoantibodies %>% rename(id_cohort = sample)
autoantibodies <- left_join(autoantibodies_conversion_key, autoantibodies, by = "id_cohort") 
combined_data <- left_join(combined_data, autoantibodies, by = "id") 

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
# keep only those in hrct from uk, where centre_name is not NA (hrct data)
hrct_uk <- hrct %>%
  semi_join(uk_patients, by = "id")
# write cleaned hrct data 
write.csv(hrct_uk,"hrct_cleaned_data.csv", row.names = FALSE)

# keep only those in hrct from uk (combined_data)
combined_data <- combined_data %>%
  filter(!is.na(centre_name))
write.csv(combined_data,"combined_data.csv", row.names = FALSE)

#clinical data only without hrct (combining CCI, clinical covariates and updated smoking)
radiological_cols <- colnames(hrct)
all_clinical_data <- combined_data %>% select(-all_of(radiological_cols))
colnames(all_clinical_data)

write.csv(all_clinical_data,"all_clinical_data.csv", row.names = FALSE)