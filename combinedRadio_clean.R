#This script is used to combine hrct and ctpa radiological data to expand the cohort 
# Once merged, this is then linked to clinical data 
# this data will then be used to run clinical and survival studies, like ctpa and hrct data on their own individually 


#Load data ####
library(dplyr)
library(tidyr)

ctpa <- read.csv("ctpa_clean.csv", stringsAsFactors=T)
hrct <- read.csv("hrct_cleaned_data.csv", stringsAsFactors=T) 

#count patients in each one ####
# Get unique IDs from each data frame
ctpa_ids <- unique(ctpa$id)
hrct_ids <- unique(hrct$id)

# IDs in both
both_ids <- intersect(ctpa_ids, hrct_ids)

# IDs only in hrct
only_hrct <- setdiff(hrct_ids, ctpa_ids)

# IDs only in ctpa
only_ctpa <- setdiff(ctpa_ids, hrct_ids)

# Print counts
cat("Number of IDs in both ctpa and hrct:", length(both_ids), "\n") #237
cat("Number of IDs only in hrct:", length(only_hrct), "\n") #104 
cat("Number of IDs only in ctpa:", length(only_ctpa), "\n") #493
  # hence combined = a cohort of 237 + 104 + 493 = 834 patients 


#combine identification of radiological abnormalities into 1 
combined_df <- hrct %>%
  select(id, fibrotic_disease, interstitial_like_change, Emphysema) %>%
  full_join(ctpa %>% select(id, fibrotic_disease, interstitial_like_change, COPD.emphysema), by = "id")

colnames(combined_df)

combined_clean <- combined_df %>%
  select(id, fibrotic_disease.x, fibrotic_disease.y, interstitial_like_change.x, interstitial_like_change.y, Emphysema, COPD.emphysema) %>%
  mutate(
    fibrotic_disease = if_else(rowSums(across(c(fibrotic_disease.x, fibrotic_disease.y), ~ . == "Y"), na.rm = TRUE) > 0, "Y", "N"),
    interstitial_like_change = if_else(rowSums(across(c(interstitial_like_change.x, interstitial_like_change.y), ~ . == "Y"), na.rm = TRUE) > 0, "Y", "N"),
    emphysema = if_else(rowSums(across(c(Emphysema, COPD.emphysema), ~ . == "Y"), na.rm = TRUE) > 0, "Y", "N")
  ) %>%
  mutate(across(c(fibrotic_disease, interstitial_like_change, emphysema), ~ factor(.x, levels = c("N", "Y")))) %>% 
  select(-fibrotic_disease.x, -fibrotic_disease.y, -interstitial_like_change.x, -interstitial_like_change.y, -Emphysema, -COPD.emphysema)

results <- lapply(combined_clean[c("fibrotic_disease", "interstitial_like_change", "emphysema")], summary)
print(results)


# save data of radiological changes 
write.csv(combined_clean,"combinedRadio_radio.csv", row.names = FALSE)


#Import clinical data####
clinical_data <- readRDS(temp_file) #n=1206
combined_data <- left_join(combined_clean, clinical_data, by = "id") 

# Unique rows in clinical_data
unique_clinical_data <- anti_join(clinical_data, combined_clean, by = "id")
num_unique_clinical <- nrow(unique_clinical_data)
print(num_unique_clinical)
#Number of rows unique to clinical_data: 372 

# Unique rows in hrct/ctpa 
unique_ctpa <- anti_join(combined_clean, clinical_data, by = "id")
num_unique_ctpa <- nrow(unique_ctpa)
print(num_unique_ctpa)
#Number of rows unique to ctpa: 0 

comorb <- readRDS(temp_file) 
combined_data <- left_join(combined_data, comorb, by = "id")

smoking <- readRDS(temp_file)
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

# keep only those in ctpa from uk (combined_data)
combined_data <- combined_data %>%
  filter(!is.na(centre_name))

# save data into new folder 
write.csv(combined_data,"combinedRadio_clinical.csv", row.names = FALSE)


