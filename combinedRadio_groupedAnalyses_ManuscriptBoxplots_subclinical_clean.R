#This script is for producing boxplots for clinical variables 
# sig associations with grouped radiological variables 
# across clinical, subclinical and clean groups 

#Associated scripts: 
# sig assoc identified in: combinedRadio_grouped_lung_phenotypes_subclinical_120725.R

#Plots to make:  
# comorbidities foremphysema_col A
# age for fibrotic B
# SpO2 pre foremphysema_col, inflammatory C, D
# DLCO for fibrotic, interstitial, inflammatory,emphysema_col EFGH  
# SMWD foremphysema_col I 

#Load data ####
library(dplyr)
library(tidyr)
library(stringr)
library(forcats)
library(ggplot2)
library(googledrive)

radio_and_clinical_data <- read.csv("combinedRadio_clinical.csv", stringsAsFactors=T)


# Add in comorbidity data ####
comorb_fulldata <- readRDS(temp_file)

#understanding what pulmonary comorbs are present in this cohort 
unique_comorbs <- comorb_fulldata %>%
  filter(pulmonary == "yes") %>%
  distinct(cfh_comorbid_disease_diagnosis) %>%
  pull(cfh_comorbid_disease_diagnosis)

#removing comorbidities that are not diagnoses but rather presentations, namely: 
# haemoptysis, pleural effusion, restrictive lung function, 
# respiratory failure, chronic respiratory failure, hypoxia, type 2 respiratory failure

# count number of instances 
comorb_fulldata %>% #n=4824
  filter(cfh_comorbid_disease_diagnosis %in% c("hypoxia", "haemoptysis", "pleural_effusion", 
                                               "restrictive lung function", "respiratory failure", 
                                               "chronic respiratory failure", "type 2 respiratory failure")) %>%
  count(cfh_comorbid_disease_diagnosis)

#then remove 
filtered_comorbfulldata <- comorb_fulldata %>%
  filter(
    !cfh_comorbid_disease_diagnosis %in% c("hypoxia", "haemoptysis", "pleural_effusion", 
                                           "restrictive lung function", "respiratory failure", 
                                           "chronic respiratory failure", "type 2 respiratory failure")
  ) #n = 4824-33 = 4791 

pivoted_df <- comorb_fulldata %>%
  select(id, cfh_comorbid_disease_diagnosis) %>%
  mutate(value = "yes") %>%  
  distinct() %>%  
  pivot_wider(
    names_from = cfh_comorbid_disease_diagnosis,  
    values_from = value,  
    values_fill = list(value = "no")  
  ) 

ncol(pivoted_df)
pivoted_df[, 2:970] <- lapply(pivoted_df[, 2:970], as.factor) 


#merging with combined_data 
combined_data <- left_join(radio_and_clinical_data, pivoted_df, by = "id") 

# Unique rows 
unique_hrct <- anti_join(radio_and_clinical_data, pivoted_df, by = "id")
num_unique_hrct <- nrow(unique_hrct)
print(num_unique_hrct) #n=143 
#These 143 patients do not have comorb diagnosis so do not have any comorbidities 


#Creating subclinical grouping variables ####
#fibrotic disease grouping 
#subclinical: no ild but fibrotic disease = Y 
#clinical fibrotic disease: ild regardless of fibrotic disease 
#clean: no ild, fibrotic disease = N 

combined_data <- combined_data %>%
  mutate(
    fibrotic_col = case_when(
      ild == 'yes' ~ 'clinical',
      fibrotic_disease == 'Y' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'subclinical',
      fibrotic_disease == 'N' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'clean'
    ),
    fibrotic_col = factor(fibrotic_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(combined_data$fibrotic_col)

#interstitial disease grouping 
#subclinical: no ild but interstitial disease = Y 
#clinical interstitial disease: ild regardless of interstitial disease 
#clean: no ild, interstitial disease = N 

combined_data <- combined_data %>%
  mutate(
    interstitial_col = case_when(
      ild == 'yes' ~ 'clinical',
      interstitial_like_change == 'Y' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'subclinical',
      interstitial_like_change == 'N' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'clean'
    ),
    interstitial_col = factor(interstitial_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(combined_data$interstitial_col)

#emphysema grouping 
#subclinical: no copd butemphysema_col = Y 
#clinical: copd regardless ofemphysema_col
#clean: no copd,emphysema_col = N 
# Here I am not filtering for PFT as this is what we are investigating! 

combined_data <- combined_data %>%
  mutate(
   emphysema_col = case_when(
      copd == 'yes' ~ 'clinical',
     emphysema == 'Y' & (copd == 'no' | copd == '' | is.na(copd)) ~ 'subclinical',
     emphysema == 'N' & (copd == 'no' | copd == '' | is.na(copd)) ~ 'clean'
    ),
   emphysema_col = factor(emphysema_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(combined_data$emphysema_col)

# independent variables
radio_var <- c("fibrotic_col", "interstitial_col", "emphysema_col")

#rename them 
for (v in radio_var) {
  combined_data[[v]] <- factor(
    combined_data[[v]],
    levels = c("clean", "subclinical", "clinical"),
    labels = c("No RC", "Subclinical RC", "Clinical RC")
  )
}

# dependent variables (significant after FDR)
clinical_vars <- c("age_diagnosis", "CCI_adj_score", 
                   "ep_1_oxygen_saturation_pre", 
                   "lf_dlco", "smwd")

# Age ####
p1 <- ggplot(combined_data, aes(x = fibrotic_col, y = age_diagnosis, fill = fibrotic_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Age at diagnosis by fibrosis on HRCT/CTPA",
    x = "Fibrosis on HRCT/CTPA and/or clinical diagnosis",
    y = "Age at diagnosis",
    tag = "A"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$age_diagnosis, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" < 0.001"), 
           hjust = 1, vjust = 1, size = 4)
print(p1)
ggsave("clinical analyses/plots/clin_A_age.png", 
       plot = p1, width = 6, height = 6, dpi = 1200)


# Comorbidities ####
p2 <- ggplot(combined_data, aes(x =emphysema_col, y = CCI_adj_score, fill =emphysema_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Comorbidity index by Emphysema on HRCT/CTPA",
    x = "Emphysema on HRCT/CTPA and/or clinical diagnosis",
    y = "Charlson comorbidity index",
    tag = "B"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$CCI_adj_score, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" < 0.001"), 
           hjust = 1, vjust = 1, size = 4)
print(p2)
ggsave("clinical analyses/plots/clin_B_age.png", 
       plot = p2, width = 6, height = 6, dpi = 1200)


# SpO2 ####
p3 <- ggplot(combined_data, aes(x = emphysema_col, y = ep_1_oxygen_saturation_pre, fill = emphysema_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Pre-6m walk oxygen saturation by \nemphysema on HRCT/CTPA",
    x = "Emphysema on HRCT/CTPA and/or diagnosis ",
    y = "Pre-6m walk oxygen saturation (%)",
    tag = "C"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$ep_1_oxygen_saturation_pre, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" < 0.001"), 
           hjust = 1, vjust = 1, size = 4)
print(p3)
ggsave("clinical analyses/plots/clin_C_spo2.png", 
       plot = p3, width = 6, height = 6, dpi = 1200)


p4 <- ggplot(combined_data, aes(x = fibrotic_col, y = ep_1_oxygen_saturation_post, fill = fibrotic_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Post-6m walk oxygen saturation by \nfibrosis change on HRCT/CTPA",
    x = "Fibrosis on HRCT/CTPA",
    y = "Post-6m walk oxygen saturation (%)",
    tag = "D"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$ep_1_oxygen_saturation_post, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" = 0.03"), 
           hjust = 1, vjust = 1, size = 4)
print(p4)
ggsave("clinical analyses/plots/clin_D_spo2.png", 
       plot = p4, width = 6, height = 6, dpi = 1200)

#DLCO ####
p5 <- ggplot(combined_data, aes(x = fibrotic_col, y = lf_dlco, fill = fibrotic_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Diffusion capacity for carbon monoxide \nby fibrosis on HRCT/CTPA",
    x = "Fibrosis on HRCT/CTPA and/or clinical diagnosis",
    y = "DLCO (%)",
    tag = "E"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$lf_dlco, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" < 0.001"), 
           hjust = 1, vjust = 1, size = 4)
print(p5)
ggsave("clinical analyses/plots/clin_E_dlco.png", 
       plot = p5, width = 6, height = 6, dpi = 1200)

p6 <- ggplot(combined_data, aes(x = interstitial_col, y = lf_dlco, fill = interstitial_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Diffusion capacity for carbon monoxide \nby interstitial change on HRCT/CTPA",
    x = "Interstitial change on HRCT/CTPA and/or clinical diagnosis",
    y = "DLCO (%)",
    tag = "F"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$lf_dlco, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" < 0.001"), 
           hjust = 1, vjust = 1, size = 4)
print(p6)
ggsave("clinical analyses/plots/clin_F_dlco.png", 
       plot = p6, width = 6, height = 6, dpi = 1200)

p7 <- ggplot(combined_data, aes(x = emphysema_col, y = lf_dlco, fill = emphysema_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "Diffusion capacity for carbon monoxide \nby Emphysema on HRCT/CTPA",
    x = "Emphysema on HRCT/CTPA and/or clinical diagnosis",
    y = "DLCO (%)",
    tag = "G"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$lf_dlco, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*" < 0.001"), 
           hjust = 1, vjust = 1, size = 4)
print(p7)
ggsave("clinical analyses/plots/clin_H_dlco.png", 
       plot = p7, width = 6, height = 6, dpi = 1200)


p8 <- ggplot(combined_data, aes(x = emphysema_col, y = smwd, fill = emphysema_col)) + 
  geom_boxplot(color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "6-minute walk distance \nby Emphysema on HRCT/CTPA",
    x = "Emphysema on HRCT/CTPA and/or clinical diagnosis",
    y = "6-minute walk distance (m)",
    tag = "H"
  ) +
  theme_minimal() + 
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 2.2, y = max(combined_data$smwd, na.rm = TRUE), 
           label = expression(italic(p)[FDR]*"  = 0.004"), 
           hjust = 1, vjust = 1, size = 4)
print(p8)
ggsave("clinical analyses/plots/clin_I_smwd.png", 
       plot = p8, width = 6, height = 6, dpi = 1200)


#Patch ####
library(patchwork)
combined_plot <- (p1 | p2 ) / 
  (p3 | p4 ) /
  (p5 | p6) / 
  (p7 | p8)

print(combined_plot)
ggsave("clinical analyses/plots/clin_combined.png", 
       plot = combined_plot, width = 15, height = 24, dpi = 600)

