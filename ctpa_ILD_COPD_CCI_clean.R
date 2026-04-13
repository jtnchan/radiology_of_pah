#ctpa_ILD_COPD_CCI_300625.R ####
#This script is for identifying those with change on CTPA and those with actual diagnoses 
# of relevant clinical comorbidities like ILD and COPD
# taking into account also COPD GOLD diagnostic criteria 


#Load data ####
library(dplyr)
library(tidyr)
library(ggplot2)
library(googledrive)
library(readr)

comorb_fulldata <- readRDS(temp_file)

#understanding what pulmonary comorbs are present in this cohort 
unique_comorbs <- comorb_fulldata %>%
  filter(pulmonary == "yes") %>%
  distinct(cfh_comorbid_disease_diagnosis) %>%
  pull(cfh_comorbid_disease_diagnosis)

print(unique_comorbs)
# [1] "copd"                                              "asthma"                                           
# [3] "ards"                                              "LTx"                                              
# [5] "ild"                                               "blind ending bronchus"                            
# [7] "alveolar hypoventilation"                          "type 2 respiratory failure"                       
# [9] "haemoptysis"                                       "sarcoidosis"                                      
# [11] "bronchiectasis"                                    "pleural_effusion"                                 
# [13] "hypoxia"                                           "pleural plaque"                                   
# [15] "bronchiolitis"                                     "hypersensitivity pneumonitis"                     
# [17] "restrictive lung function"                         "alpha 1 antitrypsin deficiency"                   
# [19] "respiratory failure"                               "asbestos related pleural parenchymal lung disease"
# [21] "chronic respiratory failure"                       "occupation lung disease" 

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

#merging with ctpa data 
ctpa <- read.csv("ctpa_clean.csv", stringsAsFactors=T) 
combined_data <- left_join(ctpa, pivoted_df, by = "id") 

# Unique rows in ctpa
unique_ctpa <- anti_join(ctpa, pivoted_df, by = "id")
num_unique_ctpa <- nrow(unique_ctpa)
print(num_unique_ctpa)
#Number of rows unique to ctpa: 123
#These 123 patients do not have comorbs. 

colnames(ctpa)
# "COPD.emphysema"
# "interstitial_like_change"
# fibrotic_disease 


#making new groups ####
#123 patients do not have a comorb diagnosis at all, and are represented as "NA"
combined_data <- combined_data %>%
  mutate(across(c(copd, ild), ~ recode(., "no" = "no", "yes" = "yes"))) %>%
  mutate(across(c(copd, ild), ~ replace_na(., "no")))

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

#add in Pulmonary function test data (need this for diagnostic criteria for COPD)
#read in clinical data 
clinical_data <- read.csv("combined_ctpa_clinical_data.csv", stringsAsFactors=T)  

# FEV₁/FVC ratio of <0.7 
combined_data <- left_join(combined_data, select(clinical_data, id, fev1_fvc), by = "id")
summary(combined_data$fev1_fvc)

#emphysema grouping 
#subclinical: no copd but emphysema = Y 
#clinical: copd regardless of emphysema
#clean: no copd, emphysema = N 

combined_data <- combined_data %>%
  mutate(
    emphysema_col = case_when(
      copd == 'yes' | fev1_fvc < 0.7 ~ 'clinical',
      COPD.emphysema == 'Y' & (fev1_fvc > 0.7 | copd == 'no' | copd == '' | is.na(copd)) ~ 'subclinical',
      COPD.emphysema == 'N' & (copd == 'no' | copd == '' | is.na(copd)) ~ 'clean'
    ),
    emphysema_col = factor(emphysema_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(combined_data$emphysema_col)

# make a group as to whether FEV1/FVC is <0.7 
combined_data <- combined_data %>%
  mutate(
    pft_col = case_when(
      !is.na(fev1_fvc) & fev1_fvc < 0.7  ~ "obstructive PFTs",
      !is.na(fev1_fvc) & fev1_fvc >= 0.7 ~ "normal PFTs",
      TRUE ~ NA_character_
    ),
    pft_col = factor(pft_col, levels = c("obstructive PFTs", "normal PFTs"))
  )

summary(combined_data$pft_col)

#Chi squared tests $$$$
#Fibrotic_disease 
#checking fibrotic_disease against ild 
contingency_table <- table(combined_data$fibrotic_disease, combined_data$ild) 
print(contingency_table) 
chi_squared_test <- chisq.test(contingency_table) 
print(chi_squared_test) 

#interstitial_like_change 
#checking against ild 
contingency_table <- table(combined_data$interstitial_like_change, combined_data$ild) 
print(contingency_table) 
chi_squared_test <- chisq.test(contingency_table) 
print(chi_squared_test) 


#Emphysema
#checking emphysema against copd 
contingency_table <- table(combined_data$COPD.emphysema, combined_data$copd) 
print(contingency_table) 
chi_squared_test <- chisq.test(contingency_table) 
print(chi_squared_test) 

#Alluvial plots ####
library(ggalluvial)

#fibrotic_disease
fibrotic_data <- combined_data %>% select("fibrotic_disease",
                                          "copd",
                                          "ild",
                                          "id")

fibrotic_data <- fibrotic_data %>%
  mutate(across(c(copd, ild), ~ recode(.,
                                       "no" = "N",
                                       "yes" = "Y")))

is_alluvia_form(as.data.frame(fibrotic_data), axes = 1:3, silent = TRUE)

fibrotic_data_Y <- fibrotic_data %>%
  filter(fibrotic_disease == "Y")

p1 <- ggplot(fibrotic_data_Y,
             aes(axis1 = fibrotic_disease, 
                 axis2 = ild, 
                 y = 1, fill = ild)) +
  geom_alluvium(width = 1/12) +
  geom_stratum(width = 1/12, fill = "gray", color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  scale_x_discrete(limits = c("fibrotic disease (CTPA)", "ild"),
                   labels = c("Fibrosis on CTPA", "ILD Diagnosis"),
                   expand = c(0, 0.15)) +
  scale_fill_manual(values = c("Y" = "#E41A1C", "N" = "#377EB8"), na.translate = FALSE) +
  theme_minimal()  + 
  annotate("text", x = 1.5, y = 25, label = expression(italic("p <0.001")), size = 3, color = "black") + #p=4.608e-09
  labs(title = "Fibrosis (on CTPA) and \ninterstitial lung disease diagnoses",
       y = "Number of patients",
       x = NULL) + 
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  labs(tag = "A")


p1

ggsave("subclinical_ctpa_alluvial_fibrosis.png", 
       plot = p1, width = 6, height = 6, dpi = 1200)


#interstitial_like_change
interstitial_data <- combined_data %>% select("interstitial_like_change",
                                              "copd",
                                              "ild",
                                              "id")

interstitial_data <- interstitial_data %>%
  mutate(across(c(copd, ild), ~ recode(.,
                                       "no" = "N",
                                       "yes" = "Y")))

interstitial_data_Y <- interstitial_data %>%
  filter(interstitial_like_change == "Y")

p2 <- ggplot(interstitial_data_Y,
             aes(axis1 = interstitial_like_change, 
                 axis2 = ild, 
                 y = 1, fill = ild)) +
  geom_alluvium(width = 1/12) +
  geom_stratum(width = 1/12, fill = "gray", color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  scale_x_discrete(limits = c("interstitial-like change (CTPA)", "ild"),
                   labels = c("Interstitial change on CTPA", "ILD Diagnosis"),
                   expand = c(0, 0.15)) +
  scale_fill_manual(values = c("Y" = "#E41A1C", "N" = "#377EB8"), na.translate = FALSE) +
  theme_minimal() + 
  annotate("text", x = 1.5, y = 180, label = expression(italic("p = 0.83")), size = 3, color = "black") +  #p=0.02059
  labs(title = "Interstitial change (on CTPA) and \ninterstitial lung disease diagnoses",
       y = "Number of patients",
       x = NULL) + 
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  labs(tag = "B")
p2
ggsave("subclinical_alluvial_interstitial.png", 
       plot = p2, width = 6, height = 6, dpi = 1200)


#Emphysema
Emphysema_data <- combined_data %>% select("COPD.emphysema",
                                           "copd",
                                           "ild",
                                           "id",
                                           "pft_col")

Emphysema_data <- Emphysema_data %>%
  mutate(across(c(copd, ild), ~ recode(.,
                                       "no" = "N",
                                       "yes" = "Y")))

Emphysema_data <- Emphysema_data %>%
  mutate(pft_col = as.character(pft_col),
         pft_col = replace_na(pft_col, "Not available"),
         pft_col = factor(pft_col))

summary(Emphysema_data$pft_col)

Emphysema_data_Y <- Emphysema_data %>%
  filter(COPD.emphysema == "Y")

p3 <- ggplot(Emphysema_data_Y,
             aes(axis1 = COPD.emphysema, 
                 axis2 = copd, 
                 axis3 = pft_col,
                 y = 1, fill = copd)) +
  geom_alluvium(width = 1/12) +
  geom_stratum(width = 1/12, fill = "gray", color = "black") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum))) +
  scale_x_discrete(limits = c("Emphysema (CTPA)", "copd", "pft_col"),
                   labels = c("Emphysema on CTPA", "COPD Diagnosis", "Pulmonary function tests"),
                   expand = c(0, 0.15)) +
  scale_fill_manual(values = c("Y" = "#E41A1C", "N" = "#377EB8"), na.translate = FALSE) +
  annotate("text", x = 1.5, y = 75, label = expression(italic("p = <0.001")), size = 3, color = "black") + #p=<2.2e-16
  labs(title = "Emphysema (on CTPA), pulmonary function tests and \nchronic obstructive pulmonary disease diagnoses",
       y = "Number of patients",
       x = NULL) + 
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  labs(tag = "C")
p3
ggsave("subclinical_alluvial_emphysema.png", 
       plot = p3, width = 6, height = 6, dpi = 1200)


#plots together ####
library(patchwork) 
final_plot <- (p1 | p2 | p3) + 
  plot_layout(guides = "collect") &  
  theme(legend.position = "none")  
final_plot

ggsave("subclinical_alluvial_combined.png", 
       plot = final_plot, width = 15, height = 6, dpi = 600)



