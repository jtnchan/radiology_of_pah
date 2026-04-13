#This script was written to compare survival outcomes between different radiological groups: 
# "fibrotic_disease",
# "interstitial_like_change",
# "inflammatory",
# "Emphysema"

#For each variable: 
# check incident/prevalent chi squared 
# survival kaplan meier 
# cox regression: sex+age+bmi+cci; sex+age; sex+age+COPD-adjusted CCI (final)

#Added in a grouping variable to compare 
# clinical vs subclinical vs clean manifestations of disease 
# except for inflammatory, which has no diagnostic correlate 

#Load data ####
library(dplyr)
library(tidyr)
library(survival)
library(survminer)
library(broom)
library(ggplot2)
library(adjustedCurves)
library(riskRegression)
library(pammtools)
library(gridExtra)
library(cowplot)

combined_data <- read_csv("combined_data.csv")

#Prepare data ####
#setting clinical column names 
clinical_cols <- c("id", "sex", "age_diagnosis","bs_bmi","CCI_adj_score", "hb_pvr_calc", "hb_rap_m", 
                   "diagnosis_date", "sub_cause", "sub_date", "centre_name")

#setting radiological column names 
radio_cols <- c(
  "fibrotic_disease",
  "interstitial_like_change",
  "broad_interstitial",
  "inflammatory",
  "Emphysema"
)

#select clinical variables of interest (eg getting rid of test done/not done, test date) and radiological variables 
cdf <- combined_data %>%
  select(all_of(clinical_cols), all_of(radio_cols))


#remove those from international centres ie centre_name = NA 
cdf <- cdf %>% 
  filter(!is.na(centre_name))
 

#add in CCI score without COPD ####
CCI_score_without_COPD <- read_csv("CCI_without_COPD_hrctOnly.csv")

cdf <- left_join(cdf, CCI_score_without_COPD, by = "id")
 

#joining incident and prevalent data
incident_and_prevalent_cases <- readRDS("incident_and_prevalent_cases.rds")

#checking for missing NA 
any(is.na(incident_and_prevalent_cases$prevalent12months))
# FALSE

#recode as factor 
incident_and_prevalent_cases$prevalent12months <- as.factor(incident_and_prevalent_cases$prevalent12months)
summary(incident_and_prevalent_cases$prevalent12months)

#checking missing data 
HRCT_patients_without_incidentPrevalent <- cdf %>% anti_join(incident_and_prevalent_cases, by = "id")
HRCT_patients_without_incidentPrevalent
print(nrow((HRCT_patients_without_incidentPrevalent)))

#Prepare variables for survival analysis ####
#remove the outdated census data 
cdf <- cdf %>%
  select(-sub_date, -sub_cause)

#merge in updated census data 
Cenus_1Dec_2023_UK_PAH_cohort <- readRDS("Cenus_1Dec_2023_UK_PAH_cohort.rds")

cdf <- cdf %>%
  left_join(Cenus_1Dec_2023_UK_PAH_cohort, by = "id")

cdf <- cdf %>%
  rename(
    sub_cause = census_cause,
    sub_date  = death_or_census_date
  )


#creating variables 
cdf$diagnosis_date <- as.Date(cdf$diagnosis_date)

cdf$sub_date <- as.Date(cdf$sub_date)

cdf$death_date <- as.Date(ifelse(cdf$sub_cause == "death", 
                                 cdf$sub_date, 
                                 NA))

# censor date
cdf$censor_date <- as.Date("01-12-2023", format="%d-%m-%Y")
str(cdf)

# YearsDiagDeath
cdf$YearsDiagDeath <- ifelse(is.na(cdf$sub_cause) | cdf$sub_cause != "death",
                             as.numeric(difftime(cdf$censor_date, cdf$diagnosis_date, units="days")) / 365.25,
                             ifelse(!is.na(cdf$death_date),
                                    as.numeric(difftime(cdf$death_date, cdf$diagnosis_date, units="days")) / 365.25,
                                    NA))

# event indicator
cdf$event_indicator <- ifelse(grepl('death', tolower(cdf$sub_cause)), 1, 0)

# set survival to 15y
cdf$event_indicator <- ifelse(cdf$YearsDiagDeath >15, 0, cdf$event_indicator)
cdf$YearsDiagDeath <- ifelse(cdf$YearsDiagDeath >15, 15, cdf$YearsDiagDeath)


# remove those with negative survival years (aka diagnosed after census date July 2022)
cdf <- cdf %>%
  filter(YearsDiagDeath >= 0)

cdf <- cdf %>%
  select(1:which(names(cdf) == "sub_date"), 
         diagnosis_date, death_date, YearsDiagDeath, event_indicator, censor_date,
         everything())

#Remove those with no incident/prevalent data 
cdf <- left_join(cdf, incident_and_prevalent_cases, by = "id")
cdf <- cdf %>% filter(!is.na(cdf$prevalent12months))


# Add in comorbidity data ####
comorb_fulldata <- readRDS("cleaned_comorbidity_dataV2_20Dec2023.rds")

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
  ) #n=1216 

ncol(pivoted_df)
pivoted_df[, 2:970] <- lapply(pivoted_df[, 2:970], as.factor) 


#merging with cdf and clinical data 
cdf <- left_join(cdf, pivoted_df, by = "id") 

# Unique rows in cdf
unique_hrct <- anti_join(cdf, pivoted_df, by = "id")
num_unique_hrct <- nrow(unique_hrct)
print(num_unique_hrct)
#These 60 patients do not have comorb diagnosis so do not have any comorbidities 

#Fibrotic_disease ####
#fibrotic disease grouping 
#subclinical: no ild but fibrotic disease = Y 
#clinical fibrotic disease: ild regardless of fibrotic disease 
#clean: no ild, fibrotic disease = N 

cdf <- cdf %>%
  mutate(
    fibrotic_col = case_when(
      ild == 'yes' ~ 'clinical',
      fibrotic_disease == 'Y' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'subclinical',
      fibrotic_disease == 'N' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'clean'
    ),
    fibrotic_col = factor(fibrotic_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(cdf$fibrotic_col)

#1. checking incident and prevalent data for fibrosis ####
#chi-squared
contingency_table <- table(cdf$fibrotic_col, cdf$prevalent12months) 
print(contingency_table)

chi_result <- chisq.test(contingency_table) 
print(chi_result)

#2. formal survival analysis based on fibrotic disease ####
# create survival object
soc1 <- Surv(time = cdf$YearsDiagDeath, event = cdf$event_indicator, type = 'right')

# fit the Kaplan-Meier model
soc2 <- survfit(soc1 ~ fibrotic_col, data = cdf)

# plot Kaplan-Meier survival curves
#check the order of fibrotic_disease levels 
levels(cdf$fibrotic_col)

p <- ggsurvplot(soc2, data = cdf,
                pval = TRUE,
                pval.method = TRUE,
                risk.table = TRUE,
                conf.int = TRUE,
                xlab = 'Time since diagnosis (years)',
                title = 'Survival Differences Based on Fibrosis (HRCT)',
                xlim = c(0, 15),
                legend.title = '',
                break.x.by = 1,
                legend.labs = c('clinical fibrosis', 'subclinical fibrosis', 'clean'),
                palette = c('#D95F02', '#377EB8', '#984EA3'))


print(p)

# combine plot & risk table
combined_plot <- grid.arrange(p$plot, p$table, ncol = 1, heights = c(3, 1))

# add figure label
final_plot <- ggdraw() + 
  draw_plot(combined_plot) + 
  draw_label("A", x = 0.02, y = 0.98, hjust = 0, vjust = 1, fontface = "bold", size = 14)
print(final_plot)
p1 <- final_plot


#3. cox analysis based on fibrotic disease ####
#age, sex, bmi, CCI 
# fit cox model
cdf$fibrotic_col <- relevel(cdf$fibrotic_col, ref = "clean")
cox <- coxph(soc1 ~ fibrotic_col + age_diagnosis + sex + bs_bmi + CCI_adj_score, data = cdf)
summary(cox)

#4. cox analysis based on age and sex only ####
# fit cox model
cox <- coxph(soc1 ~ fibrotic_col + age_diagnosis + sex, data = cdf)
summary(cox)


# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#5. cox analysis based on age, sex and non-pulmonary CCI ####
#age, sex, CCI 
# fit cox model
cox <- coxph(soc1 ~ fibrotic_col + age_diagnosis + sex + CCI_adj_score_wo_COPD, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))
print(p)

# modify y-axis labels
# rename
cdf.fibrosis <- cdf %>%
  rename("Fibrosis on HRCT" = fibrotic_col,
         "Age at Diagnosis" = age_diagnosis,
         "Sex" = sex,
         "Non-pulmonary Comorbidity Index" = CCI_adj_score_wo_COPD)
cox <- coxph(soc1 ~ `Fibrosis on HRCT` + `Age at Diagnosis` + `Sex` + `Non-pulmonary Comorbidity Index`, 
             data = cdf.fibrosis)
summary(cox)
p <- ggforest(cox, data = model.frame(cox), fontsize = 0.9)
forestP <- p + theme_minimal() +
  theme(
    text = element_text(family = "Helvetica", size = 10),
    axis.text = element_text(size = 8, color = "black"), 
    axis.title = element_text(size = 8),  
    panel.grid.major = element_blank(), 
    plot.tag = element_text(face = "bold", colour = "black") 
  ) + 
  labs(tag = "B") 

p2 <- forestP
p2

# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#Interstitial_like_change ####
#interstitial disease grouping 
#subclinical: no ild but interstitial disease = Y 
#clinical interstitial disease: ild regardless of interstitial disease 
#clean: no ild, interstitial disease = N 

cdf <- cdf %>%
  mutate(
    interstitial_col = case_when(
      ild == 'yes' ~ 'clinical',
      interstitial_like_change == 'Y' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'subclinical',
      interstitial_like_change == 'N' & (ild == 'no' | ild == '' | is.na(ild)) ~ 'clean'
    ),
    interstitial_col = factor(interstitial_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(cdf$interstitial_col)


#1. checking incident and prevalent data between Interstitial_like_change and non-Interstitial_like_change ####
#chi-squared
contingency_table <- table(cdf$interstitial_col, cdf$prevalent12months)
print(contingency_table)
chi_result <- chisq.test(contingency_table)
print(chi_result)

#2. formal survival analysis based on interstitial change ####
# survival object
soc1 <- Surv(time = cdf$YearsDiagDeath, event = cdf$event_indicator, type = 'right')

# fit the Kaplan-Meier model
soc2 <- survfit(soc1 ~ interstitial_col, data = cdf)

# plot Kaplan-Meier survival curves
#check the order of interstitial_like_change levels 
levels(cdf$interstitial_col)
# [1] "clinical"    "subclinical" "clean"      

p <- ggsurvplot(soc2, data = cdf,
                pval = TRUE,
                pval.method = TRUE,
                risk.table = TRUE,
                conf.int = TRUE,
                xlab = 'Time since diagnosis (years)',
                title = 'Survival Differences Based on Interstitial change (HRCT)',
                xlim = c(0, 15),
                legend.title = '',
                break.x.by = 1,
                legend.labs = c('clinical interstitial change', 'subclinical interstitial change', 'clean'),
                palette = c('#D95F02', '#377EB8', '#984EA3'))

print(p)

# combine plot & risk table
combined_plot <- grid.arrange(p$plot, p$table, ncol = 1, heights = c(3, 1))


# add figure label
final_plot <- ggdraw() + 
  draw_plot(combined_plot) + 
  draw_label("C", x = 0.02, y = 0.98, hjust = 0, vjust = 1, fontface = "bold", size = 14)
print(final_plot)
p3 <- final_plot

#3. cox analysis based on interstitial change ####
#need to relevel 
cdf$interstitial_col <- relevel(cdf$interstitial_col, ref = "clean")
# "clean"       "clinical"    "subclinical"

# fit cox model
cox <- coxph(soc1 ~ interstitial_col + age_diagnosis + sex + bs_bmi + CCI_adj_score, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))
p

# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#4. cox analysis based on age and sex only ####
# fit cox model
cox <- coxph(soc1 ~ interstitial_col + age_diagnosis + sex, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))
p


#5. cox analysis based on age, sex and non-pulmonary CCI ####
#age, sex, CCI 
# fit cox model
cox <- coxph(soc1 ~ interstitial_col + age_diagnosis + sex + CCI_adj_score_wo_COPD, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))
p



# modify y-axis labels
# rename
cdf.interstitial <- cdf %>%
  rename("Interstitial change on HRCT" = interstitial_col,
         "Age at Diagnosis" = age_diagnosis,
         "Sex" = sex,
         "Non-pulmonary Comorbidity Index" = CCI_adj_score_wo_COPD)
cox <- coxph(soc1 ~ `Interstitial change on HRCT` + `Age at Diagnosis` + `Sex` + `Non-pulmonary Comorbidity Index`, 
             data = cdf.interstitial)
summary(cox)
p <- ggforest(cox, data = model.frame(cox), fontsize = 0.9)
forestP <- p + theme_minimal() +
  theme(
    text = element_text(family = "Helvetica", size = 10),
    axis.text = element_text(size = 8, color = "black"), 
    axis.title = element_text(size = 8),  
    panel.grid.major = element_blank(), 
    plot.tag = element_text(face = "bold", colour = "black") 
  ) + 
  labs(tag = "D") 
forestP
p4 <- forestP


# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#inflammatory ####
#1. checking incident and prevalent data between inflammatory and non-inflammatory ####
#chi-squared
contingency_table <- table(cdf$inflammatory, cdf$prevalent12months)
chi_result <- chisq.test(contingency_table)
print(chi_result)

cdf$inflammatory <- factor(cdf$inflammatory)
summary(cdf$inflammatory)

#2. formal survival analysis based on inflammatory ####
# survival object
soc1 <- Surv(time = cdf$YearsDiagDeath, event = cdf$event_indicator, type = 'right')

# fit the Kaplan-Meier model
soc2 <- survfit(soc1 ~ inflammatory, data = cdf)

# plot Kaplan-Meier survival curves
#check the order of inflammatory levels 
levels(cdf$inflammatory)
# [1] "N" "Y"

p <- ggsurvplot(soc2, data = cdf,
                pval = TRUE,
                pval.method = TRUE,
                risk.table = TRUE,
                conf.int = TRUE,
                xlab = 'Time since diagnosis (years)',
                title = 'Survival Differences Based on Inflammatory change (HRCT)',
                xlim = c(0, 15),
                legend.title = '',
                break.x.by = 1,
                legend.labs = c('No inflammatory', 'inflammatory'),
                palette = c('#D95F02', '#377EB8'))

print(p)

# combine plot & risk table
combined_plot <- grid.arrange(p$plot, p$table, ncol = 1, heights = c(3, 1))

# add figure label
final_plot <- ggdraw() + 
  draw_plot(combined_plot) + 
  draw_label("E", x = 0.02, y = 0.98, hjust = 0, vjust = 1, fontface = "bold", size = 14)
print(final_plot)
p5 <- final_plot

#3. cox analysis based on inflammatory ####
# fit cox model
cox <- coxph(soc1 ~ inflammatory + age_diagnosis + sex + bs_bmi + CCI_adj_score, data = cdf)
summary(cox)

p <- ggforest(cox, data = model.frame(cox))


# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#4. cox analysis based on age and sex only ####
# fit cox model
cox <- coxph(soc1 ~ inflammatory + age_diagnosis + sex, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))


# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)

#5. cox analysis based on age, sex and non-pulmonary CCI ####
#age, sex, CCI 
# fit cox model
cox <- coxph(soc1 ~ inflammatory + age_diagnosis + sex + CCI_adj_score_wo_COPD, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))

# modify y-axis labels
# rename
cdf.inflammatory <- cdf %>%
  rename("Inflammatory change on HRCT" = inflammatory,
         "Age at Diagnosis" = age_diagnosis,
         "Sex" = sex,
         "Non-pulmonary Comorbidity Index" = CCI_adj_score_wo_COPD)

cox <- coxph(soc1 ~ `Inflammatory change on HRCT` + `Age at Diagnosis` + `Sex` + `Non-pulmonary Comorbidity Index`, 
             data = cdf.inflammatory)
summary(cox)
p <- ggforest(cox, data = model.frame(cox), fontsize = 0.9)
forestP <- p + theme_minimal() +
  theme(
    text = element_text(family = "Helvetica", size = 10),
    axis.text = element_text(size = 8, color = "black"), 
    axis.title = element_text(size = 8),  
    panel.grid.major = element_blank(), 
    plot.tag = element_text(face = "bold", colour = "black") 
  ) + 
  labs(tag = "F") 

p6 <- forestP
p6


# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)



#Emphysema ####
#add in Pulmonary function test data (need this for diagnostic criteria for COPD)
# FEV₁/FVC ratio of <0.7 
cdf <- left_join(cdf, select(combined_data, id, fev1_fvc), by = "id")
summary(cdf$fev1_fvc)

#emphysema grouping 
#subclinical: no copd or FEV1/FVC>0.7 but emphysema = Y 
#clinical: copd or FEV1/FVC<0.7 regardless of emphysema
#clean: no copd, emphysema = N 

cdf <- cdf %>%
  mutate(
    emphysema_col = case_when(
      copd == 'yes' | fev1_fvc < 0.7 ~ 'clinical',
      Emphysema == 'Y' & (fev1_fvc >= 0.7 | copd == 'no' | copd == '' | is.na(copd)) ~ 'subclinical',
      Emphysema == 'N' & (copd == 'no' | copd == '' | is.na(copd)) ~ 'clean'
    ),
    emphysema_col = factor(emphysema_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(cdf$emphysema_col)

#1. checking incident and prevalent data between Emphysema and non-Emphysema ####
#chi-squared
contingency_table <- table(cdf$emphysema_col, cdf$prevalent12months)
print(contingency_table)
chi_result <- chisq.test(contingency_table)
print(chi_result)

#2. formal survival analysis based on Emphysema ####
# survival object
soc1 <- Surv(time = cdf$YearsDiagDeath, event = cdf$event_indicator, type = 'right')

# fit the Kaplan-Meier model
soc2 <- survfit(soc1 ~ emphysema_col, data = cdf)

# plot Kaplan-Meier survival curves
#check the order of Emphysema levels 
levels(cdf$emphysema_col)
# [1] "clinical"    "subclinical" "clean"   

p <- ggsurvplot(soc2, data = cdf,
                pval = TRUE,
                pval.method = TRUE,
                risk.table = TRUE,
                conf.int = TRUE,
                xlab = 'Time since diagnosis (years)',
                title = 'Survival Differences Based on Emphysema (HRCT)',
                xlim = c(0, 15),
                legend.title = '',
                break.x.by = 1,
                legend.labs = c('clinical emphysema', 'subclinical emphysema', 'clean'),
                palette = c('#D95F02', '#377EB8', '#984EA3'))

print(p)

# combine plot & risk table
combined_plot <- grid.arrange(p$plot, p$table, ncol = 1, heights = c(3, 1))


# add figure label
final_plot <- ggdraw() + 
  draw_plot(combined_plot) + 
  draw_label("G", x = 0.02, y = 0.98, hjust = 0, vjust = 1, fontface = "bold", size = 14)
print(final_plot)
p7 <- final_plot

#3. cox analysis based on Emphysema ####
#relevel 
cdf$emphysema_col <- relevel(cdf$emphysema_col, ref = "clean")

# fit cox model
cox <- coxph(soc1 ~ emphysema_col + age_diagnosis + sex + bs_bmi + CCI_adj_score, data = cdf)
summary(cox)

p <- ggforest(cox, data = model.frame(cox))
p


# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#4. cox analysis based on age and sex only ####
# fit cox model
cox <- coxph(soc1 ~ emphysema_col + age_diagnosis + sex, data = cdf)
summary(cox)

# forest plot
p <- ggforest(cox, data = model.frame(cox))
p

# proportional hazards
cox.zph_test <- cox.zph(cox)
print(cox.zph_test)

# Schoenfeld residuals
plot(cox.zph_test)


#5. cox analysis based on age, sex and non-pulmonary CCI ####
#age, sex, CCI 
# fit cox model
cox <- coxph(soc1 ~ emphysema_col + age_diagnosis + sex + CCI_adj_score_wo_COPD, data = cdf)
summary(cox)


# forest plot
p <- ggforest(cox, data = cdf)
p


# modify y-axis labels
# rename
cdf.emphysema <- cdf %>%
  rename("Emphysema on HRCT" = emphysema_col,
         "Age at Diagnosis" = age_diagnosis,
         "Sex" = sex,
         "Non-pulmonary Comorbidity Index" = CCI_adj_score_wo_COPD)
cox <- coxph(soc1 ~ `Emphysema on HRCT` + `Age at Diagnosis` + `Sex` + `Non-pulmonary Comorbidity Index`, 
             data = cdf.emphysema)
summary(cox)
p <- ggforest(cox, data = model.frame(cox), fontsize = 0.9)
forestP <- p + theme_minimal() +
  theme(
    text = element_text(family = "Helvetica", size = 10),
    axis.text = element_text(size = 8, color = "black"), 
    axis.title = element_text(size = 8),  
    panel.grid.major = element_blank(), 
    plot.tag = element_text(face = "bold", colour = "black") 
  ) + 
  labs(tag = "H") 

p8 <- forestP
p8


# combined plots ####
library(patchwork) 
final_plot <- (p1 | p2 ) / (p3 | p4) / (p5 | p6) / (p7 | p8)  +
  plot_layout(guides = "collect") &  # Collects legends into one
  theme(legend.position = "none")  # Places legend below
final_plot


