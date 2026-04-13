#This script was written to identify changes in Lung function tests 
# in those without any changes on CTPA compared to those with changes 
# separating these groups into two groups of those with and without lung comorbidities 

#Load data ####
library(dplyr)
library(tidyr)
library(gtsummary)
library(stringr)
library(forcats)
library(googledrive)
library(ggplot2)
library(ggpubr)
library(ggthemes)
library(patchwork)

combined_data <- read.csv("combined_ctpa_clinical_data.csv", stringsAsFactors=T)  
ctpa <- read.csv("ctpa_clean.csv", stringsAsFactors=T) 

#add in comorb data 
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

#removing comorbidities that are not diagnoses but rather presentations, namely: 
# haemoptysis, pleural effusion, restrictive lung function, 
# respiratory failure, chronic respiratory failure, hypoxia, type 2 respiratory failure
# "alveolar hypoventilation", "ards"

# count number of instances 
comorb_fulldata %>% #n=4824
  filter(cfh_comorbid_disease_diagnosis %in% c("hypoxia", "haemoptysis", "pleural_effusion", 
                                               "restrictive lung function", "respiratory failure", 
                                               "chronic respiratory failure", "type 2 respiratory failure",
                                               "alveolar hypoventilation", "ards")) %>%
  count(cfh_comorbid_disease_diagnosis)
#n=36 

#then remove 
filtered_comorbfulldata <- comorb_fulldata %>%
  filter(
    !cfh_comorbid_disease_diagnosis %in% c("hypoxia", "haemoptysis", "pleural_effusion", 
                                           "restrictive lung function", "respiratory failure", 
                                           "chronic respiratory failure", "type 2 respiratory failure",
                                           "alveolar hypoventilation", "ards")
  ) #n = 4824-36 = 4788 

comorb_pulm_unique <- filtered_comorbfulldata %>%
  group_by(id) %>%
  summarize(diagnoses = paste(cfh_comorbid_disease_diagnosis, collapse = ", ")) #n=1214 

#identify those with any pulmonary comorbidity 
pulm_comorbidities_list <- c("copd", "asthma", "LTx", "ild", "blind ending bronchus",
                             "sarcoidosis", "bronchiectasis",
                             "pleural plaque", "bronchiolitis", "hypersensitivity pneumonitis",
                             "alpha 1 antitrypsin deficiency", "asbestos related pleural parenchymal lung disease",
                             "occupation lung disease")

comorb_pulm_unique <- comorb_pulm_unique %>%
  mutate(
    pulmonary = ifelse(str_detect(diagnoses, paste(pulm_comorbidities_list, collapse = "|")), "yes", "no")
  ) %>%
  mutate(pulmonary = as.factor(pulmonary))



#Identify those with changes on CTPA 
parenchymal_changes_cols <- c("COPD.emphysema", "interstitial_like_change", "fibrotic_disease")

combined_data <- combined_data %>% 
  mutate(parenchymal_disease = ifelse(rowSums(across(all_of(parenchymal_changes_cols), ~ . == "Y")) > 0, "Y", "N"))

combined_data <- left_join(combined_data, comorb_pulm_unique, by = "id") 


# checking missing comorb data: find IDs that are in combined_data but not in comorb_pulm_unique
combined_data_ids <- unique(combined_data$id)
comorb_unique_ids <- unique(comorb_fulldata$id)
ids_not_in_comorb <- setdiff(combined_data_ids, comorb_unique_ids)
length(ids_not_in_comorb) 
#n=123 do not have a comorbidity diagnosis at all. This means that they do not have comorbidities. 

#set those without comorbidity diagnosis to no pulmonary comorbidity 

summary(combined_data$pulmonary)
combined_data <- combined_data %>%
  mutate(pulmonary = as.factor(if_else(is.na(pulmonary), "no", pulmonary)))

summary(combined_data$pulmonary)

#Identifying sub groups ####
no_parenchymal_on_ctpa_and_pulm <- filter(combined_data, (parenchymal_disease == "N" & pulmonary == "yes")) 
no_parenchymal_on_ctpa_not_pulm <- filter(combined_data, (parenchymal_disease == "N" & pulmonary == "no")) 
ctpa_and_pulm <- filter(combined_data, (parenchymal_disease == "Y" & pulmonary == "yes")) 
ctpa_not_pulm <- filter(combined_data, (parenchymal_disease == "Y" & pulmonary == "no"))
#n=730 TOTAL

#Summarise changes in Lung function tests  ####
# calculate FEV1/FVC ratio 
ctpa_and_pulm$lf_fev1byfvc_pc <- ctpa_and_pulm$lf_fev1_pc/ctpa_and_pulm$lf_fvc_pc
ctpa_not_pulm$lf_fev1byfvc_pc <- ctpa_not_pulm$lf_fev1_pc/ctpa_not_pulm$lf_fvc_pc
no_parenchymal_on_ctpa_and_pulm$lf_fev1byfvc_pc <- no_parenchymal_on_ctpa_and_pulm$lf_fev1_pc/no_parenchymal_on_ctpa_and_pulm$lf_fvc_pc
no_parenchymal_on_ctpa_not_pulm$lf_fev1byfvc_pc <- no_parenchymal_on_ctpa_not_pulm$lf_fev1_pc/no_parenchymal_on_ctpa_not_pulm$lf_fvc_pc


columns_to_summarize <- c("lf_fev1_liters",
                          "lf_fev1_pc",
                          "lf_fev1_z_score",
                          "lf_fvc_liters",
                          "lf_fvc_pc",
                          "lf_fvc_z_score",
                          "lf_tlc_liters",
                          "lf_tlc_pc",
                          "lf_tlc_z_score",
                          "lf_kco_mmol",
                          "lf_kco_pc",
                          "lf_kco_z_score",
                          "lf_va_liters",
                          "lf_va_pc",
                          "lf_va_z_score",
                          "lf_dlco",
                          "lf_fev1byfvc_pc")

# generate summary for each dataset
summary_results_2 <- lapply(ctpa_and_pulm[columns_to_summarize], summary)
summary_results_3 <- lapply(ctpa_not_pulm[columns_to_summarize], summary)
summary_results_4 <- lapply(no_parenchymal_on_ctpa_and_pulm[columns_to_summarize], summary)
summary_results_5 <- lapply(no_parenchymal_on_ctpa_not_pulm[columns_to_summarize], summary)

# convert each summary into df
summary_df_2 <- do.call(rbind, lapply(summary_results_2, function(x) {
  as.data.frame(as.list(x))
}))
summary_df_3 <- do.call(rbind, lapply(summary_results_3, function(x) {
  as.data.frame(as.list(x))
}))
summary_df_4 <- do.call(rbind, lapply(summary_results_4, function(x) {
  as.data.frame(as.list(x))
}))
summary_df_5 <- do.call(rbind, lapply(summary_results_5, function(x) {
  as.data.frame(as.list(x))
}))

# combine all three summary data frames into one
summary_df_2$Dataset <- "CTPA and Pulmonary"
summary_df_3$Dataset <- "CTPA not Pulmonary"
summary_df_4$Dataset <- "No CTPA, Pulmonary"
summary_df_5$Dataset <- "No CTPA, not Pulmonary"

# combine summary data frames into one data frame
final_summary_df <- rbind(
  summary_df_2, summary_df_3, 
  summary_df_4, summary_df_5)

# reorder columns to have 'Dataset' as the first column
final_summary_df <- final_summary_df[, c("Dataset", setdiff(names(final_summary_df), "Dataset"))]

# write summary
print(final_summary_df)
# write.csv(final_summary_df, "ipah ctpa phenotype/lungFunction.csv", row.names = TRUE)
write.csv(final_summary_df, "ipah ctpa phenotype/lungFunction_nonParametric.csv", row.names = TRUE)


#KW test ####
# create new column for each group name
combined_data <- bind_rows(
  no_parenchymal_on_ctpa_and_pulm %>% mutate(Group = "No CTPA, Pulmonary"),
  no_parenchymal_on_ctpa_not_pulm %>% mutate(Group = "No CTPA, not Pulmonary"),
  ctpa_and_pulm %>% mutate(Group = "CTPA and Pulmonary"),
  ctpa_not_pulm %>% mutate(Group = "CTPA not Pulmonary")
) %>%
  mutate(Group = factor(Group, levels = c("CTPA not Pulmonary", 
                                          "CTPA and Pulmonary", 
                                          "No CTPA, Pulmonary",
                                          "No CTPA, not Pulmonary"))) 


# fev1 by fvc kruskal ####
kruskal <- kruskal.test(lf_fev1byfvc_pc ~ Group, data = combined_data)
print(kruskal)

print(pairwise.wilcox.test(combined_data$lf_fev1byfvc_pc, combined_data$Group,
                           p.adjust.method = "BH"))


# dlco kruskal ####
kruskal <- kruskal.test(lf_dlco ~ Group, data = combined_data)
print(kruskal)
print(pairwise.wilcox.test(combined_data$lf_dlco, combined_data$Group,
                           p.adjust.method = "BH"))

# lf_fev1_pc kruskal ####
kruskal <- kruskal.test(lf_fev1_pc ~ Group, data = combined_data)
print(kruskal)
print(pairwise.wilcox.test(combined_data$lf_fev1_pc, combined_data$Group,
                           p.adjust.method = "BH"))  

# lf_fvc_pc kruskal ####
kruskal <- kruskal.test(lf_fvc_pc ~ Group, data = combined_data)
print(kruskal)

# plots ####
#plot dlco with comparison bars ####
summary_stats_dlco <- combined_data %>%
  group_by(Group) %>%
  summarize(
    n = sum(!is.na(lf_dlco)),  
    median_dlco = median(lf_dlco, na.rm = TRUE),
    mean_dlco = mean(lf_dlco, na.rm = TRUE), 
    max_dlco = max(lf_dlco, na.rm = TRUE),  
    min_dlco = min(lf_dlco, na.rm = TRUE),
    ci_lower = mean_dlco - qt(0.975, df = n - 1) * sd(lf_dlco, na.rm = TRUE) / sqrt(n),  
    ci_upper = mean_dlco + qt(0.975, df = n - 1) * sd(lf_dlco, na.rm = TRUE) / sqrt(n)   
  )


#plot
p1 <- ggplot(combined_data, aes(x = Group, y = lf_dlco, fill = Group)) +
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 2) +  
  labs(
    title = "Diffusion capacity for carbon monoxide (DLCO) of PAH patients",
    x = "PAH patients",
    y = "DLCO (% predicted)"
  ) +
  geom_text(data = summary_stats_dlco, aes(x = Group, y = median_dlco + 10, label = paste0("Median: ", round(median_dlco, 2))),
            inherit.aes = FALSE, vjust = -1.5, size = 4) +  
  geom_text(data = summary_stats_dlco, aes(x = Group, y = min_dlco - 10, label = paste0("n=", n)),
            inherit.aes = FALSE, vjust = 0, size = 4, fontface = "italic") + 
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(c("CTPA and Pulmonary", "CTPA not Pulmonary"),
                       c("No CTPA, Pulmonary", "CTPA and Pulmonary"),
                       c("No CTPA, not Pulmonary", "CTPA and Pulmonary")),
    p.adjust.method = "BH",
    label.x = 1, label.y = summary_stats_dlco$max_dlco + 7) + 
  # Kruskal p-value
  geom_text(
    aes(x = 4, y = max(summary_stats_dlco$max_dlco) + 13, label = paste("p = <0.001")), #p=1.83e-05
    color = "black", size = 3 
  ) +
  scale_fill_manual(values = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3")) +
  scale_x_discrete(
    labels = function(x) str_wrap(
      recode(x,
             "CTPA not Pulmonary" = "CTPA change but no diagnosed lung disease",  
             "CTPA and Pulmonary" = "CTPA change and diagnosed lung disease",
             "No CTPA, not Pulmonary" = "No CTPA change or diagnosed lung disease",
             "No CTPA, Pulmonary" = "No CTPA change, but has diagnosed lung disease"), 
      width = 23)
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
  labs(tag = "A")

p1

ggsave("ipah ctpa phenotype/plots_lungfunction/dlco_1.png", 
       plot = p1, width = 7.2, height = 6, dpi = 1200)


#plot fev1 with comparison bars ####
summary_stats_fev1 <- combined_data %>%
  group_by(Group) %>%
  summarize(
    n = sum(!is.na(lf_fev1_pc)),  
    median_fev1 = median(lf_fev1_pc, na.rm = TRUE),
    mean_fev1 = mean(lf_fev1_pc, na.rm = TRUE), 
    max_fev1 = max(lf_fev1_pc, na.rm = TRUE),  
    min_fev1 = min(lf_fev1_pc, na.rm = TRUE),
    ci_lower = mean_fev1 - qt(0.975, df = n - 1) * sd(lf_fev1_pc, na.rm = TRUE) / sqrt(n),  
    ci_upper = mean_fev1 + qt(0.975, df = n - 1) * sd(lf_fev1_pc, na.rm = TRUE) / sqrt(n)   
  )


#plot
p2 <- ggplot(combined_data, aes(x = Group, y = lf_fev1_pc, fill = Group)) +
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 2) +  
  labs(
    title = "Forced expiratory volume in 1 second of PAH patients",
    x = "PAH patients",
    y = "FEV1 (% predicted)"
  ) +
  geom_text(data = summary_stats_fev1, aes(x = Group, y = median_fev1 +10, label = paste0("Median: ", round(median_fev1, 2))),
            inherit.aes = FALSE, vjust = -1.5, size = 4) +  
  geom_text(data = summary_stats_fev1, aes(x = Group, y = median_fev1 - 50, label = paste0("n=", n)),
            inherit.aes = FALSE, vjust = 0, size = 4, fontface = "italic") + 
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(c("CTPA and Pulmonary", "CTPA not Pulmonary"),
                       c("No CTPA, Pulmonary", "CTPA not Pulmonary"),
                       c("No CTPA, not Pulmonary", "CTPA not Pulmonary"),
                       c("No CTPA, not Pulmonary", "No CTPA, Pulmonary"),
                       c("No CTPA, not Pulmonary", "CTPA and Pulmonary")),
    p.adjust.method = "BH",
    label.x = 1, label.y = summary_stats_fev1$max_fev1) + 
  # Kruskal p-value
  geom_text(
    aes(x = 4, y = max(summary_stats_fev1$max_fev1) + 13, label = paste("p <0.001")), #p=0.0002429
    color = "black", size = 3 
  ) +  
  scale_fill_manual(values = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3")) +
  scale_x_discrete(
    labels = function(x) str_wrap(
      recode(x,
             "CTPA not Pulmonary" = "CTPA change but no diagnosed lung disease",  
             "CTPA and Pulmonary" = "CTPA change and diagnosed lung disease",
             "No CTPA, not Pulmonary" = "No CTPA change or diagnosed lung disease",
             "No CTPA, Pulmonary" = "No CTPA change, but has diagnosed lung disease"), 
      width = 23)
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
  labs(tag = "B")

p2

ggsave("ipah ctpa phenotype/plots_lungfunction/fev1.png", 
       plot = p2, width = 7.2, height = 6, dpi = 1200)



#plot fvc with comparison bars ####
summary_stats_fvc <- combined_data %>%
  group_by(Group) %>%
  summarize(
    n = sum(!is.na(lf_fvc_pc)),  
    median_fvc = median(lf_fvc_pc, na.rm = TRUE),
    mean_fvc = mean(lf_fvc_pc, na.rm = TRUE), 
    max_fvc = max(lf_fvc_pc, na.rm = TRUE),  
    min_fvc = min(lf_fvc_pc, na.rm = TRUE),
    ci_lower = mean_fvc - qt(0.975, df = n - 1) * sd(lf_fvc_pc, na.rm = TRUE) / sqrt(n),  
    ci_upper = mean_fvc + qt(0.975, df = n - 1) * sd(lf_fvc_pc, na.rm = TRUE) / sqrt(n)   
  )


# plot
p3 <- ggplot(combined_data, aes(x = Group, y = lf_fvc_pc, fill = Group)) +
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 2) +  
  labs(
    title = "Forced vital capacity of PAH patients",
    x = "PAH patients",
    y = "FVC (% predicted)"
  ) +
  geom_text(data = summary_stats_fvc, aes(x = Group, y = median_fvc+10, label = paste0("Median: ", round(median_fvc, 2))),
            inherit.aes = FALSE, vjust = -1.5, size = 4) +  
  geom_text(data = summary_stats_fvc, aes(x = Group, y = median_fvc - 50, label = paste0("n=", n)),
            inherit.aes = FALSE, vjust = 0, size = 4, fontface = "italic") +  
  geom_text(
    aes(x = 4, y = max(summary_stats_fvc$max_fvc) + 13, label = paste("p = 0.15")), #p=0.1453
    color = "black", size = 3 
  ) +
  scale_fill_manual(values = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3")) +
  scale_x_discrete(
    labels = function(x) str_wrap(
      recode(x,
             "CTPA not Pulmonary" = "CTPA change but no diagnosed lung disease",  
             "CTPA and Pulmonary" = "CTPA change and diagnosed lung disease",
             "No CTPA, not Pulmonary" = "No CTPA change or diagnosed lung disease",
             "No CTPA, Pulmonary" = "No CTPA change, but has diagnosed lung disease"), 
      width = 23)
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
  labs(tag = "C")

p3

ggsave("ipah ctpa phenotype/plots_lungfunction/fvc.png", 
       plot = p3, width = 7.2, height = 6, dpi = 1200)

#plot fev1 by fev1byfvc with comparison bars ####
summary_stats_fev1byfvc <- combined_data %>%
  group_by(Group) %>%
  summarize(
    n = sum(!is.na(lf_fev1byfvc_pc)),  
    median_fev1byfvc = median(lf_fev1byfvc_pc, na.rm = TRUE), 
    mean_fev1byfvc = mean(lf_fev1byfvc_pc, na.rm = TRUE), 
    max_fev1byfvc = max(lf_fev1byfvc_pc, na.rm = TRUE),  
    min_fev1byfvc = min(lf_fev1byfvc_pc, na.rm = TRUE),
    ci_lower = mean_fev1byfvc - qt(0.975, df = n - 1) * sd(lf_fev1byfvc_pc, na.rm = TRUE) / sqrt(n),  
    ci_upper = mean_fev1byfvc + qt(0.975, df = n - 1) * sd(lf_fev1byfvc_pc, na.rm = TRUE) / sqrt(n)   
  )


print(pairwise.wilcox.test(combined_data$lf_fev1byfvc_pc, combined_data$Group,
                           p.adjust.method = "BH"))

  
# plot
p4 <- ggplot(combined_data, aes(x = Group, y = lf_fev1byfvc_pc, fill = Group)) +
  geom_boxplot(outlier.color = "red", outlier.shape = 16, outlier.size = 2) +  
  labs(
    title = "FEV1 by FVC ratio of PAH patients",
    x = "PAH patients",
    y = "FEV1 by FVC"
  ) +
  geom_text(data = summary_stats_fev1byfvc, aes(x = Group, y = median_fev1byfvc-0.6 , label = paste0("Median: ", round(median_fev1byfvc, 2))),
            inherit.aes = FALSE, vjust = -1.5, size = 4) +  
  geom_text(data = summary_stats_fev1byfvc, aes(x = Group, y = median_fev1byfvc-0.61, label = paste0("n=", n)),
            inherit.aes = FALSE, vjust = 0, size = 4, fontface = "italic") +  
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    comparisons = list(c("CTPA and Pulmonary", "CTPA not Pulmonary"),
                       c("No CTPA, Pulmonary", "CTPA not Pulmonary"),
                       c("No CTPA, not Pulmonary", "CTPA and Pulmonary"),
                       c("No CTPA, not Pulmonary", "No CTPA, Pulmonary")),
    p.adjust.method = "BH",
    label.x = 1, label.y = summary_stats_fev1byfvc$max_fev1byfvc +0.1) + 
  # Kruskal p-value
  geom_text(
    aes(x = 4, y = max(summary_stats_fev1byfvc$max_fev1byfvc), label = paste("p <0.001")), #p= 1.357e-05
    color = "black", size = 3 
  ) +
  scale_fill_manual(values = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3")) +
  scale_x_discrete(
    labels = function(x) str_wrap(
      recode(x,
             "CTPA not Pulmonary" = "CTPA change but no diagnosed lung disease",  
             "CTPA and Pulmonary" = "CTPA change and diagnosed lung disease",
             "No CTPA, not Pulmonary" = "No CTPA change or diagnosed lung disease",
             "No CTPA, Pulmonary" = "No CTPA change, but has diagnosed lung disease"), 
      width = 23)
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
  labs(tag = "D")

p4

ggsave("ipah ctpa phenotype/plots_lungfunction/fev1byfvc.png", 
       plot = p4, width = 7.2, height = 6, dpi = 1200)



#plots together ####
final_plot <- (p1 | p2) / (p3 | p4) + 
  plot_layout(guides = "collect") &  
  theme(legend.position = "bottom")  

print(final_plot)

#save to manuscript figures folder ####
ggsave("manuscript figures/lft_dlco_ctpa.png", 
       plot = p1, width = 7.2, height = 6, dpi = 1200)
ggsave("manuscript figures/lft_fev_ctpa.png", 
       plot = p2, width = 7.2, height = 6, dpi = 1200)
ggsave("manuscript figures/lft_fvc_ctpa.png", 
       plot = p3, width = 7.2, height = 6, dpi = 1200)
ggsave("manuscript figures/lft_fev1byfvc_ctpa.png", 
       plot = p4, width = 7.2, height = 6, dpi = 1200)
ggsave("manuscript figures/lft_combined_ctpa.png", 
       plot = final_plot, width = 14.4, height = 12, dpi = 1200)


