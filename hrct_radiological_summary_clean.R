#This script summarises the important radiological variables 

#Load data ####
library(dplyr)
library(tidyr)
library(gtsummary)
library(stringr)
library(forcats)
library(ggplot2)

hrct <- read.csv("hrct_cleaned_data.csv", stringsAsFactors=T)

#plots ####
hrct_plot <- hrct %>% 
  select(-c(
    id,
    Density_laterality,
    Density_location,
    Mosaic_location,
    Mosaic_laterality,
    Groundglass_nodules_location,
    Groundglass_nodules_laterality,
    Groundglass_opacity_location,
    Groundglass_opacity_laterality,
    Undefined_parenchyma_location,
    Undefined_parenchyma_laterality,
    Reticular_location,
    Reticular_laterality,
    Emphysema_location,
    Emphysema_laterality,
    Emphysema_type,
    Fibrosis_location,
    Fibrosis_laterality,
    PA_to_AA_ratio,
    Pulmonary_trunk_dilated
  ))

#plot 1 
hrct_plot1 <- hrct_plot %>% select(  "Heterogeneous_density",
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
                                    "Hypoxic_lung_disease",
                                    "Asbestos_related",
                                    "Smoking_related",
                                    "Consolidation_or_inflammatory_change",
                                    "Interstitial_pathology",
                                    "Granuloma",
                                    "Hilar_lymphadenopathy", 
                                    "Mediastinal_lymphadenopathy", 
                                    "Other_lymphadenopathy") 

# Making bar chart 
# Convert data to long format for ggplot
hrct_plot1_long <- hrct_plot1 %>%
  pivot_longer(
    cols = everything(),               
    names_to = "Variable",             
    values_to = "Response"             
  ) %>%
  group_by(Variable, Response) %>%     
  summarize(Count = n(), .groups = "drop") %>% 
  group_by(Variable) %>%
  mutate(Proportion = Count / sum(Count)) %>%  
  ungroup()

yes_proportions <- hrct_plot1_long %>%
  filter(Response == "Y") %>%
  select(Variable, Proportion)         

hrct_plot1_long <- hrct_plot1_long %>%
  mutate(Variable = fct_reorder(Variable, 
                                yes_proportions$Proportion[match(Variable, yes_proportions$Variable)],
                                .desc = TRUE))

#p1 #####
p1 <- ggplot(hrct_plot1_long, aes(x = Variable, y = Count, fill = Response)) +
  geom_bar(stat = "identity", position = "fill") +
  labs(
    title = "Pulmonary HRCT abnormalities",
    x = "HRCT abnormalities",
    y = "Proportion in PAH cohort (n=341)",
    fill = "Present on HRCT"
  ) +
  geom_text(
    aes(label = ifelse(Response == "Y", scales::percent(Proportion, accuracy = 0.1), "")),
    position = position_fill(vjust = 0.5), 
    size = 7,                            
    color = "white"                  
  ) +
  scale_y_continuous(labels = scales::percent) +  
  scale_x_discrete(labels = c(
    "Heterogeneous_density" = "Heterogeneous density",
    "Mosaic_pattern" = "Mosaic pattern",
    "Groundglass_nodules" = "Ground-glass nodules",
    "Groundglass_opacity" = "Ground-glass opacity",
    "Reticular_shadowing" = "Reticular shadowing",
    "Undefined_parenchyma" = "Undefined parenchymal opacity",
    "Emphysema" = "Emphysema",
    "Bronchiectasis" = "Bronchiectasis",
    "Bronchial_wall_thickening" = "Bronchial wall thickening",
    "Fibrosis" = "Fibrosis",
    "Lung_nodule" = "Lung nodule(s)",
    "Interlobular_septal_lines" = "Interlobular septal lines",
    "Atelectasis" = "Atelectasis",
    "Scarring" = "Scarring",
    "Air_trapping" = "Air trapping",
    "Small_airways_disease" = "Small airways disease",
    "Interstitial_disease" = "Interstitial disease",
    "Bronchial_compression__or_small" = "Bronchial compression",
    # "Pulmonary_venoocclusive" = "Pulmonary venoocclusive disease",
    "Hypoxic_lung_disease" = "Hypoxic lung disease",
    "Asbestos_related" = "Asbestos-related change",
    "Smoking_related" = "Smoking-related change",
    "Consolidation_or_inflammatory_change" = "Consolidation/inflammation",
    "Interstitial_pathology" = "Interstitial pathology",
    "Granuloma" = "Granuloma",
    "Hilar_lymphadenopathy" = "Hilar lymphadenopathy",
    "Mediastinal_lymphadenopathy" = "Mediastinal lymphadenopathy",
    "Other_lymphadenopathy" = "Lymphadenopathy in other areas"
  )) +
  scale_fill_brewer(
    palette = "Set1",  
    labels = c("Y" = "Yes", "N" = "No")  
  ) +
  theme_minimal(base_size = 22) + 
  theme(
    legend.position = "right",
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    plot.title = element_text(hjust = 0.5, size = 28),
    axis.title.x = element_text(size = 22),
    axis.title.y = element_text(size = 22),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 22),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  labs(tag = "A")


#plot 2 
hrct_plot2 <- hrct_plot %>% select("ASD", 
                                  "PFO_or_PDA", 
                                  "Pulmonary_outflow_tract_or_infundibulum_dilated_or_hypertrophied", 
                                  "Coronary_calcified", 
                                  "PE.VTE", 
                                  "CTE",  
                                  "Cardiac_dilatation", 
                                  "RV_hypertrophy", 
                                  "RV_dilation",  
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
                                  "PA_larger_than_aorta", 
                                  "PA_calcified", 
                                  "pulmonary_arteries_enlarged", 
                                  "Bronchial_arteries_hypertrophy", 
                                  "Bronchial_arteries_dilation", 
                                  "Small_peripheral_pulmonary_arteries") 


# Making bar chart 
# Convert data to long format for ggplot
hrct_plot2_long <- hrct_plot2 %>%
  pivot_longer(
    cols = everything(),              
    names_to = "Variable",             
    values_to = "Response"             
  ) %>%
  group_by(Variable, Response) %>%     
  summarize(Count = n(), .groups = "drop") %>% 
  group_by(Variable) %>%
  mutate(Proportion = Count / sum(Count))  %>%   
  ungroup()

yes_proportions2 <- hrct_plot2_long %>%
  filter(Response == "Y") %>%
  select(Variable, Proportion)

all_variables <- unique(hrct_plot2_long$Variable)
yes_proportions2 <- full_join(
  tibble(Variable = all_variables), 
  yes_proportions2, 
  by = "Variable"
) %>%
  mutate(Proportion = replace_na(Proportion, 0)) 

hrct_plot2_long <- hrct_plot2_long %>%
  mutate(Variable = fct_reorder(Variable, 
                                yes_proportions2$Proportion[match(Variable, yes_proportions2$Variable)],
                                .desc = TRUE))

# p2 #####
p2 <- ggplot(hrct_plot2_long, aes(x = Variable, y = Count, fill = Response)) +
  geom_bar(stat = "identity", position = "fill") +
  labs(
    title = "Cardiovascular HRCT Abnormalities",
    x = "HRCT abnormalities",
    y = "Proportion in PAH cohort (n=341)",
    fill = "Present on HRCT"
  ) +
  geom_text(
    aes(label = ifelse(Response == "Y", scales::percent(Proportion, accuracy = 0.1), "")),
    position = position_fill(vjust = 0.5), 
    size = 7,                            
    color = "white"                  
  ) +
  scale_y_continuous(labels = scales::percent) +  
  scale_x_discrete(labels = c(
    "ASD" = "Atrial septal defect",
    "PFO_or_PDA" = "Patent foramen ovale or ductus arteriosus",
    "Pulmonary_outflow_tract_or_infundibulum_dilated_or_hypertrophied" = "Enlarged pulmonary outflow tract",
    "Coronary_calcified" = "Coronary artery calcification",
    "PE.VTE" = "Venous thrombolic event",
    "CTE" = "Chronic thromboembolic disease",
    "Cardiac_dilatation" = "Cardiac dilatation",
    "RV_hypertrophy" = "Right ventricular hypertrophy",
    "RV_dilation" = "Right ventricular dilation",
    "RA_dilation" = "Right atrial dilation",
    "Interventricular_septum_deviation" = "Interventricular septum deviation",
    "Left_chambers_compressed_or_displaced" = "Compressed/displaced left heart",
    "Tricuspid_Regurgitation" = "Tricuspid regurgitation",
    "Pericardial.effusion" = "Pericardial effusion",
    "Hepatic_abnormality" = "Hepatic abnormality",
    "Renal_abnormality" = "Renal abnormality",
    "Spleen_abnormality" = "Splenic abnormality",
    "Pleural_effusion" = "Pleural effusion",
    "Mosaic_perfusion" = "Mosaic perfusion",
    "PA_larger_than_aorta" = "Pulmonary artery larger than aorta",
    "PA_calcified" = "Pulmonary artery calcification",
    "pulmonary_arteries_enlarged" = "Enlarged pulmonary arteries",
    "Bronchial_arteries_hypertrophy" = "Bronchial arteries hypertrophy",
    "Bronchial_arteries_dilation" = "Bronchial arteries dilation",
    "Small_peripheral_pulmonary_arteries" = "Small peripheral pulmonary arteries"
  )) +
  scale_fill_brewer(
    palette = "Set1",  
    labels = c("Y" = "Yes", "N" = "No")  
  ) +
  theme_minimal(base_size = 22) + 
  theme(
    legend.position = "right",
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    plot.title = element_text(hjust = 0.5, size = 28),
    axis.title.x = element_text(size = 22),
    axis.title.y = element_text(size = 22),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 22),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.tag = element_text(face = "bold", colour = "black")
  ) 


#combine with ctpa plot ####
#Load data
ctpa <- read.csv("ctpa_clean.csv", stringsAsFactors=T)

# wide to long format 
df_long_ctpa <- ctpa %>%
  select(-id) %>%  
  select(COPD.emphysema, Interstitial.change, Fibrosis, 
         Ground.glass, Interlobular.septal.thickening, 
         Lung_nodule, 
         Peripheral.opacity, Reticular, bronchiectasis, 
         bronchial.wall.thickening) %>%
  pivot_longer(cols = everything(), names_to = "radiological_column", values_to = "result")

# calculate percentages 
df_summary_ctpa <- df_long_ctpa %>%
  group_by(radiological_column, result) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(radiological_column) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()

# reorder x axis 
df_summary_ctpa <- df_summary_ctpa %>%
  group_by(radiological_column) %>%
  mutate(prop_Y = if_else(result == "Y", percentage, 0)) %>%
  ungroup() %>%
  arrange(desc(prop_Y)) %>%
  mutate(radiological_column = factor(radiological_column, levels = unique(radiological_column)))

# plot stacked bar chart
p3 <- ggplot(df_summary_ctpa, aes(x = radiological_column, y = percentage, fill = result)) +
  geom_bar(stat = "identity", position = "stack") +  
  scale_x_discrete(labels = function(x) str_wrap(x, width = 15)) +
  geom_text(aes(label = if_else(percentage > 5, paste0(round(percentage, 1), "%"), "")),   
            position = position_stack(vjust = 0.5), 
            size = 7.5, color = "white") + 
  labs(x = "CTPA abnormalities", 
       y = "Proportion in CTPA cohort (n=730)", 
       title = "CTPA Abnormalities",
       fill = "Present on CTPA") +
  scale_x_discrete(labels = c(
    "Ground.glass" = "Ground glass change",
    "COPD.emphysema" = "Emphysema",
    "Lung_nodule" = "Lung nodule(s)",
    "Interlobular.septal.thickening" = "Interlobular septal thickening",
    "Fibrosis" = "Fibrosis",
    "bronchiectasis" = "Bronchiectasis",
    "Interstitial.change" = "Interstitial change",
    "Reticular" = "Reticular shadowing",
    "Peripheral.opacity" = "Peripheral opacit(ies)",
    "bronchial.wall.thickening" = "Bronchial wall thickening"
  )) +
  scale_fill_brewer(
    palette = "Set1",  
    labels = c("Y" = "Yes", "N" = "No") 
  ) +
  theme_minimal(base_size = 22) + 
  theme(
    legend.position = "right",
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    plot.title = element_text(hjust = 0.5, size = 28),
    axis.title.x = element_text(size = 22),
    axis.title.y = element_text(size = 22),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 22),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  labs(tag = "B")

#plots together ####
library(patchwork) 
final_plot <- (p1 / p3) + 
  plot_layout(guides = "collect") &  
  theme(legend.position = "bottom") 

print(final_plot)

ggsave("hrct_ctpa_radio_summary.png", final_plot, width = 20, height = 20, dpi = 600)

