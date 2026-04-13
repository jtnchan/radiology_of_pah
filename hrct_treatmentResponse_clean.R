#This script is for checking differences in treatment response between different cohorts 
# by grouped radiological categories 
# substituting fu data wth visit 2 if visit 1 is not available 

#List of grouped variables ####
# "fibrotic_disease",
# "interstitial_like_change",
# "inflammatory",
# "Emphysema"

#Load data ####
library(dplyr)
library(tidyr)
library(googledrive)
library(readr)
library(ggplot2)
library(reshape2)
library(ggpubr)


#Initial visit data ####
initial_data <- readRDS(temp_file)
colnames(initial_data)
initial_data_smwd <- initial_data[, c("id", "smwd","ep_1_date" )]
print(n_unique_values <- initial_data_smwd %>% summarise(count = n_distinct(id))) 
#n of unique patients with initial visit data = 1206

#Follow-up visit data ####
follow_up_data <- readRDS(temp_file)
print(n_unique_values <- follow_up_data %>% summarise(count = n_distinct(id))) 
#n of unique patients with follow-up data = 1239


# select columns from follow_up_data
follow_up_data_smwd <- follow_up_data %>%
  select(id, ep_1_type_6mwt, visit, ep_1_distance_meters)

# wide format
follow_up_data_wide <- follow_up_data %>%
  # not shuttle
  filter(ep_1_type_6mwt == "corridor") %>%
  # id, visit number and result of walk 
  select(id, visit, ep_1_distance_meters) %>%
  # wide format
  pivot_wider(
    names_from = visit,
    values_from = ep_1_distance_meters,
    names_prefix = "visit_"
  )

# make the smwd follow up column: use visit_1 if available,if not then use visit_2
follow_up_data_wide <- follow_up_data_wide %>%
  mutate(
    smwd_2 = coalesce(visit_1, visit_2)
  )

# select only smwd_2 data
follow_up_data_smwd <- follow_up_data_wide %>%
  select(id, smwd_2)

# Join initial and follow-up visit data ####
smwd_data <- left_join(initial_data_smwd, follow_up_data_smwd, by = "id")

# Join smwd data and hrct data 
hrct <- read.csv("/Users/justinechan/Desktop/hrct/hrct_cleaned_data.csv", stringsAsFactors=T)
smwd_hrct <- left_join(hrct, smwd_data, by = "id")

# count overlap
count_patients_with_both_smwd_data <- smwd_hrct %>%
  filter(!is.na(smwd) & !is.na(smwd_2)) %>%
  nrow()
print(count_patients_with_both_smwd_data)
# n=76 

# number of people missing only smwd (but have smwd_2)
missing_only_smwd <- smwd_hrct %>%
  filter(is.na(smwd) & !is.na(smwd_2)) %>%
  nrow()

# number of people missing only smwd_2 (but have smwd)
missing_only_smwd_2 <- smwd_hrct %>%
  filter(!is.na(smwd) & is.na(smwd_2)) %>%
  nrow()

# number of people missing both smwd and smwd_2
missing_both <- smwd_hrct %>%
  filter(is.na(smwd) & is.na(smwd_2)) %>%
  nrow()

#calculate delta smwd
smwd_hrct$delta_smwd <- smwd_hrct$smwd_2 - smwd_hrct$smwd


#fibrotic_disease ####
smwd_hrct_fibrotic_disease_data <- smwd_hrct %>%
  select(id, fibrotic_disease, smwd, smwd_2, delta_smwd)

long_data_fibrosis <- melt(smwd_hrct_fibrotic_disease_data, id.vars = "fibrotic_disease", 
                  measure.vars = c("smwd", "smwd_2"), 
                  variable.name = "Timepoint", 
                  value.name = "SMWD")

change_pvalues <- compare_means(SMWD ~ Timepoint, 
              data = long_data_fibrosis, 
              method = "wilcox.test", 
              paired = TRUE, 
              group.by = "fibrotic_disease")
change_pvalues

delta_pvalues <- compare_means(delta_smwd ~ fibrotic_disease,
                               data = smwd_hrct_fibrotic_disease_data,
                               method = "wilcox.test")

# boxplot showing SMWD for each group (fibrotic_disease yes/no) and timepoint
p1 <- ggplot(long_data_fibrosis, aes(x = fibrotic_disease, y = SMWD, fill = Timepoint)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    title = "Change in 6-minute walk distance after treatment",
    x = "Fibrosis on HRCT",
    y = "6-Minute Walk Distance (m)",
    tag = "A",
  ) +
  scale_fill_manual(values = c("#e4211c", "#377EB8"), 
                     labels = c("Before treatment", "After treatment")) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "right",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 1.1, y = 50, na.rm = TRUE, 
           label = "n=69", 
           hjust = 1, vjust = 1, size = 4) +  
  annotate("text", x = 2.1, y = 50, na.rm = TRUE, 
           label = "n=7",
           hjust = 1, vjust = 1, size = 4) + 
  annotate("label", 
           x = 1.1, y = max(long_data_fibrosis$SMWD, na.rm = TRUE)-40,
           label = "****",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  annotate("label", 
           x = 1.9, y = max(long_data_fibrosis$SMWD, na.rm = TRUE)-40,
           label = "*",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  stat_compare_means(aes(group = fibrotic_disease), label = "p.signif",
                     method = "wilcox.test",
                     comparisons = list(c("Y", "N")),
                     label.x = 1.5, label.y = max(long_data_fibrosis$SMWD, na.rm = TRUE) + 10) + 
  #unable to get stat_compare_means to add in comparison for delta smwd from another 
  # data set, so instead covering it up with a manual label 
  annotate("label", 
           x = 1.5, y = max(long_data_fibrosis$SMWD, na.rm = TRUE)+80,
           label = "ns",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) 

p1

#interstitial_like_change ####
smwd_hrct_interstitial_like_change_data <- smwd_hrct %>%
  select(id, interstitial_like_change, smwd, smwd_2, delta_smwd)

long_data_interstitial <- melt(smwd_hrct_interstitial_like_change_data, id.vars = "interstitial_like_change", 
                  measure.vars = c("smwd", "smwd_2"), 
                  variable.name = "Timepoint", 
                  value.name = "SMWD")

change_pvalues <- compare_means(SMWD ~ Timepoint, 
                                data = long_data_interstitial, 
                                method = "wilcox.test", 
                                paired = TRUE, 
                                group.by = "interstitial_like_change")
change_pvalues

delta_pvalues <- compare_means(delta_smwd ~ interstitial_like_change,
                               data = smwd_hrct_interstitial_like_change_data,
                               method = "wilcox.test")

delta_pvalues

p2 <- ggplot(long_data_interstitial, aes(x = interstitial_like_change, y = SMWD, fill = Timepoint)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    title = "Change in 6-minute walk distance after treatment",
    x = "Interstitial change on HRCT",
    y = "6-Minute Walk Distance (m)",
    tag = "B",
  ) +
  scale_fill_manual(values = c("#e4211c", "#377EB8"), 
                    labels = c("Before treatment", "After treatment")) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "right",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 1.1, y = 50, na.rm = TRUE, 
           label = "n=52", 
           hjust = 1, vjust = 1, size = 4) +  
  annotate("text", x = 2.1, y = 50, na.rm = TRUE, 
           label = "n=24",
           hjust = 1, vjust = 1, size = 4) + 
  annotate("label", 
           x = 1.1, y = max(long_data_interstitial$SMWD, na.rm = TRUE)-40,
           label = "****",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  annotate("label", 
           x = 1.9, y = max(long_data_interstitial$SMWD, na.rm = TRUE)-40,
           label = "**",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  stat_compare_means(aes(group = interstitial_like_change), label = "p.signif",
                     comparisons = list(c("Y", "N")),
                     label.x = 1.5, label.y = max(long_data_interstitial$SMWD, na.rm = TRUE) + 10) + 
  #unable to get stat_compare_means to add in comparison for delta smwd from another 
  # data set, so instead covering it up with a manual label 
  annotate("label", 
           x = 1.5, y = max(long_data_fibrosis$SMWD, na.rm = TRUE)+80,
           label = "ns",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) 


p2


#inflammatory ####
smwd_hrct_inflammatory_data <- smwd_hrct %>%
  select(id, inflammatory, smwd, smwd_2, delta_smwd)


long_data_inflammatory <- melt(smwd_hrct_inflammatory_data, id.vars = "inflammatory", 
                  measure.vars = c("smwd", "smwd_2"), 
                  variable.name = "Timepoint", 
                  value.name = "SMWD")

change_pvalues <- compare_means(SMWD ~ Timepoint, 
                                data = long_data_inflammatory, 
                                method = "wilcox.test", 
                                paired = TRUE, 
                                group.by = "inflammatory")
change_pvalues

delta_pvalues <- compare_means(delta_smwd ~ inflammatory,
                               data = smwd_hrct_inflammatory_data,
                               method = "wilcox.test")

# create a boxplot showing SMWD for each group (inflammatory yes/no) and timepoint
p3 <- ggplot(long_data_inflammatory, aes(x = inflammatory, y = SMWD, fill = Timepoint)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    title = "Change in 6-minute walk distance after treatment",
    x = "Lymphadenopathy-bronchovascular cluster change on HRCT",
    y = "6-Minute Walk Distance (m)",
    tag = "C",
  ) +
  scale_fill_manual(values = c("#e4211c", "#377EB8"), 
                    labels = c("Before treatment", "After treatment")) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "right",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 1.1, y = 50, na.rm = TRUE, 
           label = "n=51", 
           hjust = 1, vjust = 1, size = 4) +  
  annotate("text", x = 2.1, y = 50, na.rm = TRUE, 
           label = "n=27",
           hjust = 1, vjust = 1, size = 4)+ 
  annotate("label", 
           x = 1.1, y = max(long_data_inflammatory$SMWD, na.rm = TRUE)-40,
           label = "****",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  annotate("label", 
           x = 1.9, y = max(long_data_inflammatory$SMWD, na.rm = TRUE)-40,
           label = "**",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  stat_compare_means(aes(group = inflammatory, label = "p.signif"),
                     comparisons = list(c("Y", "N")),
                     method = "wilcox.test",
                     label.x = 1.5, label.y = max(long_data_inflammatory$SMWD, na.rm = TRUE) + 10) +
  #unable to get stat_compare_means to add in comparison for delta smwd from another 
  # data set, so instead covering it up with a manual label 
  annotate("label", 
           x = 1.5, y = max(long_data_inflammatory$SMWD, na.rm = TRUE)+80,
           label = "ns",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) 

p3



#Emphysema ####
smwd_hrct_Emphysema_data <- smwd_hrct %>%
  select(id, Emphysema, smwd, smwd_2, delta_smwd)

long_data_emphysema <- melt(smwd_hrct_Emphysema_data, id.vars = "Emphysema", 
                  measure.vars = c("smwd", "smwd_2"), 
                  variable.name = "Timepoint", 
                  value.name = "SMWD")

change_pvalues <- compare_means(SMWD ~ Timepoint, 
                                data = long_data_emphysema, 
                                method = "wilcox.test", 
                                paired = TRUE, 
                                group.by = "Emphysema")
change_pvalues

delta_pvalues <- compare_means(delta_smwd ~ Emphysema,
                               data = smwd_hrct_Emphysema_data,
                               method = "wilcox.test")
delta_pvalues

# create a boxplot showing SMWD for each group (Emphysema yes/no) and timepoint
p4 <- ggplot(long_data_emphysema, aes(x = Emphysema, y = SMWD, fill = Timepoint)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  labs(
    title = "Change in 6-minute walk distance after treatment",
    x = "Emphysema on HRCT",
    y = "6-Minute Walk Distance (m)",
    tag = "D",
  ) +
  scale_fill_manual(values = c("#e4211c", "#377EB8"), 
                    labels = c("Before treatment", "After treatment")) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "right",
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  ) + 
  annotate("text", x = 1.1, y = 50, na.rm = TRUE, 
           label = "n=64", 
           hjust = 1, vjust = 1, size = 4) +  
  annotate("text", x = 2.1, y = 50, na.rm = TRUE, 
           label = "n=12",
           hjust = 1, vjust = 1, size = 4) + 
  annotate("label", 
           x = 1.1, y = max(long_data_emphysema$SMWD, na.rm = TRUE)-40,
           label = "****",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  annotate("label", 
           x = 1.9, y = max(long_data_emphysema$SMWD, na.rm = TRUE)-40,
           label = "ns",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) +
  stat_compare_means(aes(group = Emphysema, label = "p.signif"),
                     comparisons = list(c("Y", "N")),
                     method = "wilcox.test",
                     label.x = 1.5, label.y = max(long_data_emphysema$SMWD, na.rm = TRUE) + 10) +
  #unable to get stat_compare_means to add in comparison for delta smwd from another 
  # data set, so instead covering it up with a manual label 
  annotate("label", 
           x = 1.5, y = max(long_data_emphysema$SMWD, na.rm = TRUE)+80,
           label = "ns",  
           color = "black", 
           fill = "white",
           label.size = 0, 
           label.padding = unit(c(0.25, 0.25, 0, 0.25), "lines"),  
           size = 4) 
p4

#plots together ####
library(patchwork)
combined_plot <- (p1 | p2) / (p3 | p4)
combined_plot <- print(combined_plot) +
  plot_layout(guides = "collect")
combined_plot
