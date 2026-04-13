#This script performs primary component analysis on the hrct dataset to identify 
# potential clusters of variables that go together 
# to identify clusters agnostically for future clinical variable analysis 
# edited on 260125 :redoing the biplot ensuring that all NAs in the radiological data have been converted to N. 
# Code adapted from Eck de Bie 

#Load data ####
library(stats)
library(caret)
library(ggplot2)
library(ggfortify)

#Eck's data packages 
library(tidyverse)
library(survival)
library(survminer)
library(survMisc)
library(lubridate)
library(ggsci)
library(magrittr)
library(readxl)
library(ggplot2)
library(naniar)
library(data.table)
library(factoextra)
library(FactoMineR)

hrct <- read.csv("hrct_cleaned_data.csv", stringsAsFactors=T)

#PCA analysis ####
# select radiological cols 
radiological_cols <- c("id", "Heterogeneous_density", "Mosaic_pattern", 
                       "Groundglass_nodules", "Groundglass_opacity", "Reticular_shadowing", 
                       "Emphysema", "Bronchiectasis", 
                       "Bronchial_wall_thickening", "Fibrosis", "Lung_nodule", 
                       "Interlobular_septal_lines", "Scarring", 
                       "Interstitial_disease", 
                       "Hilar_lymphadenopathy", "Mediastinal_lymphadenopathy",
                       "Other_lymphadenopathy", "Bronchial_compression__or_small", "Undefined_parenchyma", "Air_trapping", "Atelectasis" 
)


# replace NA with "N" for factor columns
replace_na_factor <- function(x) {
  if (is.factor(x)) {
    # Use fct_na_value_to_level to replace NA with "N"
    x <- fct_na_value_to_level(x, "N")
  }
  return(x)
}

hrct_NaN <- hrct %>%
  mutate(across(.cols = everything(),   
                .fns = ~ replace_na_factor(.)))

hrct_NaN <- hrct_NaN %>%
  select(all_of(radiological_cols))

str(hrct_NaN)
rownames(hrct_NaN) <- hrct_NaN$id
hrct_NaN <- hrct_NaN[,-1]


#Eck's correction for converting binary to numeric: 
hrct_binary <- hrct_NaN %>% mutate(across(everything(), ~ ifelse(. == "N", 0, ifelse(. == "Y", 1, .))))
hrct_binary[,1:20] <- lapply(hrct_binary[,1:20], as.numeric)
hrct_binary <- as.data.frame(hrct_binary)

str(hrct_NaN)

rownames(hrct_binary) <- rownames(hrct_NaN)
#sense check the row name relabelling 

# standardize data (center and scale) - not needed 
hrct_scaled <- scale(hrct_binary)

# pca 
res.pca_scaled <- PCA(hrct_binary)
summary(res.pca_scaled)

# visualise with PCA biplot
radiological_labels <- c(
  "Heterogeneous_density" = "Heterogeneous density",
  "Mosaic_pattern" = "Mosaic pattern",
  "Groundglass_nodules" = "Ground-glass nodules",
  "Groundglass_opacity" = "Ground-glass opacity",
  "Reticular_shadowing" = "Reticular shadowing",
  "Emphysema" = "Emphysema",
  "Bronchiectasis" = "Bronchiectasis",
  "Bronchial_wall_thickening" = "Bronchial wall thickening",
  "Fibrosis" = "Fibrosis",
  "Lung_nodule" = "Lung nodule(s)",
  "Interlobular_septal_lines" = "Interlobular septal lines",
  "Scarring" = "Scarring",
  "Interstitial_disease" = "Interstitial disease",
  "Hilar_lymphadenopathy" = "Hilar lymphadenopathy",
  "Mediastinal_lymphadenopathy" = "Mediastinal lymphadenopathy",
  "Other_lymphadenopathy" = "Other lymphadenopathy",
  "Bronchial_compression__or_small" = "Bronchial compression",
  "Undefined_parenchyma" = "Undefined parenchymal opacity",
  "Air_trapping" = "Air trapping",
  "Atelectasis" = "Atelectasis"
)

rownames(res.pca_scaled$var$coord) <- recode(rownames(res.pca_scaled$var$coord), !!!radiological_labels)

# PCA biplot with renamed x-axis labels
pca_plot <- fviz_pca_biplot(res.pca_scaled,
                label = "var",  
                col.ind = as.factor(hrct_NaN$Fibrosis),  
                shape.ind = as.factor(hrct_NaN$Fibrosis), 
                repel = TRUE,    
                addEllipses = FALSE) +  
  labs(
    title = "Principal Component Analysis of HRCT Pulmonary Abnormalities",
    x = "Principal Component 1 (8.2%)",                         
    y = "Principal Component 2 (10.6%)",
    color = "Fibrosis recorded on HRCT",
    tag = "A"
  ) +
  scale_color_brewer(palette = "Dark2") + 
  scale_shape_manual(values = c(16, 17, 18)) +  
  guides(
    shape = "none",  
    color = guide_legend(title = "Fibrosis recorded on HRCT")  
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 1),  
    legend.position = "right",
    plot.title = element_text(hjust = 0.5),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.tag = element_text(face = "bold", colour = "black")
  )

pca_plot

ggsave("manuscript figures/pca_biplot.png", plot = pca_plot, width = 10, height = 8, dpi = 300)

#visualise with a scree plot
fviz_eig(res.pca_scaled, addlabels = TRUE, ylim=c(0,25))

library(factoextra)
library(ggpubr)
# Create scree plot using fviz_eig
scree_plot <- fviz_eig(res.pca_scaled, 
                       addlabels = TRUE, 
                       ylim = c(0, 25)) + 
  geom_line(color = "blue") +    
  geom_point() +                 
  labs(title = "Variance Explained by Principal Components",
                x = "Number of Principal Components",
                y = "Percentage of Explained Variance (%)",
                tag = "B") +             
  theme_pubr() +                 
  theme(plot.tag = element_text(face = "bold", colour = "black")) + 
  ylim(0, 100)                   

# Print the scree plot
print(scree_plot)


ggsave("manuscript figures/pca_scree_plot.png", 
       plot = scree_plot, width = 10, height = 8, dpi = 300)



# Cumulative variance
# eigenvalues from PCA 
eigenvalues <- res.pca_scaled$eig[, 1]  
summary(res.pca_scaled)
print(num_components <- length(eigenvalues))

# calculate cumulative variance
cumulative_variance <- cumsum(eigenvalues) / sum(eigenvalues) * 100 

# df for plotting
cumulative_variance_df <- data.frame(
  Components = 1:length(eigenvalues),
  CumulativeVariance = cumulative_variance
)
# cumulative variance plot
cumulative_variance_plot <- ggplot(cumulative_variance_df, aes(x = Components, y = CumulativeVariance)) +
  geom_line(color = "blue") +
  geom_point() +
  labs(title = "Cumulative Variance Explained by Principal Components",
       x = "Number of Principal Components",
       y = "Cumulative Variance (%)",
       tag = "B") +
  xlim(1, length(eigenvalues)) +  
  ylim(0, 100) +                 
  theme_pubr() + 
  theme(plot.tag = element_text(face = "bold", colour = "black"))

cumulative_variance_plot

ggsave("manuscript figures/pca_cumulative_variance_plot.png", 
       plot = cumulative_variance_plot, width = 10, height = 8, dpi = 300)


#explore representation
library(corrplot)
var_scaled <- get_pca_var(res.pca_scaled)
corrplot(var_scaled$cos2, is.corr = FALSE)

#formatting 
colnames(var_scaled$cos2) <- c("Dim 1", "Dim 2", "Dim 3", "Dim 4", "Dim 5")
rownames(var_scaled$cos2) <- c("Heterogeneous density", "Mosaic pattern", "Ground-glass nodules",
                               "Ground-glass opacity", "Reticular Shadowing", "Emphysema",
                               "Bronchiectasis", "Bronchial wall thickening", "Fibrosis",
                               "Lung nodule", "Interlobular septal lines", "Scarring",
                               "Interstitial disease", "Hilar lymphadenopathy", "Mediastinal lymphadenopathy",
                               "Other lymphadenopathy", "Bronchial compression", "Undefined parenchymal ppacity",
                               "Air trapping", "Atelectasis")

# adjust margin to prevent overlap
par(mar = c(5, 10, 4, 20)) # (bottom, left, top, right)

png("manuscript figures/pca_corrplot.png", width = 1200, height = 800, res = 150) # Open PNG device
corrplot(var_scaled$cos2, is.corr = FALSE, 
         tl.col = "black", tl.cex = 0.8, cl.cex = 0.8, 
         cl.ratio = 0.2, 
         cl.align = "l") 
text(x = -1, y = nrow(var_scaled$cos2) + 1, labels = "C", 
     font = 2, col = "black", cex = 1)
dev.off() 


