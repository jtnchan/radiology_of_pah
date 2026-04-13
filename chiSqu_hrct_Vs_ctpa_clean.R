
#Load data ####
library(dplyr)
library(tidyr)
library(gtsummary)
library(stringr)
library(forcats)
library(ggplot2)

hrct <- read.csv("hrct_cleaned_data.csv", stringsAsFactors=T)
ctpa <- read.csv("ctpa_clean.csv", stringsAsFactors=T)

colnames(ctpa)
# [1]  "COPD.emphysema"                 "Interstitial.change"           
# [4] "Fibrosis"                       "Ground.glass"                   "Interlobular.septal.thickening"
# [7] "Lung_nodule"                    "Peripheral.opacity"             "Reticular"                     
# [10] "bronchiectasis"                  

# columns in df hrct that correspond: 
# Emphysema
# Interstitial_disease 
# Fibrosis 
# Groundglass_nodules or Groundglass_opacity 
# Interlobular_septal_lines 
# Lung_nodule 
# Undefined_parenchyma
# Reticular_shadowing
# Bronchiectasis
# Bronchial_wall_thickening


hrct <- hrct %>%
  mutate(
    Groundglass_any = factor(
      if_else(
        Groundglass_opacity == "Y" | Groundglass_nodules == "Y",
        "Y",
        "N"
      ),
      levels = c("N", "Y")
    )
  )


map <- list(
  COPD.emphysema                = "Emphysema",
  Interstitial.change           = "Interstitial_disease",
  Fibrosis                      = "Fibrosis",
  Ground.glass                  = "Groundglass_any",
  Interlobular.septal.thickening = "Interlobular_septal_lines",
  Lung_nodule                   = "Lung_nodule",
  Peripheral.opacity            = "Undefined_parenchyma",
  Reticular                     = "Reticular_shadowing",
  bronchiectasis                = "Bronchiectasis",
  bronchial.wall.thickening     = "Bronchial_wall_thickening"
)


#Restrict to comon IDs between the two 
common_ids <- intersect(hrct$id, ctpa$id)

hrct_overlap <- hrct %>%
  filter(id %in% common_ids) %>%
  mutate(
    Groundglass_any = factor(
      if_else(Groundglass_opacity == "Y" | Groundglass_nodules == "Y", "Y", "N"),
      levels = c("N","Y")
    )
  )

ctpa_overlap <- ctpa %>%
  filter(id %in% common_ids)


chisq_results <- lapply(names(map), function(ctpa_col) {
  
  hrct_col <- map[[ctpa_col]]
  
  ctpa_vec <- ctpa_overlap[[ctpa_col]]
  hrct_vec <- hrct_overlap[[hrct_col]]
  
  ctpa_vec <- ctpa_vec[ctpa_vec %in% c("Y","N")]
  hrct_vec <- hrct_vec[hrct_vec %in% c("Y","N")]
  
  ctpa_Y <- sum(ctpa_vec == "Y")
  ctpa_N <- sum(ctpa_vec == "N")
  hrct_Y <- sum(hrct_vec == "Y")
  hrct_N <- sum(hrct_vec == "N")
  
  tab <- matrix(
    c(ctpa_Y, ctpa_N,
      hrct_Y, hrct_N),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(
      Modality = c("CTPA","HRCT"),
      Finding  = c("Y","N")
    )
  )
  
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  
  data.frame(
    CTPA_col  = ctpa_col,
    HRCT_col  = hrct_col,
    ctpa_Y    = ctpa_Y,
    ctpa_N    = ctpa_N,
    hrct_Y    = hrct_Y,
    hrct_N    = hrct_N,
    prop_ctpa = ctpa_Y / (ctpa_Y + ctpa_N),
    prop_hrct = hrct_Y / (hrct_Y + hrct_N),
    statistic = unname(chi$statistic),
    p_value   = chi$p.value
  )
})

chisq_df <- bind_rows(chisq_results)

chisq_df <- chisq_df %>%
  mutate(
    FDR = p.adjust(p_value, method = "fdr"),
    p_value_fmt = format.pval(p_value, digits = 3, eps = 0.001),
    FDR_fmt     = format.pval(FDR,     digits = 3, eps = 0.001)
  )

chisq_df

write.csv(chisq_df, "chi_results.csv", row.names = FALSE)


