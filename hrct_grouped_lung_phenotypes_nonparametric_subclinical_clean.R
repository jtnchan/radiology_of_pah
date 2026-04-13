#This script was written to 1) compare clinical data between groups identified by HRCT features 
# also additional analyses done for: 2) diagnosis_verified, 3) date of HRCT done 

#now also adding in groupings based on subclinical criteria: presence of ILD or COPD 
#not using LFT criteria here for diagnosis as this is what is being investigated 

#Load data ####
library(dplyr)
library(tidyr)
library(gtsummary)
library(stringr)
library(forcats)
library(Publish)
library(googledrive)

combined_data <- read.csv("combined_data.csv", stringsAsFactors=T)  
hrct <- read.csv("hrct_cleaned_data.csv", stringsAsFactors=T) 

#Identify radiological column names 
radiological_cols <- c(
  "fibrotic_disease",
  "interstitial_like_change",
  "inflammatory",
  "Emphysema"
)

lapply(combined_data[radiological_cols], summary)

#setting clinical column names 
clinical_cols <- c(
  "id",
  "FHx", "drug_exposure", "amphetamines", "dasatinib", 
  "anorexigen", "sex", "age_diagnosis", "CCI_adj_score", 
  "cfh_smoking_history.y", "cfh_smoking_current.y", "cfh_smoking_amount.y", 
  "abg_pao2", "abg_paco2", "bs_height", "bs_weight", "bs_bsa", "bs_bmi", 
  "Cardiolipin_norm", "Centromere.Protein.B..CENP.B._norm", 
  "H2a.F2a2..and.H4.F2a1._norm", "Histone.type.IIA_norm", "Jo.1_norm", 
  "La.SS.B.Antigen_norm", "Mi.2b_norm", "Myeloperoxidase_norm", 
  "Proteinase.3_norm", "Pyruvate.Dehydrogenase.from.porcine.hear_norm", 
  "RNP.complex_norm", "Ro.SS.A..Antigen_norm", "SCL.70.Antigen_norm", 
  "Scl.34..Fibrillarin.his.tag._norm", "Smith.antigen..Sm._norm", 
  "Thyroglobulin_norm", "Thyroid.peroxidase_norm", "Transglutaminase_norm", 
  "U1.snRNP.68_norm", "cbt_card_ntprobnp_ngpl", "cbt_card_trop_ugpl", 
  "cbt_card_urate_mmolpl", "cbt_haem_platelets_x10e9pl", 
  "cbt_haem_redcell_dist_pct", "cbt_haem_wbc_x10e9pl", 
  "cbt_haem_serum_protein", "cbt_haem_haematocrit_ratio", 
  "cbt_haem_hb_gpl", "cbt_inflammation_crp_mgpl", "cbt_inflammation_scrp_mgpl", 
  "cbt_iron_iron_umolpl", "cbt_iron_iron_bdg_cap_umolpl", 
  "cbt_iron_ferritin_ugpl", "cbt_iron_transferrin_gpl", 
  "cbt_lipids_cholesterol_mmolpl", "cbt_lipids_hdl_cholesterol_mmolpl", 
  "cbt_lipids_ldl_cholesterol_mmolpl", "cbt_lipids_triglycerides_mmolpl", 
  "cbt_liver_alkaline_phos_iupl", "cbt_liver_albumin_gpl", 
  "cbt_liver_alt_iupl", "cbt_liver_ast_iupl", "cbt_liver_bilirubin_umolpl", 
  "cbt_liver_lactate_dehyd_iupl", "cbt_liver_total_prot_gpl", 
  "cbt_renal_sodium_mmolpl", "cbt_renal_potassium_mmolpl", 
  "cbt_renal_urea_mmolpl", "cbt_renal_creatinine_umolpl", 
  "egfr_mdrd", "cbt_sero_hep_b_sero", "cbt_thyr_freet4_pmolpl", 
  "cbt_thyr_tsh_mupl", "cfe_rest_spo2", "cfe_bp_systolic", 
  "cfe_bp_mean", "cfe_bp_diastolic", "cfe_heart_rate", 
  "cfe_jugular_venous_pressure_select", "cfe_digital_clubbing", 
  "cfe_spider_naevi", "cfe_hf_ankle_swelling", "cfe_hf_ascites", 
  "cfe_supplemental_oxygen_level", "cfe_supplemental_oxygen", 
  "cfh_syncope", "cfh_haemoptysis_hospitalization", "cfh_raynauds", 
  "birth_year", "ec_percicardial_effusion", "ec_tricuspid_apse", 
  "ec_right_atrial_area", "ec_left_atrial_size", "ec_right_ventricle", 
  "el_rhythm", "el_qrs", "el_rbbb", "el_dominant_r_wave", 
  "el_ecg", "smwd", "shuttle_distance", "spo2_diff_6mwd", 
  "ep_1_oxygen_saturation_pre", "ep_1_oxygen_saturation_post", 
  "functional_class", "hb_heart_rate", "hb_sp_syst", "hb_sp_dias", 
  "hb_sp_mean", "hb_lvedp", "hb_pawp_m", "hb_pap_s", "hb_pap_d", 
  "hb_pap_m", "hb_rap_m", "pcwp_adj", "ci", "pp", 
  "hb_cardiac_output_value_1", "hb_cardiac_index_value_1", 
  "hb_sa_o2", "hb_sv_o2", "hb_pvr_calc", "hv_vasodilator_responder", 
  "lf_fev1_liters", "lf_fev1_pc", "lf_fev1_z_score", "lf_fvc_liters", 
  "lf_fvc_pc", "lf_fvc_z_score", "fev1_fvc", "lf_tlc_liters", 
  "lf_tlc_pc", "lf_tlc_z_score", "lf_kco_mmol", 
  "lf_kco_pc", "lf_kco_z_score", "lf_va_pc", "lf_va_z_score", 
  "lf_dlco", "lf_supplemental_oxygen_level", "lf_supplemental_oxygen", 
  "obstructive_pfts"
)

#select clinical variables of interest (eg getting rid of test done/not done, test date) and radiological variables 
combined_data <- combined_data %>%
  select(all_of(clinical_cols), all_of(radiological_cols))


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

#Correct factor levels for some categorical variables 
summary(combined_data %>%
          select(c(cbt_sero_hep_b_sero, 
                   cfe_supplemental_oxygen, 
                   cfh_syncope, 
                   lf_supplemental_oxygen)))

levels(combined_data$cfh_syncope)

# keep cbt_sero_hep_b_sero the same 
# correct cfe_supplemental_oxygen, cfh_syncope, and lf_supplemental_oxygen

combined_data <- combined_data %>%
  mutate(
    cfe_supplemental_oxygen = factor(ifelse(cfe_supplemental_oxygen %in% c("Lmin", "%"), "Y", as.character(cfe_supplemental_oxygen))),
    cfh_syncope = factor(ifelse(cfh_syncope == "UNK", NA, as.character(cfh_syncope))),
    lf_supplemental_oxygen = factor(ifelse(lf_supplemental_oxygen %in% c("Lmin", "%"), "Y", as.character(lf_supplemental_oxygen)))
  )

summary(combined_data %>%
          select(c(cbt_sero_hep_b_sero, 
                   cfe_supplemental_oxygen, 
                   cfh_syncope, 
                   lf_supplemental_oxygen)))

# List of clinical columns that are continuous
existing_clinical_cols <- intersect(clinical_cols, colnames(combined_data))
continuous_vars_clinical <- existing_clinical_cols[sapply(combined_data[existing_clinical_cols], is.numeric)]
print(continuous_vars_clinical)

# List of clinical columns that are categorical
existing_clinical_cols <- intersect(clinical_cols, colnames(combined_data))
categorical_vars_clinical <- existing_clinical_cols[sapply(combined_data[existing_clinical_cols], is.factor)]
print(categorical_vars_clinical)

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
colnames(comorb_fulldata)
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


#merging with hrct and clinical data 
combined_data <- left_join(combined_data, pivoted_df, by = "id") 

# Unique rows in combined_data
unique_hrct <- anti_join(combined_data, pivoted_df, by = "id")
num_unique_hrct <- nrow(unique_hrct)
print(num_unique_hrct) #n=63 
    #These 63 patients do not have comorb diagnosis so do not have any comorbidities 

#remove "id" column 
combined_data <- combined_data[ , !(names(combined_data) %in% "id")]
categorical_vars_clinical <- categorical_vars_clinical[categorical_vars_clinical != "id"]

#1. Fibrotic disease ####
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

# Kruskal-Wallis tests for multiple group comparison
fibrotic_disease_test_results <- lapply(continuous_vars_clinical, function(var) {
  counts <- table(combined_data$fibrotic_col)
  
  if (sum(counts > 1) >= 2) { 
    tryCatch({
      test_result <- kruskal.test(combined_data[[var]] ~ combined_data$fibrotic_col)
      
      # summarize medians and IQRs by group
      group_summaries <- tapply(combined_data[[var]], combined_data$fibrotic_col, function(x) {
        sprintf("%.2f (%.2f–%.2f)",
                median(x, na.rm = TRUE),
                quantile(x, 0.25, na.rm = TRUE),
                quantile(x, 0.75, na.rm = TRUE))
      })
      
      result <- list(
        Variable = var,
        Test_Used = "Kruskal-Wallis",
        p.value = test_result$p.value,
        Statistic = test_result$statistic
      )
      
      # add summaries 
      for (grp in names(group_summaries)) {
        result[[paste0(grp, "_Median_IQR")]] <- group_summaries[[grp]]
      }
      
      return(result)
      
    }, error = function(e) {
      return(list(Variable = var, Test_Used = NA, p.value = NA, Statistic = NA))
    })
    
  } else {
    return(list(Variable = var, Test_Used = NA, p.value = NA, Statistic = NA))
  }
})

# list to data frame 
fibrotic_disease_test_results_df <- bind_rows(lapply(fibrotic_disease_test_results, as.data.frame))

# FDR (Benjamini-Hochberg) correction
fibrotic_disease_test_results_df$adjusted_p.values <- p.adjust(fibrotic_disease_test_results_df$p.value, method = "BH")
print(fibrotic_disease_test_results_df)

# export
write.csv(fibrotic_disease_test_results_df, "subclinical_fibrotic_disease_kruskal_results.csv", row.names = FALSE)

# filter significant results
significant_fibrotic_disease_t_test_results_df <- fibrotic_disease_test_results_df %>%
  filter(adjusted_p.values < 0.05) %>%
  mutate(Radiological_group = "Fibrotic_disease_grouped")

# print
print(significant_fibrotic_disease_t_test_results_df)
write.csv(significant_fibrotic_disease_t_test_results_df, "subclinical_significant_fibrotic_disease_kruskal_results.csv")

# chi-squared test for categorical variables across fibrotic_col groups ####
test_results <- list()

group_labels <- sort(unique(as.character(combined_data$fibrotic_col)))

for (var in categorical_vars_clinical) {
  
  table_data <- table(combined_data[[var]], combined_data$fibrotic_col)
  
  # valid contingency
  if (nrow(table_data) >= 2 && ncol(table_data) >= 2) {
    
    test_result <- tryCatch({
      chisq.test(table_data)
    }, error = function(e) NULL)
    
    # frequency summaries for each group
    group_freqs <- lapply(group_labels, function(grp) {
      tryCatch({
        prop_vals <- prop.table(table_data, margin = 2)[, grp] * 100
        summary <- paste0(names(prop_vals), ": ", sprintf("%.1f%%", prop_vals))
        result <- paste(summary, collapse = " | ")
        names(result) <- grp
        result
      }, error = function(e) NA)
    })
    
    if (!is.null(test_result)) {
      result_row <- data.frame(
        Variable = var,
        Test = "Chi-squared",
        p.value = test_result$p.value,
        statistic = as.numeric(test_result$statistic),
        df = as.numeric(test_result$parameter),
        stringsAsFactors = FALSE
      )
      
      for (i in seq_along(group_labels)) {
        result_row[[paste0(group_labels[i], "_Freq(%)")]] <- group_freqs[[i]]
      }
      
      test_results[[var]] <- result_row
    } else {
      # Test failed
      result_row <- data.frame(
        Variable = var,
        Test = "Chi-squared",
        p.value = NA,
        statistic = NA,
        df = NA,
        stringsAsFactors = FALSE
      )
      
      for (grp in group_labels) {
        result_row[[paste0(grp, "_Freq(%)")]] <- NA
      }
      
      test_results[[var]] <- result_row
    }
    
  } else {
    # if not valid 
    result_row <- data.frame(
      Variable = var,
      Test = NA,
      p.value = NA,
      statistic = NA,
      df = NA,
      stringsAsFactors = FALSE
    )
    
    for (grp in group_labels) {
      result_row[[paste0(grp, "_Freq(%)")]] <- NA
    }
    
    test_results[[var]] <- result_row
  }
}

# compile
fibrotic_col_chi_test_results_df <- do.call(rbind, test_results)

# FDR
fibrotic_col_chi_test_results_df$adjusted_p.values <- p.adjust(fibrotic_col_chi_test_results_df$p.value, method = "BH")
print(fibrotic_col_chi_test_results_df)

# save
write.csv(fibrotic_col_chi_test_results_df, "subclinical_fibrotic_col_chi_test_results.csv", row.names = FALSE)

# filter for significant results
significant_fibrotic_col_chi_test_results_df <- fibrotic_col_chi_test_results_df %>%
  filter(adjusted_p.values < 0.05) %>%
  mutate(Radiological_group = "Fibrotic_col_grouped")

# print
print(significant_fibrotic_col_chi_test_results_df)

# save
write.csv(significant_fibrotic_col_chi_test_results_df, "subclinical_significant_fibrotic_col_chi_results.csv", row.names = FALSE)

#2. Interstitial-like change ####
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

#Kruskall wallis test for interstitial ####
interstitial_disease_test_results <- lapply(continuous_vars_clinical, function(var) {
  counts <- table(combined_data$interstitial_col)
  
  if (sum(counts > 1) >= 2) { 
    tryCatch({
      test_result <- kruskal.test(combined_data[[var]] ~ combined_data$interstitial_col)
      
      # summarize medians and IQRs by group
      group_summaries <- tapply(combined_data[[var]], combined_data$interstitial_col, function(x) {
        sprintf("%.2f (%.2f–%.2f)",
                median(x, na.rm = TRUE),
                quantile(x, 0.25, na.rm = TRUE),
                quantile(x, 0.75, na.rm = TRUE))
      })
      
      result <- list(
        Variable = var,
        Test_Used = "Kruskal-Wallis",
        p.value = test_result$p.value,
        Statistic = test_result$statistic
      )
      
      # add group summaries
      for (grp in names(group_summaries)) {
        result[[paste0(grp, "_Median_IQR")]] <- group_summaries[[grp]]
      }
      
      return(result)
      
    }, error = function(e) {
      return(list(Variable = var, Test_Used = NA, p.value = NA, Statistic = NA))
    })
    
  } else {
    return(list(Variable = var, Test_Used = NA, p.value = NA, Statistic = NA))
  }
})

# as df
interstitial_disease_test_results_df <- bind_rows(lapply(interstitial_disease_test_results, as.data.frame))

# FDR
interstitial_disease_test_results_df$adjusted_p.values <- p.adjust(interstitial_disease_test_results_df$p.value, method = "BH")
print(interstitial_disease_test_results_df)

# save
write.csv(interstitial_disease_test_results_df, "subclinical_interstitial_t_test_results.csv", row.names = FALSE)


# Filter significant
significant_interstitial_disease_test_results_df <- interstitial_disease_test_results_df %>%
  filter(adjusted_p.values < 0.05) %>%
  mutate(Radiological_group = "Interstitial_disease_grouped")

print(significant_interstitial_disease_test_results_df)

# save
write.csv(significant_interstitial_disease_test_results_df, "subclinical_significant_interstitial_t_test_results.csv", row.names = FALSE)



# Chi squared test for interstitial ####
test_results_interstitial <- list()

group_labels_interstitial <- unique(as.character(combined_data$interstitial_col))

for (var in categorical_vars_clinical) {
  
  table_data <- table(combined_data[[var]], combined_data$interstitial_col)
  
  if (nrow(table_data) >= 2 && ncol(table_data) >= 2) {
    test_result <- tryCatch({
      chisq.test(table_data)
    }, error = function(e) {
      return(NULL)
    })
    
    group_freqs <- lapply(seq_along(group_labels_interstitial), function(i) {
      group_name <- group_labels_interstitial[i]
      tryCatch({
        prop_vals <- prop.table(table_data, margin = 2)[, i] * 100
        summary <- paste0(names(prop_vals), ": ", sprintf("%.1f%%", prop_vals))
        result <- paste(summary, collapse = " | ")
        names(result) <- group_name
        result
      }, error = function(e) {
        NA
      })
    })
    
    if (!is.null(test_result)) {
      result_row <- data.frame(
        Variable = var,
        Test = "Chi-squared",
        p.value = test_result$p.value,
        statistic = test_result$statistic,
        df = test_result$parameter,
        stringsAsFactors = FALSE
      )
      
      for (i in seq_along(group_labels_interstitial)) {
        result_row[[paste0(group_labels_interstitial[i], "_Freq(%)")]] <- group_freqs[[i]]
      }
      
      test_results_interstitial[[var]] <- result_row
    } else {
      result_row <- data.frame(
        Variable = var,
        Test = "Chi-squared",
        p.value = NA,
        statistic = NA,
        df = NA,
        stringsAsFactors = FALSE
      )
      for (group_name in group_labels_interstitial) {
        result_row[[paste0(group_name, "_Freq(%)")]] <- NA
      }
      test_results_interstitial[[var]] <- result_row
    }
    
  } else {
    result_row <- data.frame(
      Variable = var,
      Test = NA,
      p.value = NA,
      statistic = NA,
      df = NA,
      stringsAsFactors = FALSE
    )
    for (group_name in group_labels_interstitial) {
      result_row[[paste0(group_name, "_Freq(%)")]] <- NA
    }
    test_results_interstitial[[var]] <- result_row
  }
}

interstitial_col_chi_test_results_df <- do.call(rbind, test_results_interstitial)

interstitial_col_chi_test_results_df$adjusted_p.values <- p.adjust(interstitial_col_chi_test_results_df$p.value, method = "BH")
print(interstitial_col_chi_test_results_df)

# save
write.csv(interstitial_col_chi_test_results_df, "subclinical_interstitial_chi_test_results.csv", row.names = FALSE)

# Filter significant 
significant_interstitial_col_chi_test_results_df <- interstitial_col_chi_test_results_df %>%
  filter(adjusted_p.values < 0.05) %>%
  mutate(Radiological_group = "Interstitial_col_grouped")

print(significant_interstitial_col_chi_test_results_df)

# save
write.csv(significant_interstitial_col_chi_test_results_df, "subclinical_significant_interstitial_chi_test_results.csv", row.names = FALSE)



#3. inflammatory vs clean ####
# T-tests & Wilcoxon tests ####
inflammatory_test_results <- lapply(continuous_vars_clinical, function(var) {
  counts <- table(combined_data$inflammatory)   # number of observations in each group. Need >1 in each.
  
  if (all(counts > 1)) { 
    tryCatch({
      # get group labels
      group_labels <- unique(combined_data$inflammatory)
      group1_data <- combined_data[[var]][combined_data$inflammatory == group_labels[1]]
      group2_data <- combined_data[[var]][combined_data$inflammatory == group_labels[2]]
      
      # extract data for each group
      group1 <- combined_data[[var]][combined_data$inflammatory == unique(combined_data$inflammatory)[1]]
      group2 <- combined_data[[var]][combined_data$inflammatory == unique(combined_data$inflammatory)[2]]
      
      # Shapiro-Wilk test
      normal1 <- shapiro.test(group1)$p.value > 0.05
      normal2 <- shapiro.test(group2)$p.value > 0.05
      
      if (normal1 & normal2) {
        test_result <- t.test(combined_data[[var]] ~ combined_data$inflammatory) # t-test if both normal 
        test_used <- "T-test"
      } else {
        test_result <- wilcox.test(combined_data[[var]] ~ combined_data$inflammatory) # Wilcoxon test if normality is violated
        test_used <- "Wilcoxon test"
      }
      
      # Median summaries
      summary1 <- sprintf("%.2f (%.2f–%.2f)",
                          median(group1_data, na.rm = TRUE),
                          quantile(group1_data, 0.25, na.rm = TRUE),
                          quantile(group1_data, 0.75, na.rm = TRUE))
      
      summary2 <- sprintf("%.2f (%.2f–%.2f)",
                          median(group2_data, na.rm = TRUE),
                          quantile(group2_data, 0.25, na.rm = TRUE),
                          quantile(group2_data, 0.75, na.rm = TRUE))
      
      return(list(
        Variable = var,
        Test_Used = test_used,
        p.value = test_result$p.value,
        Statistic = test_result$statistic,
        Group1_Median_IQR = summary1,
        Group2_Median_IQR = summary2
      ))
      
    }, error = function(e) {
      return(list(
        Variable = var,
        Test_Used = NA,
        p.value = NA,
        Statistic = NA,
        Group1_Median_IQR = NA,
        Group2_Median_IQR = NA
      ))
    })
  } else {
    return(list(
      Variable = var,
      Test_Used = NA,
      p.value = NA,
      Statistic = NA,
      Group1_Median_IQR = NA,
      Group2_Median_IQR = NA
    ))
  }
})


# as df
inflammatory_test_results_df <- do.call(rbind, lapply(inflammatory_test_results, as.data.frame))
print(inflammatory_test_results_df)

# rename columns
group_labels <- unique(as.character(combined_data$inflammatory))
names(inflammatory_test_results_df)[which(names(inflammatory_test_results_df) == "Group1_Median_IQR")] <- paste0(group_labels[1], "_Median_IQR")
names(inflammatory_test_results_df)[which(names(inflammatory_test_results_df) == "Group2_Median_IQR")] <- paste0(group_labels[2], "_Median_IQR")


# FDR
inflammatory_test_results_df$adjusted_p.values <- p.adjust(inflammatory_test_results_df$p.value, method = "BH")

#write all results 
write.csv(inflammatory_test_results_df, "all_inflammatory_t_test_results.csv")


# filter significant
significant_inflammatory_test_results_df <- filter(inflammatory_test_results_df, adjusted_p.values < 0.05)
print(significant_inflammatory_test_results_df)

significant_inflammatory_test_results_df <- significant_inflammatory_test_results_df %>%
  mutate(Radiological_group = "inflammatory")

print(significant_inflammatory_test_results_df)

write.csv(significant_inflammatory_test_results_df, "nonPara_significant_inflammatory_test_results.csv")

# Chi-squared test ####
test_results <- list()

  group_labels <- unique(as.character(combined_data$inflammatory))
  group1_label <- group_labels[1]
  group2_label <- group_labels[2]

  
  # chi-squared
  for (var in categorical_vars_clinical) {
    
    table_data <- table(combined_data[[var]], combined_data$inflammatory)
    
    # make sure contingency table has enough observations
    if (nrow(table_data) >= 2 && ncol(table_data) >= 2) {
      test_result <- tryCatch({
        chisq.test(table_data)
      }, error = function(e) {
        return(NULL)
      })
      
      # frequency summary for each group
      freq_group1 <- tryCatch({
        prop1 <- prop.table(table_data, margin = 2)[, 1] * 100
        summary <- paste0(names(prop1), ": ", sprintf("%.1f%%", prop1))
        paste(summary, collapse = " | ")
      }, error = function(e) {
        NA
      })
      
      freq_group2 <- tryCatch({
        prop2 <- prop.table(table_data, margin = 2)[, 2] * 100
        summary <- paste0(names(prop2), ": ", sprintf("%.1f%%", prop2))
        paste(summary, collapse = " | ")
      }, error = function(e) {
        NA
      })
      
      if (!is.null(test_result)) {
        test_results[[var]] <- data.frame(
          Variable = var,
          Test = "Chi-squared",
          p.value = test_result$p.value,
          statistic = test_result$statistic,
          df = test_result$parameter,
          stringsAsFactors = FALSE
        )
        test_results[[var]][[paste0(group1_label, "_Freq(%)")]] <- freq_group1
        test_results[[var]][[paste0(group2_label, "_Freq(%)")]] <- freq_group2
      } else {
        test_results[[var]] <- data.frame(
          Variable = var,
          Test = "Chi-squared",
          p.value = NA,
          statistic = NA,
          df = NA,
          stringsAsFactors = FALSE
        )
        test_results[[var]][[paste0(group1_label, "_Freq(%)")]] <- NA
        test_results[[var]][[paste0(group2_label, "_Freq(%)")]] <- NA
      }
    } else {
      test_results[[var]] <- data.frame(
        Variable = var,
        Test = NA,
        p.value = NA,
        statistic = NA,
        df = NA,
        stringsAsFactors = FALSE
      )
      test_results[[var]][[paste0(group1_label, "_Freq(%)")]] <- NA
      test_results[[var]][[paste0(group2_label, "_Freq(%)")]] <- NA
    }
  }
  

inflammatory_fisher_chi_test_results_df <- do.call(rbind, test_results)
print(inflammatory_fisher_chi_test_results_df)

# FDR
inflammatory_fisher_chi_test_results_df$adjusted_p.values <- p.adjust(inflammatory_fisher_chi_test_results_df$p.value, method = "BH")

#write all results 
write.csv(inflammatory_fisher_chi_test_results_df, "all_inflammatory_chi_test_results.csv")


# filter significant
significant_inflammatory_fisher_chi_test_results_df <- filter(inflammatory_fisher_chi_test_results_df, adjusted_p.values < 0.05)
print(significant_inflammatory_fisher_chi_test_results_df)
#NONE 

# significant_inflammatory_fisher_chi_test_results_df <- significant_inflammatory_fisher_chi_test_results_df %>%
#   mutate(Radiological_group = "inflammatory")
# print(significant_inflammatory_fisher_chi_test_results_df)

# write.csv(significant_inflammatory_fisher_chi_test_results_df, "significant_inflammatory_fisher_chi_test_results.csv")

#4. Emphysema vs clean ####
#emphysema grouping 
#subclinical: no copd but emphysema = Y 
#clinical: copd regardless of emphysema
#clean: no copd, emphysema = N 
# Here I am not filtering for PFT as this is what we are investigating! 

combined_data <- combined_data %>%
  mutate(
    emphysema_col = case_when(
      copd == 'yes' ~ 'clinical',
      Emphysema == 'Y' & (copd == 'no' | copd == '' | is.na(copd)) ~ 'subclinical',
      Emphysema == 'N' & (copd == 'no' | copd == '' | is.na(copd)) ~ 'clean'
    ),
    emphysema_col = factor(emphysema_col, levels = c('clinical', 'subclinical', 'clean'))
  )

summary(combined_data$emphysema_col)


# Kruskall-Wallis tests #####
emphysema_test_results <- lapply(continuous_vars_clinical, function(var) {
  counts <- table(combined_data$emphysema_col)
  
  if (sum(counts > 1) >= 2) { 
    tryCatch({
      test_result <- kruskal.test(combined_data[[var]] ~ combined_data$emphysema_col)
      
      # summarize medians and IQRs by group
      group_summaries <- tapply(combined_data[[var]], combined_data$emphysema_col, function(x) {
        sprintf("%.2f (%.2f–%.2f)",
                median(x, na.rm = TRUE),
                quantile(x, 0.25, na.rm = TRUE),
                quantile(x, 0.75, na.rm = TRUE))
      })
      
      result <- list(
        Variable = var,
        Test_Used = "Kruskal-Wallis",
        p.value = test_result$p.value,
        Statistic = test_result$statistic
      )
      
      # group summaries
      for (grp in names(group_summaries)) {
        result[[paste0(grp, "_Median_IQR")]] <- group_summaries[[grp]]
      }
      
      return(result)
      
    }, error = function(e) {
      return(list(Variable = var, Test_Used = NA, p.value = NA, Statistic = NA))
    })
    
  } else {
    return(list(Variable = var, Test_Used = NA, p.value = NA, Statistic = NA))
  }
})


# as df
emphysema_test_results_df <- do.call(rbind, lapply(emphysema_test_results, as.data.frame))
print(emphysema_test_results_df)

# FDR
emphysema_test_results_df$adjusted_p.values <- p.adjust(emphysema_test_results_df$p.value, method = "BH")
print(emphysema_test_results_df)

#Write all results 
write.csv(emphysema_test_results_df, "subclinical_emphysema_t_test_results.csv")


# filter significant
significant_emphysema_test_results_df <- filter(emphysema_test_results_df, adjusted_p.values < 0.05)
print(significant_emphysema_test_results_df)

significant_emphysema_test_results_df <- significant_emphysema_test_results_df %>%
  mutate(Radiological_group = "emphysema")

print(significant_emphysema_test_results_df)

write.csv(significant_emphysema_test_results_df, "subclinical_significant_emphysema_test_results.csv")

# Chi-squared test ####
test_results_emphysema <- list()

group_labels_emphysema <- unique(as.character(combined_data$emphysema_col))

for (var in categorical_vars_clinical) {
  
  table_data <- table(combined_data[[var]], combined_data$emphysema_col)
  
  if (nrow(table_data) >= 2 && ncol(table_data) >= 2) {
    test_result <- tryCatch({
      chisq.test(table_data)
    }, error = function(e) {
      return(NULL)
    })
    
    group_freqs <- lapply(seq_along(group_labels_emphysema), function(i) {
      group_name <- group_labels_emphysema[i]
      tryCatch({
        prop_vals <- prop.table(table_data, margin = 2)[, i] * 100
        summary <- paste0(names(prop_vals), ": ", sprintf("%.1f%%", prop_vals))
        result <- paste(summary, collapse = " | ")
        names(result) <- group_name
        result
      }, error = function(e) {
        NA
      })
    })
    
    if (!is.null(test_result)) {
      result_row <- data.frame(
        Variable = var,
        Test = "Chi-squared",
        p.value = test_result$p.value,
        statistic = test_result$statistic,
        df = test_result$parameter,
        stringsAsFactors = FALSE
      )
      
      for (i in seq_along(group_labels_emphysema)) {
        result_row[[paste0(group_labels_emphysema[i], "_Freq(%)")]] <- group_freqs[[i]]
      }
      
      test_results_emphysema[[var]] <- result_row
    } else {
      result_row <- data.frame(
        Variable = var,
        Test = "Chi-squared",
        p.value = NA,
        statistic = NA,
        df = NA,
        stringsAsFactors = FALSE
      )
      for (group_name in group_labels_emphysema) {
        result_row[[paste0(group_name, "_Freq(%)")]] <- NA
      }
      test_results_emphysema[[var]] <- result_row
    }
    
  } else {
    result_row <- data.frame(
      Variable = var,
      Test = NA,
      p.value = NA,
      statistic = NA,
      df = NA,
      stringsAsFactors = FALSE
    )
    for (group_name in group_labels_emphysema) {
      result_row[[paste0(group_name, "_Freq(%)")]] <- NA
    }
    test_results_emphysema[[var]] <- result_row
  }
}


emphysema_fisher_chi_test_results_df <- do.call(rbind, test_results)
print(emphysema_fisher_chi_test_results_df)

# FDR
emphysema_fisher_chi_test_results_df$adjusted_p.values <- p.adjust(emphysema_fisher_chi_test_results_df$p.value, method = "BH")

#Write all results 
write.csv(emphysema_fisher_chi_test_results_df, "subclinical_emphysema_fisher_chi_test_results.csv")


# filter significant
significant_emphysema_fisher_chi_test_results_df <- filter(emphysema_fisher_chi_test_results_df, adjusted_p.values < 0.05)
print(significant_emphysema_fisher_chi_test_results_df)

significant_emphysema_fisher_chi_test_results_df <- significant_emphysema_fisher_chi_test_results_df %>%
  mutate(Radiological_group = "emphysema")
print(significant_emphysema_fisher_chi_test_results_df)

write.csv(significant_emphysema_fisher_chi_test_results_df, "subclinical_significant_emphysema_fisher_chi_test_results.csv")

