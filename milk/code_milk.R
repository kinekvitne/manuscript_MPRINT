# set wd
setwd("/Users/kinekvitne/Library/CloudStorage/OneDrive-UniversityofCalifornia,SanDiegoHealth/POSTDOC/UCSD/PROJECTS/MPRINT/Data_analysis/manuscript_MPRINT/milk")

library(tidyverse)
library(mixOmics)
library(ggpubr)
library(vegan)
library(caret)
library(limma) 
library(patchwork)
library(rstatix)
library(Spectra) 
library(MsBackendMgf) 
library(homologueDiscoverer)
library(lme4)
library(lmerTest)
library(ComplexUpset)
library(viridis)
library(dplyr)
library(emmeans)

########################
### Metadata disease ###
#######################

metadata_disease <- read_csv("data/metadata_abx_indication.csv") 

metadata_disease %>%
  count(broad_indication_abx) %>%
  mutate(percent = n / sum(n) * 100)

####################################
### Targeted ABX quantification ###
##################################

metadata_milk_targeted <- read_csv("data/milk_targeted_abx_data.csv") %>% 
  mutate(antibiotic = case_when(
    antibiotic == "Bactrim" ~ "Sulfamethoxazole_trimethoprim",
    antibiotic == "Keflex" ~ "Cephalexin",
    antibiotic == "Macrobid" ~ "Nitrofurantoin",
    antibiotic == "Nitrofurantonin" ~ "Nitrofurantoin",
    antibiotic == "Augmentin" ~ "Amoxicillin",
    TRUE ~ antibiotic
  )) %>% 
  dplyr::filter(!group == "Baseline")

metadata_milk_targeted2 <- metadata_milk_targeted %>%
  mutate(
    detected = if_else(abx_concentration == "<LLoQ", "No", "Yes")
  )

metadata_milk_targeted_pid <- metadata_milk_targeted2 %>%
  arrange(desc(detected == "Yes")) %>%
  distinct(pid, .keep_all = TRUE)

plot_targeted <- metadata_milk_targeted_pid %>%
  count(detected) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = "All", y = prop, fill = detected)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#AE2012", "No"  = "#cccccb")) +
  labs(title = "Milk ABX Detection", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "milk/figures/plot_targeted_2.svg", plot = plot_targeted, device = "svg", width = 1.2, height = 2.2, dpi = "retina")


### Concentration plot
abx_conc_targeted <- metadata_milk_targeted2 %>% 
  filter(detected == "Yes") %>%
  mutate(abx_concentration = as.numeric(abx_concentration)) 

plot_concentration <- abx_conc_targeted %>% ggplot(aes(
  x = fct_reorder(antibiotic, abx_concentration),
  y = abx_concentration)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(color = "#AE2012", width = 0.2, alpha = 0.5) +
  coord_flip() +
  labs(
    title = "Milk - ABX Concentrations",
    x = "Antibiotic",
    y = "Concentration (ng/mL)"
  ) +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 8),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "milk/figures/plot_concentration.svg", plot = plot_concentration, device = "svg", width = 3, height = 2.2, dpi = "retina")

min(abx_conc_targeted$abx_concentration)
max(abx_conc_targeted$abx_concentration)

# Read in metadata
metadata_milk <- read_csv("data/metadata_milk.csv") 
metadata_milk <- metadata_milk %>% 
  select(pid, sampleid_milk, group, sample_timepoint, everything())

metadata <- read_csv("data/metadata.csv") %>%
  dplyr::mutate(pid = as.character(pid)) %>%
  dplyr::mutate(pid_split = case_when(pid == 1 & timeframe == 3 ~ "1_2",
                                      pid == 23 & timeframe == 4 ~ "23_2",
                                      pid == 47 & timeframe == 3 ~ "47_2",
                                      TRUE ~ pid)) %>% 
  relocate(pid_split, .after = pid) %>%
  dplyr::mutate(subject_id = paste(pid, source, sep = "_")) %>% 
  mutate(antibiotic = case_when(
    antibiotic == "Bactrim" ~ "Sulfamethoxazole_trimethoprim",
    antibiotic == "Keflex" ~ "Cephalexin",
    antibiotic == "Macrobid" ~ "Nitrofurantoin",
    antibiotic == "Nitrofurantonin" ~ "Nitrofurantoin",
    antibiotic == "Augmentin" ~ "Amoxicillin_clavulanate",
    TRUE ~ antibiotic
  )) %>% 
  dplyr::filter(source == "Mom") %>%
  mutate(shared_sampleid = paste0(gsub("STL", "HM", sampleid, fixed = TRUE))) %>% 
  select(pid, pid_split, sampleid, shared_sampleid, source, group, sample_timepoint, everything()) %>% 
  select(-timeframe, -matched_pid)
metadata$filename <- sub("^[^_]*_[^_]*_", "", metadata$filename)

abx_group <- metadata %>% 
  dplyr::filter(sample_timepoint == "ABX") %>%  
  distinct(pid, .keep_all = TRUE)

abx_percent <- abx_group %>%
  count(antibiotic) %>%
  mutate(percent = n / sum(n) * 100,
         antibiotic = fct_reorder(antibiotic, percent))

abx_colors <- c(
  "Amoxicillin" = "#0f2e4d",
  "Amoxicillin_clavulanate" = "#4a7ebb",
  "Azithromycin" = "#a3d8ff",
  "Cephalexin" = "#1f4c7a",
  "Clindamycin" = "#8C2C2C",
  "Doxycycline" = "#db4e4e",
  "Sulfamethoxazole_trimethoprim" = "#de9595",
  "Nitrofurantoin" = "#80cfff",
  "Penicillin" = "#cd5c5c",
  "Metronidazole" = "#b63838"
)

abx_use_plot <- ggplot(abx_percent, aes(x = "Antibiotic Use", y = percent, fill = antibiotic)) +
  geom_bar(stat = "identity", width = 0.5) +
  scale_y_continuous(labels = scales::percent_format(scale = 1), limits = c(0, 100)) +
  scale_fill_manual(values = abx_colors) +
  labs(title = "Maternal ABX use",
       x = NULL,
       y = "Usage (%)") +
  theme_classic() +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8))

#ggsave(plot = abx_use_plot, filename = "milk/figures/abx_use_plot.svg", device = "svg", dpi = "retina", height = 2.5, width = 4)





#########################################
### UNTARGETED METABOLOMICS ANALYSIS ###
#######################################

# Read in data
feature_table_milk <- read_csv("data/gnps_quant.csv")
colnames(feature_table_milk)[3] <- "RT"
sequence_milk <- read_csv("data/sequence_milk.csv")
annotations_milk <- read.delim("data/milk_annotations.tsv")
annotations_milk$X.Scan. <- as.character(annotations_milk$X.Scan.)

annotations_milk_carnitines <- read.delim("data/milk_annotations_carnitine.tsv") 
annotations_milk_carnitines$X.Scan. <- as.character(annotations_milk_carnitines$X.Scan.)

annotations_milk_drugs <- read.delim("data/milk_annotations_druglib.tsv")
annotations_milk_drugs$X.Scan. <- as.character(annotations_milk_drugs$X.Scan.)

annotations_milk_synthesis_filtered <- read.delim("data/milk_annotations_synthesis_filtered.tsv")
annotations_milk_synthesis_filtered$X.Scan. <- as.character(annotations_milk_synthesis_filtered$X.Scan.)

annotations_comb <- bind_rows(annotations_milk, annotations_milk_drugs, annotations_milk_carnitines,
                              annotations_milk_synthesis_filtered) %>%
  distinct(X.Scan., .keep_all = TRUE)

info_feature_milk <- feature_table_milk %>% dplyr::select(1:3,7)
colnames(info_feature_milk) <- c("Feature", "mz", "RT", "Corr_ID")
info_feature_milk$Feature <- as.character(info_feature_milk$Feature)

info_feature_complete_milk <- info_feature_milk %>% 
  left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  dplyr::select(1:4,18,24) %>% 
  dplyr::filter(RT >= 0.20 & RT <= 9) 

##### MASSQL POST VALIDATION #####

BA_Nacyl_query <- read.delim("data/massql_milk_BA_2percent_Nacyl.tsv")
names(BA_Nacyl_query)[names(BA_Nacyl_query) == "X.Scan."] <- "Feature"
BA_Nacyl_query_filter <- BA_Nacyl_query %>% 
  dplyr::filter(str_detect(pattern = "Did not pass", query_validation)) %>% 
  dplyr::filter(str_detect(LibraryName,
                           "GNPS-BILE-ACID-MODIFICATIONS|GNPS-N-ACYL-LIPIDS-MASSQL|GNPS-MASSQL-BILE-ACID-ISOMER.mgf"))

carnitine_query <- read.delim("data/massql_milk_carnitine.tsv")
names(carnitine_query)[names(carnitine_query) == "X.Scan."] <- "Feature"
carnitine_query_filter <- carnitine_query %>% 
  dplyr::filter(str_detect(pattern = "Did not pass", query_validation)) %>% 
  dplyr::filter(str_detect(pattern = "Carnitines_library_2025_testing_V2_MassQL_only.mgf", LibraryName))

info_feature_complete_filter <- info_feature_complete_milk %>%
  mutate(Compound_Name = if_else(
    Feature %in% BA_Nacyl_query_filter$Feature | Feature %in% carnitine_query_filter$Feature,
    NA_character_, Compound_Name)) 


# Data table
data <- feature_table_milk %>% 
  dplyr::filter(RT >= 0.20 & RT <= 9) %>%
  column_to_rownames("row ID") %>% dplyr::select(contains("Peak")) %>% 
  t() %>% as.data.frame() %>% rownames_to_column("SampleID") %>% 
  arrange(SampleID) %>% distinct(SampleID, .keep_all = TRUE)

data$SampleID <- gsub(".mzML Peak area", "", data$SampleID) 

data_filtered <- data %>% 
  mutate(SampleID = sub("_[0-9]{10,}$", "", SampleID)) 

data_2 <- data_filtered %>%
  mutate(SampleID = if_else(
    str_detect(SampleID, "[0-9]{2}HM[0-9]{4}-M[0-9]"),
    str_extract(SampleID, "[0-9]{2}HM[0-9]{4}-M[0-9]"), 
    SampleID))

sequence_milk_2 <- sequence_milk %>% 
  mutate(`SampleID` = if_else(
    str_detect(`SampleID`, "[0-9]{2}HM[0-9]{4}-M[0-9]"),
    str_extract(`SampleID`, "[0-9]{2}HM[0-9]{4}-M[0-9]"),
    `SampleID`))

metadata_metabolomics_milk <- metadata_milk %>% 
  dplyr::left_join(data_2 %>% dplyr::select(SampleID), by = c("sampleid_milk" = "SampleID")) %>%
  left_join(sequence_milk_2, by = c("sampleid_milk" = "SampleID")) %>% 
  mutate(date_milk_collection = as.Date(date_milk_collection, format = "%d-%b-%y")) %>% 
  mutate(pid = as.character(pid)) %>% 
  left_join(metadata %>% select(shared_sampleid, group, pid, ethnicity),
            by = c("sampleid_milk" = "shared_sampleid", "pid", "group")) %>%  
  distinct(sampleid_milk, .keep_all = T) %>% 
  group_by(pid) %>%
  fill(ethnicity, .direction = "downup") %>%
  ungroup()


# Discard first blanks and pools used for conditioning and blanks post-run
data_filtered_2 <- data_2 %>% 
  dplyr::filter(!(SampleID %in% c("Blank_0", "sixmix_0", "pool_qc_MPRINT_HMO_0", "Blank_1", "Blank_2",
                                  "pool_qc_MPRINT_HMO_1", "pool_qc_MPRINT_HMO_2", "pool_qc_MPRINT_HMO_3", "Blank_10",
                                  "Blank_11", "Blank_12", "Blank_13", "Blank_14", "Blank_15", "Blank_16", "Blank_17",
                                  "Blank_18", "Blank_19")))

# Investigate total peak area
data_TIC <- data.frame(TIC = rowSums(data_filtered_2 %>% column_to_rownames("SampleID"))) %>% 
  rownames_to_column("SampleID") %>% left_join(sequence_milk_2, by = "SampleID") 

data_TIC %>% ggscatter("Order_Milk", "TIC", add = "reg.line", label = "SampleID") +
  stat_cor()
# some samples have high TIC; 23HM7610-M2, 23HM6919-M2, 22HM6744-M3, 23HM7580-M2, 23HM6911-M2, 24HM8207-M2
# some samples with very low TIC


# Look at samples only
data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", SampleID))) %>%
  ggscatter("Order_Milk", "TIC", add = "reg.line") +
  stat_cor() # possibly 5-7 outliers with very high TIC and some samples with very low TIC


# Check Blank, QCpool and QCmix
data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", SampleID)) %>% 
  ggscatter("Order_Milk", "TIC", add = "reg.line") +
  stat_cor() + ylim(0, 2.5e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "sixmix", SampleID)) %>% 
  ggscatter("Order_Milk", "TIC", add = "reg.line") +
  stat_cor() + ylim(0, 2.5e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", SampleID)) %>% 
  ggscatter("Order_Milk", "TIC", add = "reg.line") +
  stat_cor() + ylim(0, 2.5e9)


# Check sample type
sample_tic <- data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", SampleID))) %>% summarise(mean(TIC))
pool_tic <- data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", SampleID)) %>% summarise(mean(TIC))
blank_tic <- data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", SampleID)) %>% summarise(mean(TIC))

# Ratios
ratio_tic_pb <- pool_tic/sample_tic 
ratio_tic_sb <- sample_tic/blank_tic


# Check internal standard and remove sample where there was a shift
fbmn_IS <- annotations_comb %>% dplyr::filter(str_detect(Compound_Name, regex("sulfadime", ignore_case = TRUE))) %>% 
  distinct(X.Scan., .keep_all = TRUE) %>% dplyr::filter(Organism != "BILELIB19")

# Extract IS feature from the table
table_IS <- data_filtered_2 %>% column_to_rownames("SampleID") %>% t() %>% as.data.frame() %>% rownames_to_column("ID") %>% 
  dplyr::filter(ID %in% fbmn_IS$X.Scan.) %>% column_to_rownames("ID") %>% t() %>% as.data.frame() %>% 
  rownames_to_column("filename") %>% dplyr::filter(!(str_detect(filename, pattern = "Blank|sixmix|pool_qc"))) %>%
  left_join(metadata_metabolomics_milk, by = c("filename" = "sampleid_milk")) %>%
  dplyr::select(filename, `51041`, Order_Milk) 

colnames(table_IS)[2] <- "sulfadimethoxine"

table_IS %>% ggscatter(x = "Order_Milk", y = "sulfadimethoxine", add = c("reg.line")) +
  stat_cor() + ylim(0, 2.2e7)

# Some samples have very low IS
IS_low_peakarea <- table_IS %>% dplyr::filter(sulfadimethoxine < 1.2e+03)

table_IS %>% ggbarplot(x = "Order_Milk", y = "sulfadimethoxine", xlab = "Order", 
                       ylab = "Peak Area sulfadimethoxine", title = "Internal Standard Acquisition") +
  geom_hline(yintercept = mean(table_IS$sulfadimethoxine, na.rm = TRUE), linetype = "dashed", color = "blue")

cv_is <- sd(table_IS$sulfadimethoxine)/mean(table_IS$sulfadimethoxine)
# CV is 44%

table_IS_filter <- table_IS %>% 
  dplyr::filter(!filename %in% IS_low_peakarea$filename)

table_IS_filter %>% ggbarplot(x = "Order_Milk", y = "sulfadimethoxine", xlab = "Order", 
                       ylab = "Peak Area sulfadimethoxine", title = "Internal Standard Acquisition") +
  geom_hline(yintercept = mean(table_IS$sulfadimethoxine, na.rm = TRUE), linetype = "dashed", color = "blue")

cv_is <- sd(table_IS_filter$sulfadimethoxine)/mean(table_IS_filter$sulfadimethoxine)
# if removing samples with low sulfadimethoxine peak area (n = 34) CV is 23% - acceptable

# Remove the samples with low TIC
data_final <- data_filtered_2 %>% 
  dplyr::filter(!SampleID %in% IS_low_peakarea$filename)

# Check features per sample type
data_blank <- data_final %>% dplyr::filter(str_detect(pattern = "Blank", SampleID))
data_pool <- data_final %>% dplyr::filter(str_detect(pattern = "pool_qc", SampleID))
data_sixmix <- data_final %>% dplyr::filter(str_detect(pattern = "sixmix", SampleID))

# Blanks
blanks_feature_info <- data.frame(Feature = colnames(data_blank)[-1],
                                  Mean_blank = data_blank %>% column_to_rownames("SampleID") %>% colMeans(), 
                                  SD_blank =  data_blank %>% column_to_rownames("SampleID") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_blank = SD_blank/Mean_blank) %>% left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature_milk) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_blank, SD_blank, CV_blank) %>% 
  dplyr::filter(Mean_blank > 0) %>% arrange(desc(Mean_blank))


# QCpool
pools_feature_info <- data.frame(Feature = colnames(data_pool)[-1],
                                 Mean_pool = data_pool %>% column_to_rownames("SampleID") %>% colMeans(), 
                                 SD_pool =  data_pool %>% column_to_rownames("SampleID") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_pool = SD_pool/Mean_pool) %>% left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature_milk) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_pool, SD_pool, CV_pool) %>% 
  dplyr::filter(Mean_pool > 0) %>% arrange(desc(Mean_pool))

# QCmix
sixmix_feature_info <- data.frame(Feature = colnames(data_sixmix)[-1],
                                  Mean_sixmix = data_sixmix %>% column_to_rownames("SampleID") %>% colMeans(), 
                                  SD_sixmix = data_sixmix %>% column_to_rownames("SampleID") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_sixmix = SD_sixmix/Mean_sixmix) %>% left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature_milk) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_sixmix, SD_sixmix, CV_sixmix) %>% 
  dplyr::filter(Mean_sixmix > 0) %>% arrange(desc(Mean_sixmix))
# CVs of the six standards are OK


# Features to be removed Pools/Blank < 5
feature_to_remove <- blanks_feature_info %>% left_join(pools_feature_info) %>%
  dplyr::filter(Mean_blank > 0) %>% 
  dplyr::mutate(Pool_Blank = Mean_pool/Mean_blank) %>% 
  dplyr::filter(Pool_Blank < 5 | is.na(Pool_Blank))

# Data with blank removal
data_clean <- data_final %>% dplyr::select(-c(feature_to_remove$Feature)) %>%
  column_to_rownames("SampleID") %>%
  select_if(~sum(.) != 0) %>% rownames_to_column("SampleID")

# Features to be removed Pool/QCmix < 5
feature_to_remove_mix <- sixmix_feature_info %>% left_join(pools_feature_info) %>% 
  dplyr::filter(Mean_sixmix > 0) %>% 
  dplyr::mutate(Pool_Mix = Mean_pool/Mean_sixmix) %>% 
  dplyr::filter(Pool_Mix < 5 | is.na(Pool_Mix)) %>% 
  dplyr::filter(!(Feature %in% feature_to_remove$Feature))

# Data with blank removal
data_clean2 <- data_clean %>% dplyr::select(-c(feature_to_remove_mix$Feature)) 

# PCA raw data
PCA_raw <- mixOmics::pca(data_clean2 %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))) %>%
                           column_to_rownames("SampleID"), ncomp = 2, center = TRUE, scale = TRUE)
PCA_raw_scores <- data.frame(PCA_raw$variates$X) %>% rownames_to_column("SampleID") %>% 
  left_join(metadata_metabolomics_milk, by = c ("SampleID" = "sampleid_milk"))

i <- "group"

PCA_raw_plot <- PCA_raw_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Milk Metabolome", i, sep = " "),
            xlab = paste("PC1 (", round(PCA_raw$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_raw$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_raw_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()


### Remove the outliers in the raw PCA, these are the ones with high TIC
data_clean3 <- data_clean2 %>% 
  filter(!SampleID %in% c(
    "22HM6539-M4", "22HM6557-M2", "24HM8207-M2", "23HM7580-M2",
    "23HM6911-M2", "23HM7610-M2", "22HM6744-M3", "23HM6919-M2"))

# RCLR transformation
data_final_clr <- decostand(data_clean3 %>% column_to_rownames("SampleID"), method = "rclr")

# PCA
PCA_whole <- mixOmics::pca(data_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                           ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores <- data.frame(PCA_whole$variates$X) %>% 
  rownames_to_column("SampleID") %>% 
  left_join(metadata_metabolomics_milk, by = c ("SampleID" = "sampleid_milk"))

i <- "group"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Milk"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()


############################
### Final data after QC ###
##########################

# Keep sample only
data_sample_milk <- data_clean3 %>% 
  dplyr::filter(!(str_detect(pattern = "six|Blank|pool_qc", SampleID)))

# CLR transformation
data_final_clr_milk <- decostand(data_sample_milk %>% column_to_rownames("SampleID"), method = "rclr")

# PCA
PCA_whole <- mixOmics::pca(data_final_clr_milk %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                           ncomp = 2, center = TRUE, scale = TRUE)

PCA_whole_scores <- data.frame(PCA_whole$variates$X) %>% rownames_to_column("SampleID") %>% 
  left_join(metadata_metabolomics_milk, by = c ("SampleID" = "sampleid_milk"))

i <- "group"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Milk Metabolome"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  #scale_color_manual(values = c("ABX Exposed" = "#5b9871", "BF, No ABX" = "#601831")) + 
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6)) + coord_fixed() 

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_milk, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores$group)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group, PCA_whole_scores, na.action = na.omit, by = "terms")

i <- "date_milk_collection"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Milk Metabolome"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6)) + coord_fixed() + 
  scale_color_viridis_c(
    option = "viridis", 
    labels = function(x) format(as.Date(x, origin = "1970-01-01"), "%Y-%m"),
    breaks = as.numeric(as.Date(c("2022-06-01", "2023-01-01", "2023-06-01", "2024-01-01", "2024-06-01"))))

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_milk, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores$date_milk_collection)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + date_milk_collection, PCA_whole_scores, na.action = na.omit, by = "terms")





###########################################################################
### Create a clean data file without the features that are antibiotics ###
#########################################################################

annotated_abx <- annotations_comb %>%
  filter(str_detect(Compound_Name, "Amoxicillin|lindamycin|trimethoprim|Cefalexin|zithromycin|nitrofurantoin|Doxycycline|ampicillin|mycin|AmoxacillinNa")) %>% 
  select(X.Scan., Compound_Name, LibraryName, MQScore) 

data_sample_final <- data_sample_milk %>% 
  dplyr::select(-any_of(c(annotated_abx$X.Scan.)))

# CLR transformation
data_sample_final_clr <- decostand(data_sample_final %>% column_to_rownames("SampleID"), method = "rclr")

# PCA
PCA_whole_mom <- mixOmics::pca(data_sample_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                      ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom <- data.frame(PCA_whole_mom$variates$X) %>% rownames_to_column("SampleID") %>% 
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk"))

i <- "group"

PCA_plot <- PCA_whole_scores_mom %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Milk Metabolome Maternal"),
            xlab = paste("PC1 (", round(PCA_whole_mom$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_mom$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_mom %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#AE2012", "BF, No ABX" = "#FFB833", "Baseline" = "#FB590E")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") + coord_fixed() 

#ggsave(filename = "PCA_plot_milk.svg", plot = PCA_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_sample_final_clr, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_mom$group)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + date_milk_collection + maternal_age + bmi +
                       ethnicity + household_income + pid, PCA_whole_scores_mom, na.action = na.omit, by = "terms")
#write.csv(permanova, file = "milk/permanova_results_milk.csv", row.names = TRUE)



#########################
### ABX vs Baseline ###
#######################

data_sample_mom_base_abx <- data_sample_final %>% 
  left_join(metadata_metabolomics_milk %>% select(sampleid_milk, group), by = c("SampleID" = "sampleid_milk")) %>% 
  dplyr::filter(!group == "BF, No ABX") %>% 
  select(-group)

# CLR transformation
data_sample_mom_base_abx_clr <- decostand(data_sample_mom_base_abx %>% column_to_rownames("SampleID"), method = "rclr")

PCA_whole_mom_base_abx <- mixOmics::pca(data_sample_mom_base_abx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                        ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom_base_abx <- data.frame(PCA_whole_mom_base_abx$variates$X) %>% rownames_to_column("SampleID") %>% 
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk"))

i <- "group"

PCA_plot <- PCA_whole_scores_mom_base_abx %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Milk ABX vs Baseline"),
            xlab = paste("PC1 (", round(PCA_whole_mom_base_abx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_mom_base_abx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_mom_base_abx %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  #scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 

# PLS-DA
PLSDA_mom_base_abx <- mixOmics::plsda(data_sample_mom_base_abx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                      PCA_whole_scores_mom_base_abx$group, ncomp = 2, scale = TRUE)

PLSDA_mom_base_abx_scores <- data.frame(PLSDA_mom_base_abx$variates$X) %>% 
  rownames_to_column("SampleID") %>% left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk")) 

PLSDA_mom_base_abx_plot <- PLSDA_mom_base_abx_scores %>%
  ggscatter(x = "comp1", y = "comp2", color = "group", alpha = 0.5, title = "PLSDA - ABX vs Baseline",
            xlab = paste("Component 1 (", round(PLSDA_mom_base_abx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_mom_base_abx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Group", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_mom_base_abx_scores %>% group_by(group) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = group), size = 3, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#AE2012", "Baseline" = "#FB590E")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

Loadings_group <- plotLoadings(PLSDA_mom_base_abx, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)
#ggsave(filename = "feces/figures/PLSDA_interv_plot_mom.svg", plot = PLSDA_interv_plot_mom, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

#perf_plsda_group <- perf(PLSDA_mom_base_abx, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.41

# Extract VIPs
VIPs_mom_base_abx <- as.data.frame(mixOmics::vip(PLSDA_mom_base_abx))
VIPs_mom_base_abx_filter <- dplyr::filter(VIPs_mom_base_abx, VIPs_mom_base_abx$comp1 > 1)
VIPs_mom_base_abx_filter$ID <- rownames(VIPs_mom_base_abx_filter)
VIPs_mom_base_abx_filter_select <- VIPs_mom_base_abx_filter %>% dplyr::select(ID, comp1)
VIPs_mom_base_abx_Load <- VIPs_mom_base_abx_filter_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1))


############################
### Mother ABX vs No ABX ###
############################
data_sample_mom_abx_noabx <- data_sample_final %>% 
  left_join(metadata_metabolomics_milk %>% select(sampleid_milk, group), by = c("SampleID" = "sampleid_milk")) %>%
  dplyr::filter(!group == "Baseline") %>% 
  select(-group)

# CLR transformation
data_sample_mom_abx_noabx_clr <- decostand(data_sample_mom_abx_noabx %>% column_to_rownames("SampleID"), method = "rclr")

# PCA
PCA_whole_mom_abx_noabx <- mixOmics::pca(data_sample_mom_abx_noabx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                         ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom_abx_noabx <- data.frame(PCA_whole_mom_abx_noabx$variates$X) %>% rownames_to_column("SampleID") %>% 
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk"))

i <- "group"

PCA_plot <- PCA_whole_scores_mom_abx_noabx %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Milk ABX vs No ABX"),
            xlab = paste("PC1 (", round(PCA_whole_mom_abx_noabx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_mom_abx_noabx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_mom_abx_noabx %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  #scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 


# PLS-DA
PLSDA_mom_abx_noabx <- mixOmics::plsda(data_sample_mom_abx_noabx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                       PCA_whole_scores_mom_abx_noabx$group, ncomp = 2, scale = TRUE)

PLSDA_mom_abx_noabx_scores <- data.frame(PLSDA_mom_abx_noabx$variates$X) %>% 
  rownames_to_column("SampleID") %>% left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk")) 

PLSDA_mom_abx_noabx_plot <- PLSDA_mom_abx_noabx_scores %>%
  ggscatter(x = "comp1", y = "comp2", color = "group", alpha = 0.5, title = "PLSDA - ABX vs No ABX",
            xlab = paste("Component 1 (", round(PLSDA_mom_abx_noabx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_mom_abx_noabx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Group", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_mom_abx_noabx_scores %>% group_by(group) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = group), size = 3, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#AE2012", "BF, No ABX" = "#FFB833")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

Loadings_group <- plotLoadings(PLSDA_mom_abx_noabx, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#ggsave(filename = "feces/figures/PLSDA_interv_plot_mom.svg", plot = PLSDA_interv_plot_mom, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

#perf_plsda_group <- perf(PLSDA_mom_abx_noabx, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.48

# Extract VIPs
VIPs_mom_abx_noabx <- as.data.frame(mixOmics::vip(PLSDA_mom_abx_noabx))
VIPs_mom_abx_noabx_filter <- dplyr::filter(VIPs_mom_abx_noabx, VIPs_mom_abx_noabx$comp1 > 1)
VIPs_mom_abx_noabx_filter$ID <- rownames(VIPs_mom_abx_noabx_filter)
VIPs_mom_abx_noabx_select <- VIPs_mom_abx_noabx_filter %>% dplyr::select(ID, comp1)
VIPs_mom_abx_noabx_Load <- VIPs_mom_abx_noabx_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1))

VIPs_combined_mom <- VIPs_mom_base_abx_Load %>%
  full_join(VIPs_mom_abx_noabx_Load, by = "ID") %>%
  dplyr::mutate(Concordance = case_when(GroupContrib.x == "ABX Exposed" & GroupContrib.y == "ABX Exposed" ~ "Yes_ABX_up",
                                        GroupContrib.x == "Baseline" & GroupContrib.y == "BF, No ABX" ~ "Yes_ABX_down",
                                        TRUE ~ "No")) %>%
  dplyr::mutate(VIP_mean = rowMeans(data.frame(comp1.x, comp1.y), na.rm = TRUE)) %>%
  dplyr::filter(str_detect(pattern = "Yes", Concordance)) %>% arrange(desc(VIP_mean)) %>%
  dplyr::select(1,3,4,5,7,16,17) #%>% 
  #dplyr::filter(Concordance =="Yes_ABX_up")
#write_csv(x = VIPs_combined_mom, file = "milk/vip/VIPs_combined_mom.csv")

VIPs_combined_mom_annotated <- VIPs_combined_mom %>% 
  dplyr::filter(!is.na(Compound_Name.x))

### Look at ratio of top 100 discriminant features
VIPs_group_interv_Load_mom_abx <- VIPs_combined_mom %>% dplyr::filter(Concordance == "Yes_ABX_up") %>% head(100)
VIPs_group_interv_Load_mom_noabx <- VIPs_combined_mom %>% dplyr::filter(Concordance == "Yes_ABX_down") %>% head(100)

data_mom_ratio_abx <- data_sample_final %>%
  dplyr::select("SampleID", VIPs_group_interv_Load_mom_abx$ID, VIPs_group_interv_Load_mom_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_group_interv_Load_mom_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_group_interv_Load_mom_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk")) 

# Plot ratio
plot_data_mom_ratio_abx <- data_mom_ratio_abx %>% 
  mutate(group = factor(
      group, levels = c("Baseline", "BF, No ABX", "ABX Exposed"))) %>% 
  ggboxplot(x = "group", y = "Ratio", add = "jitter", 
            add.params = list(color = "group", alpha = 0.6), color = "group", 
            xlab = "Group",
            title = "Ratio - Combined VIP") +
  stat_compare_means() +
  scale_color_manual(values = c("ABX Exposed" = "#AE2012", "BF, No ABX" = "#FFB833", "Baseline" = "#FB590E")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 7),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "vips_ratio_milk.svg", plot = plot_data_mom_ratio_abx, device = "svg", width = 1.8, height = 2.2, dpi = "retina")

model_lmm_mother_milk <- data_mom_ratio_abx %>% 
  lmer(formula = Ratio ~ group + date_milk_collection + maternal_age + bmi + ethnicity + household_income + (1|pid))
summary(model_lmm_mother_milk)

emms_lmm_mother_milk <- emmeans::emmeans(model_lmm_mother_milk, ~ group)
contrast_lmm_mother_milk <- pairs(emms_lmm_mother_milk, adjust = "tukey")
contrast_mother_milk <- as.data.frame(contrast_lmm_mother_milk)
print(contrast_mother_milk[contrast_mother_milk$contrast == "ABX Exposed - Baseline", "p.value"])
print(contrast_mother_milk[contrast_mother_milk$contrast == "ABX Exposed - BF, No ABX", "p.value"])
print(contrast_mother_milk[contrast_mother_milk$contrast == "Baseline - BF, No ABX", "p.value"])



# Boxplot features of interest: isovalerylcarnitine (16927), CAR-C5:0;O (5096), and CAR-C5:1 (15190)
feat_interest <- c("5096", "15190", "16927")
feat_interest_long <- data_sample_final %>%
  select(SampleID, all_of(feat_interest)) %>%
  pivot_longer(
    cols = all_of(feat_interest),
    names_to = "Feature",
    values_to = "Value"
  ) %>%
  mutate(log_value = log(Value + 1)) %>%
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk")) %>% 
  mutate(group = factor(group, levels = c("Baseline", "BF, No ABX", "ABX Exposed")))

feat_interest_plot <- ggplot(feat_interest_long, aes(x = group, y = log_value, color = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 1) +
  facet_wrap(~ Feature, scales = "free_y") +
  scale_color_manual(values = c("ABX Exposed" = "#AE2012", "BF, No ABX" = "#FFB833", "Baseline" = "#FB590E")) +
  theme_classic() +
  scale_y_continuous(limits = c(5, 18)) +
  stat_compare_means() +
  labs(
    x = NULL,
    y = "ln(Peak area)",
    title = "Selected features at baseline") +
  theme(plot.title  = element_text(size = 8), axis.title  = element_text(size = 8), axis.text   = element_text(size = 6),
        legend.position = "none")

#ggsave(plot = feat_interest_plot, filename = "milk/figures/feat_interest_plot_carnitines.svg", device = "svg", dpi = "retina", height = 2.5, width = 4.5)

feat_16927 <- data_sample_final %>%
  dplyr::select(SampleID, feat = `16927`) %>%
  mutate(feat_log = log(feat+1)) %>% 
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk"))

model_lmm_mother_milk_16927 <- feat_16927 %>% 
  lmer(formula = feat_log ~ group + date_milk_collection + maternal_age + bmi + ethnicity + household_income + (1|pid))
summary(model_lmm_mother_milk_16927)

emms_lmm_mother_milk_16927 <- emmeans::emmeans(model_lmm_mother_milk_16927, ~ group)
contrast_lmm_mother_milk_16927 <- pairs(emms_lmm_mother_milk_16927, adjust = "tukey")
contrast_mother_milk_16927 <- as.data.frame(contrast_lmm_mother_milk_16927)


feat_15190 <- data_sample_final %>%
  dplyr::select(SampleID, feat = `15190`) %>%
  mutate(feat_log = log(feat+1)) %>% 
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk")) 

model_lmm_mother_milk_15190 <- feat_15190 %>% 
  lmer(formula = feat_log ~ group + date_milk_collection + maternal_age + bmi + ethnicity + household_income + (1|pid))
summary(model_lmm_mother_milk_15190)

emms_lmm_mother_milk_15190 <- emmeans::emmeans(model_lmm_mother_milk_15190, ~ group)
contrast_lmm_mother_milk_15190 <- pairs(emms_lmm_mother_milk_15190, adjust = "tukey")
contrast_mother_milk_15190 <- as.data.frame(contrast_lmm_mother_milk_15190)


feat_5096 <- data_sample_final %>%
  dplyr::select(SampleID, feat = `5096`) %>%
  mutate(feat_log = log(feat+1)) %>% 
  left_join(metadata_metabolomics_milk, by = c("SampleID" = "sampleid_milk"))

model_lmm_mother_milk_5096 <- feat_5096 %>% 
  lmer(formula = feat_log ~ group + date_milk_collection + maternal_age + bmi + ethnicity + household_income + (1|pid))
summary(model_lmm_mother_milk_5096)

emms_lmm_mother_milk_5096 <- emmeans::emmeans(model_lmm_mother_milk_5096, ~ group)
contrast_lmm_mother_milk_5096 <- pairs(emms_lmm_mother_milk_5096, adjust = "tukey")
contrast_mother_milk_5096 <- as.data.frame(contrast_lmm_mother_milk_5096)



################################################
### Create mgf for microbemasst and SIRIUS ###
################################################


# Import full mgf and filter it
#dda <- Spectra("milk/mzmine/gnps.mgf", source = MsBackendMgf())
#dda_ids <- data.frame(ID = dda@backend@spectraData@listData$FEATURE_ID) %>%
#  dplyr::mutate(Interest = ID %in% VIPs_combined_mom$ID)
#dda_filtered <- dda[dda_ids$Interest]
#export(dda_filtered, MsBackendMgf(), file = "milk/sirius/VIPs_combined_mom.mgf", exportTitle = FALSE)



######################################################
# READ ALL RESULTS (.tsv) OBTAINED WITH microbeMASST #
######################################################
# Output of microbeMASST is too big for GitHub
customized_read_tsv <- function(file){
  read_tsv(file, col_types = cols(.default = "c")) %>%
    mutate(fileName = file)}

microbemasst_output <- list.files(path = "milk/microbemasst/Output", full.names = TRUE, pattern = "counts_microbe.tsv") %>% 
  lapply(customized_read_tsv) %>% 
  reduce(bind_rows) %>% 
  dplyr::select(fileName, Taxaname_file,	Taxaname_alternative,	Taxa_NCBI) 

distinct_MM <- microbemasst_output %>% 
  distinct(fileName, .keep_all = T) %>%
  mutate(feature = str_extract(fileName, "(?<=feature__)[0-9]+")) %>% 
  mutate(MM_match = "Yes") %>% 
  select(feature, MM_match)

distinct_MM <- read_csv("data/distinct_MM.csv") # .csv table that can be read to move on with the script

VIPs_combined_mom_MM <- VIPs_combined_mom %>% 
  left_join(distinct_MM %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match))

plot_MM <- VIPs_combined_mom_MM %>%
  count(MM_match) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = "All", y = prop, fill = MM_match)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#088743", "No"  = "#cccccb")) +
  labs(title = "Milk microbeMASST match", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "milk/figures/plot_MM.svg", plot = plot_MM, device = "svg", width = 1.2, height = 2.2, dpi = "retina")


###############
### SIRIUS ###
#############

canopus_combined_mom <- read.delim("data/canopus_formula_summary.tsv")
canopus_combined_mom$mappingFeatureId <- as.character(canopus_combined_mom$mappingFeatureId)

VIPs_combined_mom_complete <- VIPs_combined_mom %>% 
  dplyr::select(ID, VIP_mean, Concordance, everything()) %>% 
  select(-GroupContrib.x) %>% 
  left_join(distinct_MM %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match)) %>% 
  left_join(canopus_combined_mom, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, VIP_mean, Concordance, mz.x, RT.x, Compound_Name.x, MM_match, molecularFormula, NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, NPC.class, NPC.class.Probability)

#write_csv(x = VIPs_combined_mom_complete, file = "VIPs_combined_mom_complete.csv")


