# set wd
setwd("")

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
library(broom.mixed)
library(ggrepel)
library(effsize)
library(emmeans)
library(UpSetR)
library(ComplexUpset)


###########################################################################################
# Function for PEG removal
plotAnnotatedStatic <- function(annotated, legend_setting = "bottom"){
  annotated <- mutate(annotated,
                      homologue_id = if_else(is.na(homologue_id), 0L, homologue_id),
                      homologue_id = as.factor(homologue_id))
  colourCount = length(unique(annotated$homologue_id))
  getPalette = colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))
  ncolor = length(unique(annotated$homologue_id))
  annotated <- arrange(annotated, desc(homologue_id))
  g <- ggplot(annotated, aes(group = homologue_id)) +
    geom_point(aes(x = rt, y = mz, color = homologue_id, size = homologue_id,
                   shape = homologue_id, alpha = homologue_id)) +
    geom_line(data = filter(annotated, homologue_id != 0),
              aes(x = rt, y = mz, group = homologue_id), alpha = 0.4, size = 0.1) +
    ggtitle("Annotated Peak Table") +
    scale_colour_manual(values = c("black", getPalette(colourCount-1))) +
    scale_alpha_manual(values =  c(0.2, rep(0.85, times = ncolor))) +
    scale_size_manual(values = c(0.1, rep(1.5, times = ncolor))) +
    scale_shape_manual(values = c(1, rep(19, times = ncolor))) +
    xlab("Retention Time (s)") +
    ylab("Mass to Charge Ratio") +
    theme(legend.position=legend_setting, text = element_text(family="mono"))
  return(g)
}
###########################################################################################

##### FECES #####

# Read in data 
feature_table <- read_csv("data/gnps_quant.csv")
colnames(feature_table)[3] <- "RT"
sequence_feces <- read_csv("data/sequence_feces.csv") %>%
  mutate(Plate = str_extract(filename, "P[1-8]"))

platemap <- read_csv("data/feces_platemap_id.csv") %>% 
  mutate(filename = as.character(filename)) %>% 
  mutate(SampleID = if_else(str_starts(SampleID, "21"), str_replace(SampleID, "^21", "22"), SampleID)) %>% 
  mutate(SampleID = if_else(str_detect(SampleID, "23STL6704"), str_replace(SampleID, "23STL6704", "22STL6704"), SampleID)) %>%
  mutate(SampleID = if_else(str_detect(SampleID, "23STL6705"), str_replace(SampleID, "23STL6705", "22STL6705"), SampleID)) %>%
  mutate(SampleID = if_else(str_detect(SampleID, "23STL6706"), str_replace(SampleID, "23STL6706", "22STL6706"), SampleID)) %>%
  mutate(SampleID = if_else(str_detect(SampleID, "23STL6710"), str_replace(SampleID, "23STL6710", "22STL6710"), SampleID)) %>%
  mutate(SampleID = if_else(str_detect(SampleID, "23STL6712"), str_replace(SampleID, "23STL6712", "22STL6712"), SampleID)) %>%
  mutate(SampleID = if_else(str_detect(SampleID, "23SKN6915"), str_replace(SampleID, "23SKN6915", "23STL6915"), SampleID)) %>%
  mutate(SampleID = if_else(str_detect(SampleID, "23STL7891"), str_replace(SampleID, "23STL7891", "24STL7891"), SampleID))  

annotations <- read.delim("data/feces_annotations.tsv")
annotations$X.Scan. <- as.character(annotations$X.Scan.)

annotations_carnitines <- read.delim("data/feces_annotations_carnitine_library.tsv")
annotations_carnitines$X.Scan. <- as.character(annotations_carnitines$X.Scan.)

annotations_synthesis_filtered <- read.delim("data/feces_annotations_synthesis_filtered.tsv")
annotations_synthesis_filtered$X.Scan. <- as.character(annotations_synthesis_filtered$X.Scan.)

annotations_drugs <- read.delim("data/feces_annotations_drug_library.tsv")
annotations_drugs$X.Scan. <- as.character(annotations_drugs$X.Scan.)

annotations_comb <- bind_rows(annotations, annotations_drugs, annotations_carnitines,
                              annotations_synthesis_filtered) %>% distinct(X.Scan., .keep_all = TRUE)

info_feature <- feature_table %>% dplyr::select(1:3,7)
colnames(info_feature) <- c("Feature", "mz", "RT", "Corr_ID")
info_feature$Feature <- as.character(info_feature$Feature)

info_feature_complete <- info_feature %>% 
  left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  dplyr::select(1:4,18,24) %>% 
  dplyr::filter(RT >= 0.20 & RT <= 9)


##### MASS QL VALIDATION #####

BA_Nacyl_query <- read.delim("data/massql_feces_BA_2percent_Nacyl.tsv")
names(BA_Nacyl_query)[names(BA_Nacyl_query) == "X.Scan."] <- "Feature"
BA_Nacyl_query_filter <- BA_Nacyl_query %>% 
  dplyr::filter(str_detect(pattern = "Did not pass", query_validation)) %>% 
  dplyr::filter(str_detect(LibraryName,
                           "GNPS-BILE-ACID-MODIFICATIONS|GNPS-N-ACYL-LIPIDS-MASSQL|GNPS-MASSQL-BILE-ACID-ISOMER.mgf"))

carnitine_query <- read.delim("data/massql_feces_carnitine.tsv")
names(carnitine_query)[names(carnitine_query) == "X.Scan."] <- "Feature"
carnitine_query_filter <- carnitine_query %>% 
  dplyr::filter(str_detect(pattern = "Did not pass", query_validation)) %>% 
  dplyr::filter(str_detect(pattern = "Carnitines_library_2025_testing_V2_MassQL_only.mgf", LibraryName))

info_feature_complete_filter <- info_feature_complete %>%
  mutate(Compound_Name = if_else(
    Feature %in% BA_Nacyl_query_filter$Feature | Feature %in% carnitine_query_filter$Feature,
    NA_character_, Compound_Name)) 


# Data table
data <- feature_table %>% 
  dplyr::filter(!(RT < 0.2 | RT > 9)) %>%
  column_to_rownames("row ID") %>% dplyr::select(contains("Peak")) %>% 
  t() %>% as.data.frame() %>% rownames_to_column("filename")

data$filename <- gsub(".mzML Peak area", "", data$filename)

data_2 <- data %>% 
  mutate(filename = sub("^.*?_([0-9]{9,})$", "\\1", filename)) %>% 
  dplyr::left_join(platemap, by = "filename") %>% 
  dplyr::filter(!filename %in% c ("20241008170500", "20241008175229"))

sequence_feces_2 <- sequence_feces %>% mutate(filename = sub("^.*?_([0-9]{9,})$", "\\1", filename)) %>% 
  dplyr::filter(!filename %in% c ("20241008170500", "20241008175229")) %>% 
  mutate(filename = as.character(filename))

blanks <- data_2 %>% 
  select(filename, SampleID) %>%
  dplyr::filter(is.na(SampleID)) %>% 
  dplyr::filter(!str_detect(filename, "pool|Blank|mix"))

metadata <- read_csv("data/metadata.csv") %>%
  dplyr::mutate(pid = as.character(pid)) %>%
  dplyr::mutate(pid_split = case_when(pid == 1 & timeframe == 3 ~ "1_2",
                                      pid == 23 & timeframe == 4 ~ "23_2",
                                      pid == 47 & timeframe == 3 ~ "47_2",
                                      TRUE ~ pid)) %>% 
  relocate(pid_split, .after = pid) %>%
  dplyr::mutate(subject_id = paste(pid, source, sep = "_")) %>% 
  mutate(date_of_stool_collection = as.Date(date_of_stool_collection, format = "%d/%m/%y"))
metadata$filename <- sub("^[^_]*_[^_]*_", "", metadata$filename)


# Discard first blanks and pools used for conditioning and blanks post-run
data_final <- data_2 %>% 
  dplyr::filter(!(filename %in% c("Blank_0", "sixmix_0", "pool_qc_MPRINT_stool_0", "Blank_1", "Blank_2",
                                  "pool_qc_MPRINT_stool_1", "pool_qc_MPRINT_stool_2", "pool_qc_MPRINT_stool_3"))) %>%
  dplyr::filter(!filename %in% blanks$filename) %>% 
  select(-SampleID)

# Investigate total peak area
data_TIC <- data.frame(TIC = rowSums(data_final %>% column_to_rownames("filename"))) %>% 
  rownames_to_column("filename") %>% left_join(sequence_feces_2, by = "filename")  %>% 
  left_join(metadata)#%>% dplyr::filter(!TIC >= 7e8)

data_TIC %>% ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 2.5e10) 

# Look at samples only
data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", filename))) %>%
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(2e9, 7.5e9) # possibly 5-7 outliers with very high TIC
# potential outliers to be removed: "364365005", "364323790", "364342891", "364323779", "364301826", "364357887", 
#"364174341", "364365114", "364344895", "364354901", "364358063"

# Check Blank, QCpool and QCmix
data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", filename)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 2.5e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "sixmix", filename)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 2e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", filename)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 1.3e9)

# see an increase in TIC around sample 598
# let's fix this

pool_info <- data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", filename)) %>%
  arrange(Order)

pool_info1 <- pool_info %>% dplyr::filter(Order < 598) %>%
  summarise(mean(TIC))
pool_info2 <- pool_info %>% dplyr::filter(Order > 597) %>%
  summarise(mean(TIC))
ratio_pool <- pool_info1$`mean(TIC)`/pool_info2$`mean(TIC)`

mix_info <- data_TIC %>% dplyr::filter(str_detect(pattern = "sixmix", filename)) %>%
  arrange(Order)

mix_info1 <- mix_info %>% dplyr::filter(Order < 598) %>%
  summarise(mean(TIC))
mix_info2 <- mix_info %>% dplyr::filter(Order > 597) %>%
  summarise(mean(TIC))
ratio_mix <- mix_info1$`mean(TIC)`/mix_info2$`mean(TIC)`

# Ratio is similar ~0.8 --> to fix multiply by 0.8 samples after 597
data_fix1 <- data_final %>% left_join(sequence_feces_2 %>% dplyr::select("filename", "Order")) %>%
  dplyr::filter(Order < 598) %>% dplyr::select(-Order)
data_fix2 <- data_final %>% left_join(sequence_feces_2 %>% dplyr::select("filename", "Order")) %>%
  dplyr::filter(Order > 597) %>% dplyr::select(-Order) %>% column_to_rownames("filename") 
data_fix3 <- data_fix2*0.90

data_fix_final <- rbind(data_fix3 %>% rownames_to_column("filename"), data_fix1)

# Investigate total peak area
data_TIC <- data.frame(TIC = rowSums(data_fix_final %>% column_to_rownames("filename"))) %>% 
  rownames_to_column("filename") %>% left_join(sequence_feces_2, by = "filename")  %>% 
  left_join(metadata)#%>% dplyr::filter(!TIC >= 7e8)

data_TIC %>% ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 2.5e10) 

# Look at samples only
data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", filename))) %>%
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor()
# Samples with high TIC 23STL7781-M2 22STL6719-M1 22STL6705-M2 23STL7261-M2 24STL8346-M1 24STL8340-M1

# Check Blank, QCpool and QCmix
data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", filename)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 2.5e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "sixmix", filename)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 2e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", filename)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 1.3e9)

# Check sample type
sample_tic <- data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", filename))) %>% summarise(mean(TIC))
pool_tic <- data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", filename)) %>% summarise(mean(TIC))
blank_tic <- data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", filename)) %>% summarise(mean(TIC))

# Ratios
ratio_tic_pb <- pool_tic/sample_tic 
ratio_tic_sb <- sample_tic/blank_tic

# Check internal standard and remove sample where there was a shift
fbmn_IS <- annotations %>% dplyr::filter(str_detect(Compound_Name, regex("sulf", ignore_case = TRUE))) %>% 
  distinct(X.Scan., .keep_all = TRUE) %>% dplyr::filter(Organism != "BILELIB19")

# Extract IS feature from the table
table_IS <- data_fix_final %>% column_to_rownames("filename") %>% t() %>% as.data.frame() %>% rownames_to_column("ID") %>% 
  dplyr::filter(ID %in% fbmn_IS$X.Scan.) %>% column_to_rownames("ID") %>% t() %>% as.data.frame() %>% 
  rownames_to_column("filename") %>% dplyr::filter(!(str_detect(filename, pattern = "Blank|sixmix|pool_qc"))) %>%
  left_join(sequence_feces_2, by = "filename") %>% 
  dplyr::select(filename, `31092`, Order) # 33788

colnames(table_IS)[2] <- "sulfadimethoxine"

table_IS %>% ggscatter(x = "Order", y = "sulfadimethoxine", add = c("reg.line")) +
  stat_cor() + ylim(0, 8.0e6)

table_IS %>% ggbarplot(x = "Order", y = "sulfadimethoxine", xlab = "Order", 
                       ylab = "Peak Area sulfadimethoxine", title = "Internal Standard Acquisition") +
  geom_hline(yintercept = mean(table_IS$sulfadimethoxine, na.rm = TRUE), linetype = "dashed", color = "blue")

cv_is <- sd(table_IS$sulfadimethoxine)/mean(table_IS$sulfadimethoxine)
# CV is 13%

# Check features per sample type
data_blank <- data_fix_final %>% dplyr::filter(str_detect(pattern = "Blank", filename))
data_pool <- data_fix_final %>% dplyr::filter(str_detect(pattern = "pool_qc", filename))
data_sixmix <- data_fix_final %>% dplyr::filter(str_detect(pattern = "sixmix", filename))

# Blanks
blanks_feature_info <- data.frame(Feature = colnames(data_blank)[-1],
                                  Mean_blank = data_blank %>% column_to_rownames("filename") %>% colMeans(), 
                                  SD_blank =  data_blank %>% column_to_rownames("filename") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_blank = SD_blank/Mean_blank) %>% left_join(annotations, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_blank, SD_blank, CV_blank) %>% 
  dplyr::filter(Mean_blank > 0) %>% arrange(desc(Mean_blank))

# QCpool
pools_feature_info <- data.frame(Feature = colnames(data_pool)[-1],
                                 Mean_pool = data_pool %>% column_to_rownames("filename") %>% colMeans(), 
                                 SD_pool =  data_pool %>% column_to_rownames("filename") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_pool = SD_pool/Mean_pool) %>% left_join(annotations, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_pool, SD_pool, CV_pool) %>% 
  dplyr::filter(Mean_pool > 0) %>% arrange(desc(Mean_pool))

# QCmix
sixmix_feature_info <- data.frame(Feature = colnames(data_sixmix)[-1],
                                  Mean_sixmix = data_sixmix %>% column_to_rownames("filename") %>% colMeans(), 
                                  SD_sixmix = data_sixmix %>% column_to_rownames("filename") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_sixmix = SD_sixmix/Mean_sixmix) %>% left_join(annotations, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_sixmix, SD_sixmix, CV_sixmix) %>% 
  dplyr::filter(Mean_sixmix > 0) %>% arrange(desc(Mean_sixmix))
# CVs of the six standards are OK

# Features to be removed Pools/Blank < 5
feature_to_remove <- blanks_feature_info %>% left_join(pools_feature_info) %>%
  dplyr::filter(Mean_blank > 0) %>% 
  dplyr::mutate(Pool_Blank = Mean_pool/Mean_blank) %>% 
  dplyr::filter(Pool_Blank < 5 | is.na(Pool_Blank))

# Data with blank removal
data_clean <- data_fix_final %>% dplyr::select(-c(feature_to_remove$Feature)) %>%
  column_to_rownames("filename") %>%
  select_if(~sum(.) != 0) %>% rownames_to_column("filename")

# Features to be removed Pool/QCmix < 5
feature_to_remove_mix <- sixmix_feature_info %>% left_join(pools_feature_info) %>% 
  dplyr::filter(Mean_sixmix > 0) %>% 
  dplyr::mutate(Pool_Mix = Mean_pool/Mean_sixmix) %>% 
  dplyr::filter(Pool_Mix < 5 | is.na(Pool_Mix)) %>% 
  dplyr::filter(!(Feature %in% feature_to_remove$Feature))

data_clean2 <- data_clean %>% dplyr::select(-c(feature_to_remove_mix$Feature)) 

# PCA raw data
PCA_raw <- mixOmics::pca(data_clean2 %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))) %>%
                           column_to_rownames("filename"), ncomp = 2, center = TRUE, scale = TRUE)
PCA_raw_scores <- data.frame(PCA_raw$variates$X) %>% rownames_to_column("filename") %>% left_join(metadata)

i <- "group"

PCA_raw_plot <- PCA_raw_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Stool Metabolome", i, sep = " "),
            xlab = paste("PC1 (", round(PCA_raw$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_raw$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_raw_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()

# Clean data for PEGs
# Check feature
feature_check <- info_feature %>% dplyr::select(1:3) %>% 
  dplyr::filter(Feature %in% colnames(data_clean2)) %>% as_tibble()
colnames(feature_check) <- c("peak_id", "mz", "rt")
feature_check$mz <- as.double(feature_check$mz)
feature_check$rt <- as.double(feature_check$rt)

feature_pool <- data_clean2 %>% 
  dplyr::filter(filename == "pool_qc_MPRINT_stool_28") %>% 
  column_to_rownames("filename") %>%
  t() %>% as.data.frame() %>% rownames_to_column("peak_id")

feature_check_pool <- feature_check %>% left_join(feature_pool)

feature_check_pool$peak_id <- as.integer(feature_check_pool$peak_id)
colnames(feature_check_pool)[4] <- "intensity"


# Detect PEGs
peak_table_PEG <- detectHomologues(feature_check_pool, mz_steps = c(44.0262, 88.0524),
                                   rt_min = 0.1, rt_max = 100, ppm_tolerance = 10, 
                                   min_series_length = 5, search_mode = "targeted", 
                                   step_mode = "increment", verbose = TRUE)

plotAnnotatedStatic(peak_table_PEG)
sdb <- sdbCreate(peak_table_PEG, sample_origin = "data")

sdb1_info <- info_feature_complete_filter %>% dplyr::filter(Feature %in% sdb$sample_peak_id) %>% 
  dplyr::filter(is.na(Compound_Name))

corr_ids <- info_feature_complete_filter %>%
  semi_join(sdb1_info %>% select(Feature), by = "Feature") %>%
  filter(!is.na(Corr_ID)) %>%
  distinct(Corr_ID) %>%
  pull(Corr_ID)

expanded_by_corr <- info_feature_complete_filter %>%
  filter(Corr_ID %in% corr_ids) %>%
  mutate(in_sdb1 = Feature %in% sdb1_info$Feature,
         reason  = if_else(in_sdb1, "present_in_sdb1", "same_Corr_ID_as_sdb1_feature")) %>%
  arrange(Corr_ID, in_sdb1, Feature) %>% 
  dplyr::filter(RT < 9) %>%
  filter(is.na(Compound_Name) | str_detect(Compound_Name, "Succnic acid_1,3-propandrol"))


# Final cleaned table from polymers
data_clean3 <- data_clean2 %>%
  dplyr::select(-any_of(sdb1_info$Feature)) %>% 
  dplyr::select(-any_of(expanded_by_corr$Feature))


# Remove outliers with high TIC our outliers in the PCA
data_clean_filter <- data_clean3 %>% 
  dplyr::filter(!(filename %in% c("364344884", "364365154", "364323779"))) 

# Keep sample only
data_sample <- data_clean_filter %>% 
  dplyr::filter(!(str_detect(pattern = "six|Blank|pool_qc", filename)))

# Filter metadata 
metadata_metabolomics <- metadata %>% 
  dplyr::filter(!(filename %in% c("364344884", "364365154", "364323779")))

# PCA raw data sample only
PCA_raw <- mixOmics::pca(data_sample %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))) %>%
                           column_to_rownames("filename"), ncomp = 2, center = TRUE, scale = TRUE)
PCA_raw_scores <- data.frame(PCA_raw$variates$X) %>% rownames_to_column("filename") %>% left_join(metadata_metabolomics)

i <- "group"

PCA_raw_plot <- PCA_raw_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6, #label = "SampleID",
            title = paste("PCA - Fecal Metabolome (mom + infant)", i, sep = " "),
            xlab = paste("PC1 (", round(PCA_raw$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_raw$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_raw_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()


# RCLR transformation
data_final_clr <- decostand(data_sample %>% column_to_rownames("filename"), method = "rclr")

# PCA
PCA_whole <- mixOmics::pca(data_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                           ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores <- data.frame(PCA_whole$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics) 

i <- "date_of_stool_collection"

PCA_plot_collection_time_feces <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5, 
            title = "PCA - Feces (mom + infant)",
            xlab = paste0("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, 1), "%)"), 
            ylab = paste0("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, 1), "%)"),
            ggtheme = theme_classic()) +
  theme(plot.title = element_text(size = 8), 
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") + coord_fixed() +
  scale_color_viridis_c(
    option = "viridis",
    name   = "Collection date",
    labels = function(x) format(as.Date(x, origin = "1970-01-01"), "%Y-%m")
  )

#ggsave(filename = "PCA_plot_collection_time_feces.svg", plot = PCA_plot_collection_time_feces, device = "svg", width = 3.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores$date_of_stool_collection)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ date_of_stool_collection, PCA_whole_scores, na.action = na.omit, by = "terms")


# Clear separation based on sample collection time
# Find features that drive separation between the two clusters
m <- 0.70
b <- -2.90

PCA_whole_scores_2 <- PCA_whole_scores %>%
  mutate(Cluster = factor(ifelse(PC2 > m * PC1 + b, "Cluster1", "Cluster2"), levels = c("Cluster1", "Cluster2"))) %>% 
  select(filename, Cluster) 

metadata_metabolomics_2 <- metadata_metabolomics %>% 
  left_join(PCA_whole_scores_2) 

# CHECK THAT CLUSTERS WERE SPLIT AS WANTED
# RCLR transformation

PCA_whole_scores <- data.frame(PCA_whole$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics_2) 

i <- "Cluster"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Feces"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()

PLSDA_cluster <- mixOmics::plsda(data_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                 PCA_whole_scores$Cluster, ncomp = 2, scale = TRUE)
PLSDA_cluster_scores <- data.frame(PLSDA_cluster$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics_2)

PLSDA_cluster_plot <- PLSDA_cluster_scores %>%
  ggscatter(x = "comp1", y = "comp2", color = "Cluster", alpha = 0.5, title = "PLSDA - Cluster",
            xlab = paste("Component 1 (", round(PLSDA_cluster$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_cluster$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Cluster", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_cluster_scores %>% group_by(Cluster) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = Cluster), size = 3, shape = 8) +
  scale_color_manual(values = c("Cluster1" = "#414b89", "Cluster2" = "#e1e337")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

#ggsave(filename = "PLS-DA_plot_collection_time_feces.svg", plot = PLSDA_cluster_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


Loadings_group <- plotLoadings(PLSDA_cluster, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#perf_plsda_group <- perf(PLSDA_cluster, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.002

# Extract VIPs
VIPs_group_cluster <- as.data.frame(mixOmics::vip(PLSDA_cluster))
VIPs_group_cluster_filter <- dplyr::filter(VIPs_group_cluster, VIPs_group_cluster$comp1 > 1)
VIPs_group_cluster_filter$ID <- rownames(VIPs_group_cluster_filter)
VIPs_group_cluster_select <- VIPs_group_cluster_filter %>% dplyr::select(ID, comp1)
VIPs_group_cluster_Load <- VIPs_group_cluster_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1)) %>% 
  dplyr::filter(is.na(Compound_Name))


# Remove all unannotated features associated with Sample Collection Time
data_sample_filtered <- data_sample %>%
  column_to_rownames("filename") %>%
  select(-all_of(VIPs_group_cluster_Load$ID)) %>%
  rownames_to_column("filename")


### See what it looks like
# RCLR transformation
data_final_clr_filtered <- decostand(data_sample_filtered %>% column_to_rownames("filename"), method = "rclr")

# PCA
PCA_whole_filtered <- mixOmics::pca(data_final_clr_filtered %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                    ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_filtered <- data.frame(PCA_whole_filtered$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics)

i <- "date_of_stool_collection"

PCA_plot_collection_time_feces_filtered <- PCA_whole_scores_filtered %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Feces"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") + #coord_fixed() + 
  scale_color_viridis_c(
    option = "viridis",
    name   = "Collection date",
    labels = function(x) format(as.Date(x, origin = "1970-01-01"), "%Y-%m")
  )

#ggsave(filename = "PCA_plot_collection_time_feces_filtered.svg", plot = PCA_plot_collection_time_feces_filtered, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_filtered, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_filtered$date_of_stool_collection)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ date_of_stool_collection, PCA_whole_scores_filtered, na.action = na.omit, by = "terms")
# PCA plot looks a lot better but still a significant effect of sample collection time




###########################################################################
### Remove features that are annotated as antibiotics ###
#########################################################################

annotated_abx <- annotations_comb %>%
  filter(str_detect(Compound_Name, "Amoxicillin|lindamycin|trimethoprim|Cefalexin|zithromycin|nitrofurantoin|Doxycycline|ampicillin|mycin|AmoxacillinNa")) %>% 
  select(X.Scan., Compound_Name, LibraryName, MQScore) 


#########################
### Final data files ###
#########################

data_sample_final <- data_sample_filtered %>% 
  select(-any_of(c(annotated_abx$X.Scan.)))
#write.csv(data_sample_final, "data_sample_final.csv")

# CLR transformation
data_sample_final_clr <- decostand(data_sample_final %>% column_to_rownames("filename"), method = "rclr")



####################################################### 
##### COMPARE FECAL METABOLOME MOTHER AND INFANT #####
#####################################################

# PCA
PCA_whole_source <- mixOmics::pca(data_sample_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                    ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_source <- data.frame(PCA_whole_source$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics)

i <- "source"

PCA_plot_feces_source <- PCA_whole_scores_source %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Fecal Metabolome source"),
            xlab = paste("PC1 (", round(PCA_whole_source$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_source$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_source %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("Mom" = "#9B2226", "Infant" = "#002C3D")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 
#ggsave(filename = "PCA_plot_feces_source.svg", plot = PCA_plot_feces_source, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


# PERMANOVA
dist_metabolites <- vegdist(data_sample_final_clr, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_source$source)
anova(disper_donor) 
permanova <- adonis2(dist_metabolites ~ source + subject_id + sample_timepoint, 
                     PCA_whole_scores_source, na.action = na.omit, by = "terms")

# PLS-DA

PLSDA_source <- mixOmics::plsda(data_sample_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                PCA_whole_scores_source$source, ncomp = 2, scale = TRUE)
PLSDA_source_scores <- data.frame(PLSDA_source$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics)

PLSDA_source_plot <- PLSDA_source_scores %>%
  ggscatter(x = "comp1", y = "comp2", color = "source", alpha = 0.5, title = "PLSDA - Source",
            xlab = paste("Component 1 (", round(PLSDA_source$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_source$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Source", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_source_scores %>% group_by(source) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = source), size = 3, shape = 8) +
  scale_color_manual(values = c("Mom" = "#9B2226", "Infant" = "#002C3D")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

#ggsave(filename = "feces/figures/PLSDA_source_plot.svg", plot = PLSDA_source_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


Loadings_group <- plotLoadings(PLSDA_source, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#perf_plsda_group <- perf(PLSDA_cluster, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.002

# Extract VIPs
VIPs_group_source <- as.data.frame(mixOmics::vip(PLSDA_source))
VIPs_group_source_filter <- dplyr::filter(VIPs_group_source, VIPs_group_source$comp1 > 1)
VIPs_group_source_filter$ID <- rownames(VIPs_group_source_filter)
VIPs_group_source_select <- VIPs_group_source_filter %>% dplyr::select(ID, comp1)
VIPs_group_source_Load <- VIPs_group_source_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1)) 

VIPs_group_source_Load_annotated <- VIPs_group_source_Load %>% 
  dplyr::filter(!is.na(Compound_Name))
#write.csv(VIPs_group_source_Load, "feces/vip/VIPs_group_source_Load.csv")

### Look at ratio of top 100 discriminant features
VIPs_group_source_Load_mother <- VIPs_group_source_Load %>% dplyr::filter(GroupContrib == "Mom") %>% head(100)
VIPs_group_source_Load_infant <- VIPs_group_source_Load %>% dplyr::filter(GroupContrib == "Infant") %>% head(100)

data_source_ratio <- data_sample_final %>%
  dplyr::select("filename", VIPs_group_source_Load_mother$ID, VIPs_group_source_Load_infant$ID) %>%
  dplyr::mutate(mom = rowSums(select(., VIPs_group_source_Load_mother$ID))) %>%
  dplyr::mutate(infant = rowSums(select(., VIPs_group_source_Load_infant$ID))) %>%
  dplyr::mutate(Ratio = log(infant/mom + 1)) %>%
  left_join(metadata_metabolomics)

# Plot ratio
plot_data_source_ratio <- data_source_ratio %>% 
  dplyr::mutate(source = factor(source, levels = c("Infant", "Mom"))) %>% 
  ggboxplot(x = "source", y = "Ratio", add = "jitter", 
            add.params = list(color = "source", alpha = 0.6), color = "source", 
            xlab = "Source",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("Infant" = "#002C3D", "Mom" = "#9B2226")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "plot_data_source_ratio.svg", plot = plot_data_source_ratio, device = "svg", width = 1, height = 2.5, dpi = "retina")

model <- data_source_ratio %>% 
  lmer(formula = Ratio ~ source + sample_timepoint + (1|subject_id))
summary(model)




# Import full mgf and filter it
#dda <- Spectra("feces/mzmine/gnps.mgf", source = MsBackendMgf())
#dda_ids <- data.frame(ID = dda@backend@spectraData@listData$FEATURE_ID) %>%
#  dplyr::mutate(Interest = ID %in% VIPs_group_source_Load$ID)
#dda_filtered <- dda[dda_ids$Interest]
#export(dda_filtered, MsBackendMgf(), file = "feces/sirius/source/VIPs_group_source_Load_stool.mgf", exportTitle = FALSE)

### CANOPUS prediction source ###
# Which classes does the discriminant features belong to
canopus_source <- read.delim("data/canopus_formula_summary_source.tsv")
canopus_source$mappingFeatureId <- as.character(canopus_source$mappingFeatureId)

VIPs_group_source_Load_canopus <- VIPs_group_source_Load %>% 
  left_join(canopus_source, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, comp1, GroupContrib, mz, RT, Compound_Name, Adduct, molecularFormula, adduct, 
         NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, 
         NPC.class, NPC.class.Probability) %>% 
  mutate(NPC.class_new = case_when(NPC.class.Probability < 0.7 | is.na(NPC.class.Probability) ~ "Unknown",
                                   TRUE ~ NPC.class))

VIPs_group_source_Load_canopus_2 <- VIPs_group_source_Load_canopus %>% 
  mutate(NPC.class_new = case_when(
      str_detect(Compound_Name, regex("tauro|glycodeoxycholic|glycohyocholic|glycocholic|bile|cholic acid",
                                      ignore_case = TRUE)) ~ "Cholane steroids",
      str_detect(Compound_Name, regex("carnitine", ignore_case = TRUE)) ~ "Fatty acyl carnitines",
      str_detect(Compound_Name, regex("e-C", ignore_case = TRUE)) ~ "N-acyl lipid",
      TRUE ~ NPC.class_new),
    NPC.class_new = case_when(
      NPC.class_new == "N-acyl amines" ~ "N-acyl lipid",
      NPC.class_new == "Cholane steroids" ~ "Bile acid",
      NPC.class_new == "Fatty acyl carnitines" ~ "Acylcarnitine",
      TRUE ~ NPC.class_new))

distinct_classes_source <- VIPs_group_source_Load_canopus_2 %>%
  dplyr::count(NPC.class_new) %>%
  dplyr::mutate(percentage = n / sum(n) * 100) %>%
  dplyr::filter(!NPC.class_new == "Unknown") %>%
  filter(n >= 17)

barplot_VIP_source <- distinct_classes_source %>%
  ggplot(aes(x = reorder(NPC.class_new, -percentage), y = percentage, fill = percentage)) +
  geom_col() +
  geom_text(aes(label = n), vjust = -0.5, size = 3) +
  scale_fill_gradient(low = "#eeeeee", high = "#bbbbbb") + 
  scale_y_continuous(limits = c(0, 6.5), breaks = seq(0, 6, by = 2)) +
  labs(x = "Metabolite class", y = "Percentage (%)",
       title = "Distribution of metabolite classes") +
  theme_classic() +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 5),
        axis.text = element_text(size = 6), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

#ggsave(plot = barplot_VIP_source, filename = "barplot_VIP_source.svg", device = "svg", dpi = "retina", height = 2.5, width = 2.5)



################################################
### READ RESULTS OBTAINED WITH microbeMASST ###
##############################################
# Output of microbeMASST is too big for GitHub 
customized_read_tsv <- function(file){
  read_tsv(file, col_types = cols(.default = "c")) %>%
    mutate(fileName = file)}

microbemasst_output <- list.files(path = "data/source/output", full.names = TRUE, pattern = "counts_microbe.tsv") %>% 
  lapply(customized_read_tsv) %>% 
  reduce(bind_rows) %>% 
  dplyr::select(fileName, Taxaname_file,	Taxaname_alternative,	Taxa_NCBI) 

distinct_MM <- microbemasst_output %>% 
  distinct(fileName, .keep_all = T) %>%
  mutate(feature = str_extract(fileName, "(?<=feature__)[0-9]+")) %>% 
  mutate(MM_match = "Yes") %>% 
  select(feature, MM_match)

distinct_MM <- read_csv("data/microbemasst_output_source.csv") #csv table that can be read to move on with analysis

VIPs_group_source_Load_MM <- VIPs_group_source_Load %>% 
  left_join(distinct_MM %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match)) 

table(VIPs_group_source_Load_MM$MM_match)

plot_MM <- ggplot(VIPs_group_source_Load_MM, aes(x = "", fill = MM_match)) +
  geom_bar(width = 1, color = "white") +
  coord_polar(theta = "y") +
  scale_fill_manual(values = c("Yes" = "#088743", "No" = "#cccccb")) +
  theme_void() +
  theme(plot.title = element_text(size = 8)) +
  labs(title = "Feces microbeMASST match")

#ggsave(filename = "plot_MM.svg", plot = plot_MM, device = "svg", width = 2.2, height = 2.2, dpi = "retina")


VIPs_group_source_Load_complete <- VIPs_group_source_Load %>% 
  left_join(distinct_MM %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match)) %>% 
  left_join(canopus_source, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, comp1, GroupContrib, mz, RT, Compound_Name, MM_match, molecularFormula, NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, NPC.class, NPC.class.Probability)

#write_csv(x = VIPs_group_source_Load_complete, file = "VIPs_group_source_Load_complete.csv")








##################################
### LOOK AT THE EFFECT OF ABX ###
################################


###############
### MOTHER ###
###############

data_sample_mom <- data_sample_final %>% 
  left_join(metadata_metabolomics %>% select(filename, source), by = "filename") %>% 
  dplyr::filter(source == "Mom") %>% 
  select(-source)

# CLR transformation
data_final_clr_mom <- decostand(data_sample_mom %>% column_to_rownames("filename"), method = "rclr")

# PCA
PCA_whole_mom <- mixOmics::pca(data_final_clr_mom %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                  ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom <- data.frame(PCA_whole_mom$variates$X) %>% rownames_to_column("filename") %>% 
  left_join(metadata_metabolomics, by = "filename")

i <- "sample_timepoint"

PCA_plot <- PCA_whole_scores_mom %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Fecal Metabolome Maternal"),
            xlab = paste("PC1 (", round(PCA_whole_mom$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_mom$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_mom %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 

#ggsave(filename = "PCA_plot_feces_mom.svg", plot = PCA_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_mom, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_mom$sample_timepoint)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ sample_timepoint + maternal_age_at_collection_yo + bmi_mother_at_collection +
                       ethnicity + household_income + date_of_stool_collection + pid, 
                     PCA_whole_scores_mom, na.action = na.omit, by = "terms")

##############################
### Mother ABX vs Baseline ###
##############################
data_sample_mom_base_abx <- data_sample_mom %>% 
  left_join(metadata_metabolomics %>% select(filename, sample_timepoint), by = "filename") %>% 
  dplyr::filter(!sample_timepoint == "No ABX") %>% 
  select(-sample_timepoint)

# CLR transformation
data_sample_mom_base_abx_clr <- decostand(data_sample_mom_base_abx %>% column_to_rownames("filename"), method = "rclr")

PCA_whole_mom_base_abx <- mixOmics::pca(data_sample_mom_base_abx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                               ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom_base_abx <- data.frame(PCA_whole_mom_base_abx$variates$X) %>% rownames_to_column("filename") %>% 
  left_join(metadata_metabolomics, by = "filename")

i <- "sample_timepoint"

PCA_plot <- PCA_whole_scores_mom_base_abx %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Fecal Metabolome Maternal"),
            xlab = paste("PC1 (", round(PCA_whole_mom_base_abx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_mom_base_abx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_mom_base_abx %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 

# PLS-DA
PLSDA_mom_base_abx <- mixOmics::plsda(data_sample_mom_base_abx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                    PCA_whole_scores_mom_base_abx$sample_timepoint, ncomp = 2, scale = TRUE)

PLSDA_mom_base_abx_scores <- data.frame(PLSDA_mom_base_abx$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics) 

PLSDA_mom_base_abx_plot <- PLSDA_mom_base_abx_scores %>%
  ggscatter(x = "comp1", y = "comp2", color = "sample_timepoint", alpha = 0.5, title = "PLSDA - group",
            xlab = paste("Component 1 (", round(PLSDA_mom_base_abx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_mom_base_abx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Group", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_mom_base_abx_scores %>% group_by(sample_timepoint) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = sample_timepoint), size = 3, shape = 8) +
  scale_color_manual(values = c("ABX" = "#AE2012", "Baseline" = "#FB590E")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

Loadings_group <- plotLoadings(PLSDA_mom_base_abx, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)
#ggsave(filename = "feces/figures/PLSDA_interv_plot_mom.svg", plot = PLSDA_interv_plot_mom, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

#perf_plsda_group <- perf(PLSDA_mom_base_abx, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.40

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
data_sample_mom_abx_noabx <- data_sample_mom %>% 
  left_join(metadata_metabolomics %>% select(filename, sample_timepoint), by = "filename") %>% 
  dplyr::filter(!sample_timepoint == "Baseline") %>% 
  select(-sample_timepoint)

# CLR transformation
data_sample_mom_abx_noabx_clr <- decostand(data_sample_mom_abx_noabx %>% column_to_rownames("filename"), method = "rclr")

# PCA
PCA_whole_mom_abx_noabx <- mixOmics::pca(data_sample_mom_abx_noabx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                               ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom_abx_noabx <- data.frame(PCA_whole_mom_abx_noabx$variates$X) %>% rownames_to_column("filename") %>% 
  left_join(metadata_metabolomics, by = "filename")

i <- "sample_timepoint"

PCA_plot <- PCA_whole_scores_mom_abx_noabx %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Fecal Metabolome Maternal"),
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
                                    PCA_whole_scores_mom_abx_noabx$sample_timepoint, ncomp = 2, scale = TRUE)

PLSDA_mom_abx_noabx_scores <- data.frame(PLSDA_mom_abx_noabx$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_metabolomics) 

PLSDA_mom_abx_noabx_plot <- PLSDA_mom_abx_noabx_scores %>%
  ggscatter(x = "comp1", y = "comp2", color = "sample_timepoint", alpha = 0.5, title = "PLSDA - group",
            xlab = paste("Component 1 (", round(PLSDA_mom_abx_noabx$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_mom_abx_noabx$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Group", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_mom_abx_noabx_scores %>% group_by(sample_timepoint) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = sample_timepoint), size = 3, shape = 8) +
  scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

Loadings_group <- plotLoadings(PLSDA_mom_abx_noabx, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#ggsave(filename = "feces/figures/PLSDA_interv_plot_mom.svg", plot = PLSDA_interv_plot_mom, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

#perf_plsda_group <- perf(PLSDA_mom_abx_noabx, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.34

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
  dplyr::mutate(Concordance = case_when(GroupContrib.x == "ABX" & GroupContrib.y == "ABX" ~ "Yes_ABX_up",
                                        GroupContrib.x == "Baseline" & GroupContrib.y == "No ABX" ~ "Yes_ABX_down",
                                        TRUE ~ "No")) %>%
  dplyr::mutate(VIP_mean = rowMeans(data.frame(comp1.x, comp1.y), na.rm = TRUE)) %>%
  dplyr::filter(str_detect(pattern = "Yes", Concordance)) %>% arrange(desc(VIP_mean)) %>%
  dplyr::select(1,4,5,6,7,8,16,17) %>% 
  dplyr::select(ID, VIP_mean, Concordance, mz.x, RT.x, Compound_Name.x, everything()) #%>% 
  #dplyr::filter(Concordance == "Yes_ABX_down")

VIPs_combined_mom_annotated <- VIPs_combined_mom %>% 
  dplyr::filter(!is.na(Compound_Name.x))

### Look at ratio of top 100 discriminant features
VIPs_group_interv_Load_mom_abx <- VIPs_combined_mom %>% dplyr::filter(Concordance == "Yes_ABX_up") %>% head(100)
VIPs_group_interv_Load_mom_noabx <- VIPs_combined_mom %>% dplyr::filter(Concordance == "Yes_ABX_down") %>% head(100)

data_mom_ratio_abx <- data_sample_mom %>%
  dplyr::select("filename", VIPs_group_interv_Load_mom_abx$ID, VIPs_group_interv_Load_mom_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_group_interv_Load_mom_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_group_interv_Load_mom_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_metabolomics)

#write_csv(x = data_mom_ratio_abx, file = "feces/vip/data_mom_ratio_abx.csv")


# Plot ratio
plot_data_mom_ratio_abx <- data_mom_ratio_abx %>% 
  dplyr::mutate(sample_timepoint = factor(sample_timepoint, levels = c("Baseline", "No ABX", "ABX"))) %>%
  ggboxplot(x = "sample_timepoint", y = "Ratio", add = "jitter", 
            add.params = list(color = "sample_timepoint", alpha = 0.6), color = "black", 
            xlab = "Group - mother",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 
  
#ggsave(filename = "plot_data_mom_ratio_abx.svg", plot = plot_data_mom_ratio_abx, device = "svg", width = 1.5, height = 2.5, dpi = "retina")

model_mom_abx <- data_mom_ratio_abx %>% 
  lmer(formula = Ratio ~ sample_timepoint + maternal_age_at_collection_yo + bmi_mother_at_collection +
         ethnicity + household_income + date_of_stool_collection + (1|pid))
summary(model_mom_abx)

emms_lmm_mom_combined <- emmeans::emmeans(model_mom_abx, ~ sample_timepoint)
contrast_lmm_mom_combined <- pairs(emms_lmm_mom_combined, adjust = "tukey")
contrast_mom_combined <- as.data.frame(contrast_lmm_mom_combined)
print(contrast_mom_combined[contrast_mom_combined$contrast == "ABX - Baseline", "p.value"])
print(contrast_mom_combined[contrast_mom_combined$contrast == "ABX - No ABX", "p.value"])
print(contrast_mom_combined[contrast_mom_combined$contrast == "Baseline - No ABX", "p.value"])




# Import full mgf and filter it
#dda <- Spectra("feces/mzmine/gnps.mgf", source = MsBackendMgf())
#dda_ids <- data.frame(ID = dda@backend@spectraData@listData$FEATURE_ID) %>%
#  dplyr::mutate(Interest = ID %in% VIPs_combined_mom$ID)
#dda_filtered <- dda[dda_ids$Interest]
#export(dda_filtered, MsBackendMgf(), file = "feces/sirius/mom_abx/VIPs_combined_mom.mgf", exportTitle = FALSE)


# Canopus output ABX MOM
canopus_abx_mom <- read.delim("data/canopus_formula_summary_mom.tsv")
canopus_abx_mom$mappingFeatureId <- as.character(canopus_abx_mom$mappingFeatureId)

VIPs_combined_mom_canopus <- VIPs_combined_mom %>% 
  left_join(canopus_abx_mom, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, VIP_mean, Concordance, mz.x, RT.x, Compound_Name.x, Corr_ID.x, Adduct.x, molecularFormula, adduct, 
         NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, 
         NPC.class, NPC.class.Probability) %>% 
  mutate(NPC.class_new = case_when(NPC.class.Probability < 0.7 | is.na(NPC.class.Probability) ~ "Unknown",
                                   TRUE ~ NPC.class))

VIPs_combined_mom_canopus_2 <- VIPs_combined_mom_canopus %>% 
  mutate(NPC.class_new = case_when(
    str_detect(Compound_Name.x, regex("tauro|glycodeoxycholic|glycohyocholic|glycocholic|bile|cholic acid",
                                    ignore_case = TRUE)) ~ "Cholane steroids",
    str_detect(Compound_Name.x, regex("carnitine", ignore_case = TRUE)) ~ "Fatty acyl carnitines",
    str_detect(Compound_Name.x, regex("e-C", ignore_case = TRUE)) ~ "N-acyl lipid",
    TRUE ~ NPC.class_new),
    NPC.class_new = case_when(
      NPC.class_new == "N-acyl amines" ~ "N-acyl lipid",
      NPC.class_new == "Cholane steroids" ~ "Bile acid",
      NPC.class_new == "Fatty acyl carnitines" ~ "Acylcarnitine",
      TRUE ~ NPC.class_new))

VIPs_combined_mom_canopus_3 <- VIPs_combined_mom_canopus_2 %>% 
  select(ID, NPC.class_new)

### Make volcano plot over discriminant features for mother
data_volcano <- data_sample_mom %>% 
  dplyr::select(filename, any_of(VIPs_combined_mom_canopus_3$ID)) %>%
  mutate(across(-filename, ~ log2(.x + 1))) %>%  
  left_join(metadata_metabolomics %>% select(filename, sample_timepoint, pid, maternal_age_at_collection_yo, bmi_mother_at_collection,
                                             ethnicity, household_income, date_of_stool_collection)) %>% 
  dplyr::filter(!sample_timepoint == "Baseline")

meta_cols <- c("filename","pid","sample_timepoint", "maternal_age_at_collection_yo", "bmi_mother_at_collection",
                 "ethnicity", "household_income", "date_of_stool_collection")
feature_cols <- setdiff(names(data_volcano), meta_cols)

fit_one <- function(col) {
  f <- as.formula(paste0("`", col, "` ~ sample_timepoint + maternal_age_at_collection_yo + bmi_mother_at_collection +
  ethnicity + household_income + date_of_stool_collection + (1|pid)"))
  m <- lmer(f, data = data_volcano, REML = FALSE)
  tt <- broom.mixed::tidy(m, effects = "fixed") %>%
    mutate(feature = col)
  tt
}

res_all <- map_df(feature_cols, fit_one)

results <- res_all %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::filter(str_starts(term, "sample_timepoint")) %>% 
  select(feature, term, estimate, std.error, statistic, p.value) %>%
  group_by(term) %>%
  mutate(p.adj = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>% 
  left_join(VIPs_combined_mom_canopus_3 %>% select(ID, NPC.class_new), by = c("feature" = "ID")) 

group_results_mom <- results %>%
  mutate(log10p = -log10(p.adj)) %>%   
  mutate(
    sig_dir = case_when(
      p.adj < 0.05 & estimate > 0 ~ "No ABX",
      p.adj < 0.05 & estimate < 0 ~ "ABX",
      TRUE                        ~ "ns")) %>%  
  left_join(VIPs_combined_mom, by = c("feature" = "ID")) %>% 
  mutate(
    color_var = ifelse(p.adj < 0.05, NPC.class_new, "ns")
  )


### READ RESULTS OBTAINED WITH microbeMASST to add to the plot ###
# Output of microbeMASST is too big for GitHub 
customized_read_tsv <- function(file){
  read_tsv(file, col_types = cols(.default = "c")) %>%
    mutate(fileName = file)}

microbemasst_output <- list.files(path = "data/mom_abx/output", full.names = TRUE, pattern = "counts_microbe.tsv") %>% # list all the files
  lapply(customized_read_tsv) %>% 
  reduce(bind_rows) %>% 
  dplyr::select(fileName, Taxaname_file,	Taxaname_alternative,	Taxa_NCBI) 

distinct_MM_mom <- microbemasst_output %>% 
  distinct(fileName, .keep_all = T) %>%
  mutate(feature = str_extract(fileName, "(?<=feature__)[0-9]+")) %>% 
  mutate(MM_match = "Yes") %>% 
  select(feature, MM_match)

distinct_MM_mom <- read_csv("data/microbemasst_output_mom.csv") #csv table that can be read to move on with analysis

group_results_mom_2 <- group_results_mom %>% 
  left_join(distinct_MM_mom %>% mutate(feature = as.character(feature))) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match))

# Create the volcano plot with microbeMASST output
plot_volcano_group_mom <- ggplot(group_results_mom_2,
                                 aes(x = estimate, y = log10p)) +
  geom_point(aes(color = color_var, shape = MM_match),
             alpha = 0.6, size = 1.5) +
  geom_text_repel(
    data = subset(group_results_mom_2, p.adj < 0.05 & !is.na(Compound_Name.x)),
    aes(label = feature),
    size = 2,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.1,
    min.segment.length = 0,
    color = "black"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  scale_color_manual(values = c(
    "Acylcarnitine"              = "#0692cf",  
    "Aminoacids"                 = "#33a02c", 
    "Aminosugars"                = "#6a3d9a",  
    "Bile acid"                  = "#e2763c",  
    "Cyanogenic glycosides"      = "#b15928",  
    "Dibenzylbutyrolactone lignans" = "#a6cee3", 
    "Dipeptides"                 = "#fb9a99",  
    "Open-chain polyketides"     = "#fdbf6f",  
    "Penicillins"                = "#cab2d6", 
    "Pinane monoterpenoids"      = "#80cdc1", 
    "Polyene macrolides"         = "#e31a1c",  
    "Purine nucleosides"         = "#b2df8a",  
    "Simple oxindole alkaloids"  = "#1b9e77", 
    "Steroidal alkaloids"        = "#8c6bb1",  
    "Thia fatty acids"           = "#ff7f00",  
    "Tripeptides"                = "#a6761d",  
    "Unknown"                    = "#cccccb",  
    "ns"                         = "#808080"   
  )) +
  labs(title = "Maternal feces",
    x = "Log2(β estimate)",
    y = expression(-log[10]("adj p-value")),
    color = "NPC class"
  ) +
  theme_classic() +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
    axis.text  = element_text(size = 6))#, legend.position = "none")

#ggsave(plot = plot_volcano_group_mom, filename = "plot_volcano_group_mom.svg", device = "svg", dpi = "retina", height = 2.5, width = 2.5)



################################
### Create the combined file ###
################################

VIPs_combined_mom_MM <- VIPs_combined_mom %>% 
  left_join(distinct_MM_mom %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match)) 

table(VIPs_combined_mom_MM$MM_match)

### Pie chart
plot_MM <- ggplot(VIPs_combined_mom_MM, aes(x = "", fill = MM_match)) +
  geom_bar(width = 1, color = "white") +
  coord_polar(theta = "y") +
  scale_fill_manual(values = c("Yes" = "#088743", "No" = "#cccccb")) +
  theme_void() +
  theme(plot.title = element_text(size = 8)) +
  labs(title = "Feces microbeMASST match")

#ggsave(filename = "feces/figures/plot_MM.svg", plot = plot_MM, device = "svg", width = 2.2, height = 2.2, dpi = "retina")


VIPs_combined_mom_complete <- VIPs_combined_mom_MM %>% 
  left_join(canopus_abx_mom, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, VIP_mean, Concordance, mz.x, RT.x, Compound_Name.x, MM_match, molecularFormula, NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, NPC.class, NPC.class.Probability)

#write_csv(x = VIPs_combined_mom_complete, file = "VIPs_combined_mom_complete.csv")


##############################################################
### Boxplot of AMOX feat grouped by amoxicillin treatment ###
############################################################

metadata_metabolomics_3 <- metadata_metabolomics %>%
  mutate(amox_grouping = case_when(
    str_detect(antibiotic_name, regex("Amoxicillin", ignore_case = TRUE)) ~ "AMOX",
    TRUE ~ "No_AMOX")) %>% 
  select(pid, source, sample_timepoint, antibiotic_name, amox_grouping, everything())

feat_interest <- c("22386", "16707", "12588", "16703", "6978", "8047", "8478", "9058")

amox_feat_long <- data_sample_mom %>%
  select(filename, all_of(feat_interest)) %>%
  pivot_longer(
    cols = all_of(feat_interest),
    names_to = "Feature",
    values_to = "Value"
  ) %>%
  mutate(log_value = log(Value + 1)) %>%
  left_join(metadata_metabolomics_3, by = "filename")

amox_feat_long_plot <- ggplot(amox_feat_long, aes(x = amox_grouping, y = log_value, color = amox_grouping)) +
  geom_boxplot(outlier.shape = NA, color ="black") +
  geom_jitter(width = 0.2, alpha = 0.5, size = 1) +
  facet_wrap(~ Feature, scales = "free_y") +
  scale_color_manual(values = c("AMOX" = "#AE2012", "No_AMOX" = "darkgrey")) +
  theme_classic() +
  stat_compare_means() +
  labs(
    x = NULL,
    y = "log(Peak area)",
    title = "Candidate amoxicillin metabolites") +
  theme(plot.title  = element_text(size = 8), axis.title  = element_text(size = 8), axis.text   = element_text(size = 6),
        legend.position = "none")

#ggsave(plot = amox_feat_long_plot, filename = "feces/figures/amox_feat_long_plot.svg", device = "svg", dpi = "retina", height = 6, width = 5)







###############
### INFANT ###
###############

data_sample_interv_infant <- data_sample_final %>% 
  left_join(metadata_metabolomics %>% select(filename, group, source), by = "filename") %>% 
  dplyr::filter(group %in% c("ABX Exposed", "BF, No ABX")) %>% 
  dplyr::filter(source == "Infant") %>% 
  select(-group, -source)

# CLR transformation
data_final_clr_interv_infant <- decostand(data_sample_interv_infant %>% column_to_rownames("filename"), method = "rclr")

# PCA
PCA_whole_interv_infant <- mixOmics::pca(data_final_clr_interv_infant %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                      ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_interv_infant <- data.frame(PCA_whole_interv_infant$variates$X) %>% rownames_to_column("filename") %>% 
  left_join(metadata_metabolomics, by = "filename")

i <- "group"

PCA_plot_infant <- PCA_whole_scores_interv_infant %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA: Infant feces"),
            xlab = paste("PC1 (", round(PCA_whole_interv_infant$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_interv_infant$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_interv_infant %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#005566", "BF, No ABX" = "#0CBDC0")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 

#ggsave(filename = "PCA_plot_feces_infant.svg", plot = PCA_plot_infant, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_interv_infant, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_interv_infant$group)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + child_age_at_collection_mo + delivery_mode + infant_sex + type_delivery +
                       exclusive_breastmilk + breastfeeding_freq + date_of_stool_collection + pid, 
                     PCA_whole_scores_interv_infant, na.action = na.omit, by = "terms")



#############################################################################################
### Move forward with looking at only ABX with largest impact on the maternal microbiome ###
###########################################################################################
# Create a new metadata variable depending on ABX type
metadata_metabolomics <- metadata_metabolomics %>% 
  mutate(group_filtered = case_when(
      str_detect(antibiotic_name, "Amoxicillin|Cephalexin|Penicillin|Azithromycin") ~ "ABX_spec",
      TRUE ~ "Other")) %>% 
  select(pid, source, group, group_filtered, antibiotic_name, everything())

ABX_infant <- metadata_metabolomics %>% 
  filter(source == "Infant") %>% 
  dplyr::filter(group == "ABX Exposed") %>% 
  dplyr::filter(group_filtered == "ABX_spec")

Matched_infant <- metadata_metabolomics %>% 
  filter(source == "Infant") %>% 
  dplyr::filter(group == "BF, No ABX") %>% 
  dplyr::filter(pid %in% ABX_infant$matched_pid)

metadata_infant_filter <- rbind(ABX_infant, Matched_infant)

data_sample_infant_spec <- data_sample_interv_infant %>%
  inner_join(metadata_infant_filter %>% select(filename, group), by = "filename") %>% 
  select(-group)

# CLR transformation
data_final_clr_infant_spec <- decostand(data_sample_infant_spec %>% column_to_rownames("filename"), method = "rclr")

# PCA
PCA_whole_interv_infant_spec <- mixOmics::pca(data_final_clr_infant_spec %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                         ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_interv_infant_spec <- data.frame(PCA_whole_interv_infant_spec$variates$X) %>% rownames_to_column("filename") %>% 
  left_join(metadata_infant_filter, by = "filename")

i <- "group"

PCA_plot_infant <- PCA_whole_scores_interv_infant_spec %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA: Infant feces"),
            xlab = paste("PC1 (", round(PCA_whole_interv_infant_spec$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_interv_infant_spec$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_interv_infant_spec %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#005566", "BF, No ABX" = "#0CBDC0")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 

#ggsave(filename = "feces/figures/PCA_plot_feces_infant_filtered.svg", plot = PCA_plot_infant, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_infant_spec, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_interv_infant_spec$group)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + child_age_at_collection_mo + delivery_mode + infant_sex + type_delivery +
                       exclusive_breastmilk + breastfeeding_freq + date_of_stool_collection + pid, 
                     PCA_whole_scores_interv_infant_spec, na.action = na.omit, by = "terms")

# PLS-DA
PLSDA_infant_spec <- mixOmics::plsda(data_final_clr_infant_spec %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                     PCA_whole_scores_interv_infant_spec$group, ncomp = 2, scale = TRUE)

PLSDA_scores_infant_spec <- data.frame(PLSDA_infant_spec$variates$X) %>% 
  rownames_to_column("filename") %>% left_join(metadata_infant_filter) 

PLSDA_plot_infant_spec <- PLSDA_scores_infant_spec %>%
  ggscatter(x = "comp1", y = "comp2", color = "group", alpha = 0.5, title = "PLSDA - group",
            xlab = paste("Component 1 (", round(PLSDA_infant_spec$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_infant_spec$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Group", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_scores_infant_spec %>% group_by(group) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = group), size = 3, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#005566", "BF, No ABX" = "#0CBDC0")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

#ggsave(filename = "feces/figures/PLSDA_interv_plot_infant.svg", plot = PLSDA_interv_plot_infant, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


Loadings_group <- plotLoadings(PLSDA_infant_spec, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#perf_plsda_group <- perf(PLSDA_infant_spec, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.46 

VIPs_group_infant_spec <- as.data.frame(mixOmics::vip(PLSDA_infant_spec))
VIPs_group_filter_infant_spec <- dplyr::filter(VIPs_group_infant_spec, VIPs_group_infant_spec$comp1 > 1)
VIPs_group_filter_infant_spec$ID <- rownames(VIPs_group_filter_infant_spec)
VIPs_group_select_infant_spec <- VIPs_group_filter_infant_spec %>% dplyr::select(ID, comp1)
VIPs_group_Load_infant_spec <- VIPs_group_select_infant_spec %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1)) #%>% 
  #dplyr::filter(GroupContrib == "BF, No ABX")
#write.csv(VIPs_group_Load_infant_spec, "feces/vip/VIPs_group_Load_infant_filteredABX.csv")

VIPs_group_Load_infant_spec_annotated <- VIPs_group_Load_infant_spec %>% 
  dplyr::filter(!is.na(Compound_Name))

### Look at ratio of top 100 discriminant features
VIPs_group_Load_infant_abx <- VIPs_group_Load_infant_spec %>% dplyr::filter(GroupContrib == "ABX Exposed") %>% head(100)
VIPs_group_Load_infant_noabx <- VIPs_group_Load_infant_spec %>% dplyr::filter(GroupContrib == "BF, No ABX") %>% head(100)

data_infant_ratio <- data_sample_infant_spec %>%
  dplyr::select("filename", VIPs_group_Load_infant_abx$ID, VIPs_group_Load_infant_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_group_Load_infant_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_group_Load_infant_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_infant_filter)
#write_csv(x = data_infant_ratio, file = "feces/vip/data_infant_ratio.csv")

# Plot ratio
plot_data_infant_ratio_abx <- data_infant_ratio %>% 
  ggboxplot(x = "group", y = "Ratio", add = "jitter", 
            add.params = list(color = "group", alpha = 0.6), color = "black", 
            xlab = "Group - Infant",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("ABX Exposed" = "#005566", "BF, No ABX" = "#0CBDC0")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "plot_data_infant_ratio_abx.svg", plot = plot_data_infant_ratio_abx, device = "svg", width = 1.2, height = 2.5, dpi = "retina")

model_infant_abx <- data_infant_ratio %>% 
  lmer(formula = Ratio ~ group + child_age_at_collection_mo + delivery_mode + infant_sex + type_delivery +
         exclusive_breastmilk + breastfeeding_freq + date_of_stool_collection + (1|pid))
summary(model_infant_abx)


# Import full mgf and filter it
#dda <- Spectra("feces/mzmine/gnps.mgf", source = MsBackendMgf())
#dda_ids <- data.frame(ID = dda@backend@spectraData@listData$FEATURE_ID) %>%
#  dplyr::mutate(Interest = ID %in% VIPs_group_Load_infant_spec$ID)
#dda_filtered <- dda[dda_ids$Interest]
#export(dda_filtered, MsBackendMgf(), file = "feces/sirius/infant_abx/VIPs_group_Load_infant_spec.mgf", exportTitle = FALSE)


# CANOPUS prediction - discriminant features
canopus_infant <- read.delim("data/canopus_formula_summary_infant.tsv")
canopus_infant$mappingFeatureId <- as.character(canopus_infant$mappingFeatureId)

VIPs_group_Load_infant_spec_canopus <- VIPs_group_Load_infant_spec %>% 
  left_join(canopus_infant, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, comp1, GroupContrib, mz, RT, Compound_Name, Corr_ID, Adduct, molecularFormula,
         NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, 
         NPC.class, NPC.class.Probability) %>% 
  mutate(NPC.class_new = case_when(NPC.class.Probability < 0.7 | is.na(NPC.class.Probability) ~ "Unknown",
                                   TRUE ~ NPC.class))

VIPs_group_Load_infant_spec_canopus_2 <- VIPs_group_Load_infant_spec_canopus %>% 
  mutate(NPC.class_new = case_when(
    str_detect(Compound_Name, regex("tauro|glycodeoxycholic|glycohyocholic|glycocholic|bile|cholic acid",
                                    ignore_case = TRUE)) ~ "Cholane steroids",
    str_detect(Compound_Name, regex("carnitine", ignore_case = TRUE)) ~ "Fatty acyl carnitines",
    str_detect(Compound_Name, regex("e-C", ignore_case = TRUE)) ~ "N-acyl lipid",
    TRUE ~ NPC.class_new),
    NPC.class_new = case_when(
      NPC.class_new == "N-acyl amines" ~ "N-acyl lipid",
      NPC.class_new == "Cholane steroids" ~ "Bile acid",
      NPC.class_new == "Fatty acyl carnitines" ~ "Acylcarnitine",
      TRUE ~ NPC.class_new))

distinct_classes_infant <- VIPs_group_Load_infant_spec_canopus_2 %>%
  dplyr::count(NPC.class_new) %>%
  dplyr::mutate(percentage = n / sum(n) * 100) %>%
  dplyr::filter(!NPC.class_new == "Unknown") %>%
  filter(n >= 11)

barplot_VIP_infant <- distinct_classes_infant %>%
  ggplot(aes(x = reorder(NPC.class_new, -percentage), y = percentage, fill = percentage)) +
  geom_col() +
  geom_text(aes(label = n), vjust = -0.5, size = 3) +
  scale_fill_gradient(low = "#eeeeee", high = "#bbbbbb") + 
  scale_y_continuous(limits = c(0, 6), breaks = seq(0, 6, by = 2)) +
  labs(x = "Metabolite class", y = "Percentage (%)",
       title = "Distribution of metabolite classes") +
  theme_classic() +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 5),
        axis.text = element_text(size = 6), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")

#ggsave(plot = barplot_VIP_infant, filename = "barplot_VIP_infant_spec.svg", device = "svg", dpi = "retina", height = 2.5, width = 2.5)


### READ RESULTS OBTAINED WITH microbeMASST to add to the plot ###
# Output of microbeMASST is too big for GitHub 
customized_read_tsv <- function(file){
  read_tsv(file, col_types = cols(.default = "c")) %>%
    mutate(fileName = file)}

microbemasst_output_infant <- list.files(path = "data/infant_abx/output", full.names = TRUE, pattern = "counts_microbe.tsv") %>% 
  lapply(customized_read_tsv) %>% 
  reduce(bind_rows) %>%
  dplyr::select(fileName, Taxaname_file,	Taxaname_alternative,	Taxa_NCBI) 

distinct_MM_infant <- microbemasst_output_infant %>% 
  distinct(fileName, .keep_all = T) %>%
  mutate(feature = str_extract(fileName, "(?<=feature__)[0-9]+")) %>% 
  mutate(MM_match = "Yes") %>% 
  select(feature, MM_match)

distinct_MM_infant <- read_csv("data/microbemasst_output_infant.csv") #csv table that can be read to move on with analysis

VIPs_group_Load_infant_spec_canopus_2_MM <- VIPs_group_Load_infant_spec_canopus_2 %>% 
  left_join(distinct_MM_infant %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match)) 

table(VIPs_group_Load_infant_spec_canopus_2_MM$MM_match)

### Pie chart
plot_MM_infant <- ggplot(VIPs_group_Load_infant_spec_canopus_2_MM, aes(x = "", fill = MM_match)) +
  geom_bar(width = 1, color = "white") +
  coord_polar(theta = "y") +
  scale_fill_manual(values = c("Yes" = "#d46c61", "No" = "#cccccb")) +
  theme_void() +
  theme(plot.title = element_text(size = 8)) +
  labs(title = "Feces microbeMASST match")


#ggsave(filename = "plot_MM_infant.svg", plot = plot_MM_infant, device = "svg", width = 2.2, height = 2.2, dpi = "retina")

VIPs_group_Load_infant_complete <- VIPs_group_Load_infant_spec_canopus_2_MM %>% 
  select(-Corr_ID, -Adduct, -NPC.class_new) %>% 
  dplyr::select(ID, comp1, GroupContrib, mz, RT, Compound_Name, MM_match, everything())

#write_csv(VIPs_group_Load_infant_complete, "VIPs_group_Load_infant_complete.csv")



### Boxplot selected differential features ###
feat_interest <- c("26724", "25401")

feat_interest_long_infant <- data_sample_infant_spec %>%
  select(filename, all_of(feat_interest)) %>%
  pivot_longer(
    cols = all_of(feat_interest),
    names_to = "Feature",
    values_to = "Value"
  ) %>%
  mutate(log_value = log(Value + 1)) %>%
  left_join(metadata_infant_filter, by = "filename") %>% 
  mutate(sample_timepoint = factor(sample_timepoint, 
                               levels = c("No ABX", "ABX")))

feat_interest_infant_plot <- ggplot(feat_interest_long_infant, aes(x = sample_timepoint, y = log_value, color = sample_timepoint)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 1) +
  facet_wrap(~ Feature, scales = "free_y") +
  scale_color_manual(values = c("No ABX" = "#0CBDC0", "ABX" = "#005566")) +
  theme_classic() +
  scale_y_continuous(limits = c(0, 16)) +
  stat_compare_means() +
  labs(
    x = NULL,
    y = "ln(Peak area)",
    title = "Selected features at baseline") +
  theme(plot.title  = element_text(size = 8), axis.title  = element_text(size = 8), axis.text   = element_text(size = 6),
        legend.position = "none")

#ggsave(plot = feat_interest_infant_plot, filename = "feces/figures/boxplot_feat_interest_infant_plot.svg", device = "svg", dpi = "retina", height = 2.5, width = 2)

feat_25401 <- data_sample_infant_spec %>%
  dplyr::select(filename, feat = `25401`) %>%
  mutate(feat_log = log(feat+1)) %>% 
  left_join(metadata_infant_filter) 

model <- feat_25401 %>% 
  lmer(formula = feat_log ~ group + child_age_at_collection_mo + delivery_mode + infant_sex + type_delivery +
         exclusive_breastmilk + breastfeeding_freq + date_of_stool_collection + (1|pid))
summary(model)

feat_26724 <- data_sample_infant_spec %>%
  dplyr::select(filename, feat = `26724`) %>%
  mutate(feat_log = log(feat+1)) %>% 
  left_join(metadata_infant_filter)

model <- feat_26724 %>% 
  lmer(formula = feat_log ~ group + child_age_at_collection_mo + delivery_mode + infant_sex + type_delivery +
         exclusive_breastmilk + breastfeeding_freq + date_of_stool_collection + (1|pid))
summary(model)





################################
### Include feeding patterns ##
##############################

data_infant_ratio_feeding <- data_infant_ratio %>%
  mutate(exclusive_breastmilk = case_when(
      str_detect(exclusive_breastmilk, regex("Exclusive", ignore_case = TRUE)) ~ 
        "Exclusive Breastmilk",
      str_detect(exclusive_breastmilk, regex("Formula", ignore_case = TRUE)) ~ 
        "Supplement with formula/donor breast milk",
      TRUE ~ exclusive_breastmilk)) %>%
  mutate(group_feeding = paste(group, exclusive_breastmilk, sep = "_"))

data_infant_ratio_feeding <- data_infant_ratio_feeding %>%
  mutate(group_feeding = fct_recode(
    group_feeding,
    "No ABX, Breastmilk" = "BF, No ABX_Exclusive Breastmilk",
    "ABX, Breastmilk"    = "ABX Exposed_Exclusive Breastmilk",
    "No ABX, Mixed"      = "BF, No ABX_Supplement with formula/donor breast milk",
    "ABX, Mixed"         = "ABX Exposed_Supplement with formula/donor breast milk"))

order_levels <- c(
  "No ABX, Breastmilk",
  "ABX, Breastmilk",
  "No ABX, Mixed",
  "ABX, Mixed")

data_infant_ratio_feeding <- data_infant_ratio_feeding %>%
  mutate(group_feeding = factor(group_feeding, levels = order_levels))

plot_data_infant_ratio_abx_feeding <- data_infant_ratio_feeding %>% 
  ggboxplot(x = "group_feeding", y = "Ratio", add = "jitter", 
            add.params = list(color = "group_feeding", alpha = 0.6), color = "black", 
            xlab = "Group - Infant",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("No ABX, Breastmilk" = "#088C45", "ABX, Breastmilk" = "#632978", 
                                "No ABX, Mixed" = "#0DE773", "ABX, Mixed" = "#B876D0")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "plot_data_infant_ratio_abx_feeding.svg", plot = plot_data_infant_ratio_abx_feeding, device = "svg", width = 1.7, height = 2.5, dpi = "retina")

model_feeding <- data_infant_ratio_feeding %>% 
  lmer(formula = Ratio ~ group_feeding + child_age_at_collection_mo + delivery_mode + infant_sex + type_delivery +
         date_of_stool_collection + (1|pid))

summary(model_feeding) 
emms_lmm_feeding <- emmeans::emmeans(model_feeding, ~ group_feeding)
contrast_lmm_feeding <- pairs(emms_lmm_feeding, adjust = "BH")
contrast_feeding <- as.data.frame(contrast_lmm_feeding)


### C section vs vaginal
data_infant_ratio_delivery <- data_infant_ratio %>%  
  mutate(group_delivery = paste(group, `delivery_mode`, sep = "_"))

data_infant_ratio_delivery <- data_infant_ratio_delivery %>%
  mutate(group_delivery = fct_recode(
    group_delivery,
    "No ABX, CS" = "BF, No ABX_C/S",
    "ABX, CS"    = "ABX Exposed_C/S",
    "No ABX, Vaginal"      = "BF, No ABX_Vaginal Delivery",
    "ABX, Vaginal"         = "ABX Exposed_Vaginal Delivery"))

order_levels <- c(
  "No ABX, Vaginal",
  "ABX, Vaginal",
  "No ABX, CS",
  "ABX, CS"
)

data_infant_ratio_delivery <- data_infant_ratio_delivery %>%
  mutate(group_delivery = factor(group_delivery, levels = order_levels))

plot_data_infant_ratio_delivery <- data_infant_ratio_delivery %>% 
  ggboxplot(x = "group_delivery", y = "Ratio", add = "jitter", 
            add.params = list(color = "group_delivery", alpha = 0.6), color = "black", 
            xlab = "Group - Infant",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("No ABX, Vaginal" = "#BBD19E", "ABX, Vaginal" = "#E576C9", 
                                "No ABX, CS" = "#87ad51", "ABX, CS" = "#B0228C")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "plot_data_infant_ratio_delivery.svg", plot = plot_data_infant_ratio_delivery, device = "svg", width = 1.7, height = 2.5, dpi = "retina")

model_delivery <- data_infant_ratio_delivery %>% 
  lmer(formula = Ratio ~ group_delivery + child_age_at_collection_mo + infant_sex + type_delivery +
         exclusive_breastmilk + breastfeeding_freq + date_of_stool_collection + (1|pid))
summary(model_delivery) 

emms_lmm_delivery <- emmeans::emmeans(model_delivery, ~ group_delivery)
contrast_lmm_delivery <- pairs(emms_lmm_delivery, adjust = "BH")
contrast_delivery <- as.data.frame(contrast_lmm_delivery)




#############################################
##### Shared features mom and infant ####
###########################################

VIPs_mom <- VIPs_combined_mom_complete %>% 
  dplyr::rename(
    comp1         = VIP_mean,
    GroupContrib  = Concordance,
    mz            = mz.x,
    RT            = RT.x,
    Compound_Name = Compound_Name.x
  ) %>% mutate(
    GroupContrib = recode(
      GroupContrib,
      "Yes_ABX_up"   = "ABX Exposed",
      "Yes_ABX_down" = "BF, No ABX")) 

VIPs_mom2 <- VIPs_mom %>% 
  select(ID, comp1, GroupContrib, mz, RT, Compound_Name)

VIPS_infant <- VIPs_group_Load_infant_complete %>% 
  select(ID, comp1, GroupContrib, mz, RT, Compound_Name) 

shared_feat <- VIPs_mom2 %>% 
  inner_join(VIPS_infant, by = c("ID", "mz", "RT", "Compound_Name")) %>% 
  dplyr::mutate(Concordance = case_when(GroupContrib.x == "ABX Exposed" & GroupContrib.y == "ABX Exposed" ~ "Yes_ABX_up",
                                        GroupContrib.x == "BF, No ABX" & GroupContrib.y == "BF, No ABX" ~ "Yes_ABX_down",
                                        TRUE ~ "No")) %>% 
  dplyr::mutate(VIP_mean = rowMeans(data.frame(comp1.x, comp1.y), na.rm = TRUE)) #%>% 
  #dplyr::filter(Concordance == "No")

#write_csv(shared_feat, "shared_feat.csv")


########################
### Make upset plot ###
######################
canopus_combined <- rbind(VIPs_mom, VIPs_group_Load_infant_complete) %>% 
  select(ID, NPC.class, NPC.class.Probability) %>% 
  dplyr::filter(NPC.class.Probability > 0.7) %>% 
  distinct(ID, .keep_all = T)

mom_t <- VIPs_mom %>% select(ID, comp1, GroupContrib, Compound_Name) %>% 
  mutate(GroupContrib = case_when(
    GroupContrib == "ABX Exposed" ~ "ABX",
    GroupContrib == "BF, No ABX" ~ "No_ABX", 
    TRUE ~ GroupContrib)) %>%
  mutate(Source = "Mom") 

infant_t <- VIPs_group_Load_infant_complete %>% select(ID, comp1, GroupContrib, Compound_Name) %>% 
  mutate(GroupContrib = case_when(
    GroupContrib == "ABX Exposed" ~ "ABX",
    GroupContrib == "BF, No ABX" ~ "No_ABX", 
    TRUE ~ GroupContrib)) %>% 
  mutate(Source = "Infant") 

VIP_combined_all <- VIPs_mom2 %>% 
  full_join(VIPS_infant, by = "ID") %>% 
  dplyr::mutate(Concordance = case_when(GroupContrib.x == "ABX Exposed" & GroupContrib.y == "ABX Exposed" ~ "Yes_ABX_up",
                                        GroupContrib.x == "BF, No ABX" & GroupContrib.y == "BF, No ABX" ~ "Yes_ABX_down",
                                        TRUE ~ "No")) %>% 
  dplyr::mutate(VIP_mean = rowMeans(data.frame(comp1.x, comp1.y), na.rm = TRUE)) %>% 
  dplyr::filter(VIP_mean > 1.5) 

combined_mom_infant <- bind_rows(mom_t, infant_t) %>%
  mutate(Contribution = ifelse(GroupContrib == "ABX", "Enriched", "Depleted")) %>% 
  dplyr::filter(ID %in% VIP_combined_all$ID)

upset_data <- combined_mom_infant %>%
  mutate(
    Enriched_Mom  = if_else(Source == "Mom"    & Contribution == "Enriched", 1, 0),
    Depleted_Mom  = if_else(Source == "Mom"    & Contribution == "Depleted", 1, 0),
    Enriched_Inf  = if_else(Source == "Infant" & Contribution == "Enriched", 1, 0),
    Depleted_Inf  = if_else(Source == "Infant" & Contribution == "Depleted", 1, 0)
  ) %>%
  group_by(ID) %>%
  summarise(across(starts_with(c("Enriched", "Depleted")), max)) %>% 
  left_join(info_feature_complete_filter %>% select(Feature, Compound_Name), by = c("ID" = "Feature")) %>% 
  left_join(canopus_combined, by = "ID")

class_counts <- upset_data %>%
  count(NPC.class) %>%
  mutate(pct = n / sum(n),
         NPC.class = if_else(n < 10, "ua_Other", NPC.class)) %>% 
  mutate(NPC.class = if_else(is.na(NPC.class), "Unknown", NPC.class))


#svg("upset_plot_all_matrices.svg", width = 4, height = 4.5)

ComplexUpset::upset(
  upset_data,
  intersect = c("Enriched_Mom", "Depleted_Mom", "Enriched_Inf", "Depleted_Inf"),
  name = "Feature overlap",
  
  annotations = list(
    'Class %' = (
      ggplot(mapping = aes(x = intersection, fill = NPC.class)) +
        geom_bar(position = "fill") +
        ylab("Composition") +
        scale_y_continuous(labels = scales::percent_format()) +
        scale_fill_viridis_d(option = "turbo") +  
        theme_minimal() +
        theme(legend.position = "none")
    )
  ),
  
  base_annotations = list(
    'Intersection size' = intersection_size(
      text = list(size = 3),
      bar_number_threshold = 0
    )
  )
)
dev.off()


shared_any <- upset_data %>%
  filter(
    (Enriched_Mom == 1 | Depleted_Mom == 1) &
      (Enriched_Inf == 1 | Depleted_Inf == 1))

count_shared_any <- shared_any %>%
  mutate(NPC.class = if_else(is.na(NPC.class), "Unknown", NPC.class)) %>%
  count(NPC.class, name = "n") %>%
  mutate(NPC.class = if_else(n < 3, "Other", NPC.class)) %>%
  group_by(NPC.class) %>%
  summarise(n = sum(n), .groups = "drop")

pie_shared_any <- ggplot(count_shared_any, aes(x = "", y = n, fill = NPC.class)) +
  geom_col(width = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  labs(fill = "NPC class")

#ggsave(filename = "pie_shared_any.svg", plot = pie_shared_any, device = "svg", width = 5, height = 5, dpi = "retina")









#################################
### Detection of ABX in feces ###
#################################



###############
### Mother ###
#############

data_sample_mom_abx <- data_sample_filtered %>% 
  left_join(metadata_metabolomics %>% select(filename, sample_timepoint, source), by = "filename") %>%
  dplyr::filter(source == "Mom") %>%  
  dplyr::filter(sample_timepoint == "ABX") %>% 
  select(-sample_timepoint, -source)

data_sample_mom_abx2 <- data_sample_mom_abx %>% 
  select(filename, any_of(c(annotated_abx$X.Scan., '12588', '16703', '8047', '16707', '8071')))

data_sample_mom_abx2_long <- data_sample_mom_abx2 %>% 
  pivot_longer(-filename, names_to = "Feature", values_to = "PeakArea") %>%
  filter(PeakArea > 100000) %>% 
  left_join(annotated_abx, by = c("Feature" = "X.Scan.")) %>% 
  left_join(metadata_metabolomics %>% 
              select(filename, pid, sample_timepoint, antibiotic_name), by = "filename") %>%
  arrange(pid, filename) %>% 
  mutate(
    antibiotic_name = recode(
      antibiotic_name,
      "Amoxicillin_clavulanate" = "Amoxicillin"
    )
  )

data_sample_mom_abx2_long <- data_sample_mom_abx2_long[, c("pid", "filename", "sample_timepoint", "antibiotic_name", "Feature", "Compound_Name",
                                                           "PeakArea", "LibraryName", "MQScore")] 

data_sample_mom_abx2_long <- data_sample_mom_abx2_long %>%
  mutate(
    Compound_Name_new = case_when(
      str_detect(Compound_Name, regex("moxici", ignore_case = TRUE)) ~ "Amoxicillin",
      str_detect(Compound_Name, regex("amoxac", ignore_case = TRUE)) ~ "Amoxicillin",
      str_detect(Compound_Name, regex("zithrom", ignore_case = TRUE)) ~ "Azithromycin",
      str_detect(Compound_Name, regex("rimethopri", ignore_case = TRUE)) ~ "Sulfamethoxazole_trimethoprim",
      str_detect(Compound_Name, regex("lindamyci", ignore_case = TRUE)) ~ "Clindamycin",
      str_detect(Compound_Name, regex("larithromyc", ignore_case = TRUE)) ~ "Azithromycin",
      str_detect(Compound_Name, regex("Azathramycin", ignore_case = TRUE)) ~ "Azithromycin",
      TRUE ~ Compound_Name
    )
  ) %>% mutate(
    Compound_Name_new = case_when(
      Feature == 12588 ~ "Amoxicillin",
      Feature == 16703 ~ "Amoxicillin",
      Feature == 8047 ~ "Amoxicillin",
      Feature == 16707 ~ "Amoxicillin",
      Feature == 8071 ~ "Amoxicillin",
      TRUE ~ Compound_Name_new)) %>% 
  mutate(
    Concordance = if_else(Compound_Name_new == antibiotic_name, "Yes", "No")) %>% 
  dplyr::filter(!Feature == "22845") %>% 
  mutate(
    Category = case_when(
      str_detect(Compound_Name, "related spectra of") ~ "Metabolite",
      Feature %in% c(
        12588, 16703, 8047, 16707, 8071, 10558, 15716,
        15886, 16838, 19095, 20762, 25355, 26844, 9806
      ) ~ "Metabolite",
      TRUE ~ "Parent"
    )
  )

mom_abx_unique <- data_sample_mom_abx2_long %>% 
  dplyr::filter(Concordance == "Yes") %>% 
  dplyr::distinct(pid, .keep_all = T) %>% 
  dplyr::select(pid, Concordance)

all_ids_abx <- metadata_metabolomics %>% 
  dplyr::filter(source == "Mom") %>%  
  dplyr::filter(sample_timepoint == "ABX") %>% 
  distinct(pid, .keep_all = T) 

mom_noabx_unique <- all_ids_abx %>%
  anti_join(mom_abx_unique, by = "pid") %>%
  transmute(pid, Concordance = "No")

mom_abx_all <- rbind(mom_abx_unique, mom_noabx_unique)

abx_mom_summary <- mom_abx_all %>%
  count(Concordance) %>%
  mutate(
    percent = n / sum(n))

abx_detection_feces_mom_plot <- 
  ggplot(abx_mom_summary, aes(x = "Concordance", y = percent, fill = Concordance)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#AE2012", "No"  = "#cccccb")) +
  labs(title = "Feces ABX Detection", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "feces/figures/abx_detection_feces_mom_plot.svg", plot = abx_detection_feces_mom_plot, device = "svg", width = 1.2, height = 2.2, dpi = "retina")

summary_pid <- data_sample_mom_abx2_long %>%
  filter(Concordance == "Yes") %>%  
  distinct(pid, Category) %>%
  count(Category)




################
### Infant ###
#############

data_sample_infant_abx <- data_sample_filtered %>% 
  left_join(metadata_metabolomics %>% select(filename, group, source), by = "filename") %>%
  dplyr::filter(source == "Infant") %>%  
  dplyr::filter(group == "ABX Exposed") %>% 
  select(-group, -source)

data_sample_infant_abx2 <- data_sample_infant_abx %>% 
  select(filename, any_of(c(annotated_abx$X.Scan.)))

data_sample_infant_abx2_long <- data_sample_infant_abx2 %>% 
  pivot_longer(-filename, names_to = "Feature", values_to = "PeakArea") %>%
  filter(PeakArea > 100000) %>% 
  left_join(annotated_abx, by = c("Feature" = "X.Scan.")) %>% 
  left_join(metadata_metabolomics %>% 
              select(filename, pid, group, antibiotic_name), by = "filename") %>%
  arrange(pid, filename) %>% 
  mutate(
    antibiotic_name = recode(
      antibiotic_name,
      "Amoxicillin_clavulanate" = "Amoxicillin"
    )
  )

data_sample_infant_abx2_long <- data_sample_infant_abx2_long[, c("pid", "filename", "group", "antibiotic_name", "Feature", "Compound_Name",
                                                           "PeakArea", "LibraryName", "MQScore")] 

data_sample_infant_abx2_long <- data_sample_infant_abx2_long %>%
  mutate(
    Compound_Name_new = case_when(
      str_detect(Compound_Name, regex("moxici", ignore_case = TRUE)) ~ "Amoxicillin",
      str_detect(Compound_Name, regex("amoxac", ignore_case = TRUE)) ~ "Amoxicillin",
      str_detect(Compound_Name, regex("zithrom", ignore_case = TRUE)) ~ "Azithromycin",
      str_detect(Compound_Name, regex("rimethopri", ignore_case = TRUE)) ~ "Sulfamethoxazole_trimethoprim",
      str_detect(Compound_Name, regex("lindamyci", ignore_case = TRUE)) ~ "Clindamycin",
      str_detect(Compound_Name, regex("larithromyc", ignore_case = TRUE)) ~ "Azithromycin",
      TRUE ~ Compound_Name
    )
  ) %>% mutate(
    Compound_Name_new = case_when(
      Feature == 12588 ~ "Amoxicillin",
      Feature == 16703 ~ "Amoxicillin",
      Feature == 8047 ~ "Amoxicillin",
      Feature == 16707 ~ "Amoxicillin",
      Feature == 8071 ~ "Amoxicillin",
      TRUE ~ Compound_Name_new)) %>%
  mutate(
        Concordance = if_else(Compound_Name_new == antibiotic_name, "Yes", "No")) %>% 
  dplyr::filter(!Feature == "22845") %>% 
  mutate(
    Category = case_when(
      str_detect(Compound_Name, "related spectra of") ~ "Metabolite",
      Feature %in% c(
        12588, 16703, 8047, 16707, 8071, 10558, 15716,
        15886, 16838, 19095, 20762, 25355, 26844, 9806
      ) ~ "Metabolite",
      TRUE ~ "Parent"
    )
  ) 


infant_abx_unique <- data_sample_infant_abx2_long %>% 
  dplyr::filter(Concordance == "Yes") %>%
  dplyr::distinct(pid, .keep_all = T) %>% 
  dplyr::select(pid, Concordance)

all_ids_abx_infant <- metadata_metabolomics %>% 
  dplyr::filter(source == "Infant") %>%  
  dplyr::filter(group == "ABX Exposed") %>% 
  distinct(pid, .keep_all = T) 

infant_noabx_unique <- all_ids_abx_infant %>%
  anti_join(infant_abx_unique, by = "pid") %>%
  transmute(pid, Concordance = "No")

infant_abx_all <- rbind(infant_abx_unique, infant_noabx_unique)

abx_infant_summary <- infant_abx_all %>%
  count(Concordance) %>%
  mutate(
    percent = n / sum(n))

abx_detection_feces_infant_plot <- 
  ggplot(abx_infant_summary, aes(x = "Concordance", y = percent, fill = Concordance)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#0c5667", "No"  = "#cccccb")) +
  labs(title = "Feces ABX Detection", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "feces/figures/abx_detection_feces_infant_plot.svg", plot = abx_detection_feces_infant_plot, device = "svg", width = 1.2, height = 2.2, dpi = "retina")

summary_pid <- data_sample_infant_abx2_long %>%
  filter(Concordance == "Yes") %>%  
  distinct(pid, Category) %>%
  count(Category)

