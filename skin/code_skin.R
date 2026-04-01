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
library(emmeans)

##### SKIN #####

# Read in data
feature_table <- read_csv("data/gnps_quant.csv")
colnames(feature_table)[3] <- "RT"
sequence_skin <- read_csv("data/skin_sequence.csv")

annotations <- read.delim("data/skin_annotations.tsv")
annotations$X.Scan. <- as.character(annotations$X.Scan.)

annotations_carnitines <- read.delim("data/skin_annotations_carnitines.tsv") 
annotations_carnitines$X.Scan. <- as.character(annotations_carnitines$X.Scan.)

annotations_drugs <- read.delim("data/skin_annotations_druglib.tsv")
annotations_drugs$X.Scan. <- as.character(annotations_drugs$X.Scan.)

annotations_synthesis_filtered <- read.delim("data/skin_annotations_synthesis_filtered.tsv")
annotations_synthesis_filtered$X.Scan. <- as.character(annotations_synthesis_filtered$X.Scan.)

annotations_comb <- bind_rows(annotations, annotations_drugs, annotations_carnitines,
                              annotations_synthesis_filtered) %>%
  distinct(X.Scan., .keep_all = TRUE)

info_feature_skin <- feature_table %>% dplyr::select(1:3,7)
colnames(info_feature_skin) <- c("Feature", "mz", "RT", "Corr_ID")
info_feature_skin$Feature <- as.character(info_feature_skin$Feature)

info_feature_complete_skin <- info_feature_skin %>% 
  left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  dplyr::select(1:4,18,24) %>% 
  dplyr::filter(RT >= 0.20 & RT <= 9) 


##### MASSQL POST VALIDATION #####

BA_Nacyl_query <- read.delim("data/massql_skin_BA_2percent_Nacyl.tsv")
names(BA_Nacyl_query)[names(BA_Nacyl_query) == "X.Scan."] <- "Feature"
BA_Nacyl_query_filter <- BA_Nacyl_query %>% 
  dplyr::filter(str_detect(pattern = "Did not pass", query_validation)) %>% 
  dplyr::filter(str_detect(LibraryName,
                           "GNPS-BILE-ACID-MODIFICATIONS|GNPS-N-ACYL-LIPIDS-MASSQL|GNPS-MASSQL-BILE-ACID-ISOMER.mgf"))

carnitine_query <- read.delim("data/massql_skin_carnitines.tsv")
names(carnitine_query)[names(carnitine_query) == "X.Scan."] <- "Feature"
carnitine_query_filter <- carnitine_query %>% 
  dplyr::filter(str_detect(pattern = "Did not pass", query_validation)) %>% 
  dplyr::filter(str_detect(pattern = "Carnitines_library_2025_testing_V2_MassQL_only.mgf", LibraryName))

info_feature_complete_filter <- info_feature_complete_skin %>%
  mutate(Compound_Name = if_else(
    Feature %in% BA_Nacyl_query_filter$Feature | Feature %in% carnitine_query_filter$Feature,
    NA_character_, Compound_Name)) 


# Data table
data <- feature_table %>% 
  dplyr::filter(RT >= 0.20 & RT <= 9) %>%
  column_to_rownames("row ID") %>% dplyr::select(contains("Peak")) %>% 
  t() %>% as.data.frame() %>% rownames_to_column("sampleID") 

data$sampleID <- gsub(".mzML Peak area", "", data$sampleID)
  
data_2 <- data %>%
  mutate(sampleID = if_else(
    str_detect(sampleID, "2[2-5]SKN\\d+-M\\d"),
    str_extract(sampleID, "2[2-5]SKN\\d+-M\\d"),
    sampleID))

sequence_skin_2 <- sequence_skin %>% 
  mutate(sampleID = if_else(
    str_detect(sampleID, "2[2-5]SKN\\d+-M\\d"),
    str_extract(sampleID, "2[2-5]SKN\\d+-M\\d"),
    sampleID))

data_2$sampleID <- sub(".*?(\\d+SKN)-(.*)", "\\1\\2", data_2$sampleID)

#  Read Metadata
metadata <- read_csv("data/metadata_skin.csv") %>% 
  mutate(date_of_skin_collection = as.Date(date_of_skin_collection, format = "%d/%m/%y"))


# Discard first blanks and pools used for conditioning and blanks post-run
data_final <- data_2 %>% 
  dplyr::filter(!(sampleID %in% c("Blank_0", "sixmix_0", "pool_qc_MPRINT_skin_0", "Blank_1", "Blank_2",
                                  "pool_qc_MPRINT_skin_1", "pool_qc_MPRINT_skin_2", "pool_qc_MPRINT_skin_3")))

# Have one duplicated sample
any(duplicated(data_final$sampleID))
data_final$sampleID[duplicated(data_final$sampleID)]

# Remove 24SKN8172-M1
data_final <- data_final %>%
  filter(!sampleID == "24SKN8172-M1")

# Investigate total peak area
data_TIC <- data.frame(TIC = rowSums(data_final %>% column_to_rownames("sampleID"))) %>% 
  rownames_to_column("sampleID") %>% left_join(sequence_skin_2, by = "sampleID") #%>% 
#dplyr::filter(!TIC <= 1e9)

metadata_metabolomics <- metadata %>%
  dplyr::left_join(data_TIC %>% dplyr::select(-Order))

data_TIC %>% ggscatter("Order", "TIC", add = "reg.line", label = "sampleID") +
  stat_cor() #+ ylim(0, 2.5e10) 
# some samples have high TIC; 23SKN6681-M2, 24SKN8253-M2, 24SKN8246-M2, 22SKN6875-M2, 24SKN8314-M2, 24SKN8224-M2, 24SKN8161-M1

# Look at samples only
data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", sampleID))) %>%
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() + ylim(0, 3.2e9)  # possibly 7 outliers with very high TIC

# Check Blank, QCpool and QCmix
data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", sampleID)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() + ylim(0, 1.0e9)

data_TIC %>% dplyr::filter(str_detect(pattern = "sixmix", sampleID)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() + ylim(0, 5.0e8)

data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", sampleID)) %>% 
  ggscatter("Order", "TIC", add = "reg.line") +
  stat_cor() #+ ylim(0, 1.3e9)


# Check sample type
sample_tic <- data_TIC %>% dplyr::filter(!(str_detect(pattern = "Blank|sixmix|pool_qc", sampleID))) %>% summarise(mean(TIC))
pool_tic <- data_TIC %>% dplyr::filter(str_detect(pattern = "pool_qc", sampleID)) %>% summarise(mean(TIC))
blank_tic <- data_TIC %>% dplyr::filter(str_detect(pattern = "Blank", sampleID)) %>% summarise(mean(TIC))

# Ratios
ratio_tic_pb <- pool_tic/sample_tic 
ratio_tic_sb <- sample_tic/blank_tic


# Check internal standard and remove sample where there was a shift
fbmn_IS <- annotations_comb %>% dplyr::filter(str_detect(Compound_Name, regex("sulf", ignore_case = TRUE))) %>% 
  distinct(X.Scan., .keep_all = TRUE) %>% dplyr::filter(Organism != "BILELIB19")

# Extract IS feature from the table
table_IS <- data_final %>% column_to_rownames("sampleID") %>% t() %>% as.data.frame() %>% rownames_to_column("ID") %>% 
  dplyr::filter(ID %in% fbmn_IS$X.Scan.) %>% column_to_rownames("ID") %>% t() %>% as.data.frame() %>% 
  rownames_to_column("filename") %>% dplyr::filter(!(str_detect(filename, pattern = "Blank|sixmix|pool_qc"))) %>%
  left_join(sequence_skin_2, by = c("filename" = "sampleID")) %>% 
  dplyr::select(filename, `35388`, Order) 

colnames(table_IS)[2] <- "sulfadimethoxine"

table_IS %>% ggscatter(x = "Order", y = "sulfadimethoxine", add = c("reg.line")) +
  stat_cor() 

table_IS %>% ggbarplot(x = "Order", y = "sulfadimethoxine", xlab = "Order", 
                       ylab = "Peak Area sulfadimethoxine", title = "Internal Standard Acquisition") +
  geom_hline(yintercept = mean(table_IS$sulfadimethoxine, na.rm = TRUE), linetype = "dashed", color = "blue")

cv_is <- sd(table_IS$sulfadimethoxine)/mean(table_IS$sulfadimethoxine)
# CV is 25%

# Check features per sample type
data_blank <- data_final %>% dplyr::filter(str_detect(pattern = "Blank", sampleID))
data_pool <- data_final %>% dplyr::filter(str_detect(pattern = "pool_qc", sampleID))
data_sixmix <- data_final %>% dplyr::filter(str_detect(pattern = "sixmix", sampleID))

# Blanks
blanks_feature_info <- data.frame(Feature = colnames(data_blank)[-1],
                                  Mean_blank = data_blank %>% column_to_rownames("sampleID") %>% colMeans(), 
                                  SD_blank =  data_blank %>% column_to_rownames("sampleID") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_blank = SD_blank/Mean_blank) %>% left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature_complete_filter) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_blank, SD_blank, CV_blank) %>% 
  dplyr::filter(Mean_blank > 0) %>% arrange(desc(Mean_blank))


# QCpool
pools_feature_info <- data.frame(Feature = colnames(data_pool)[-1],
                                 Mean_pool = data_pool %>% column_to_rownames("sampleID") %>% colMeans(), 
                                 SD_pool =  data_pool %>% column_to_rownames("sampleID") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_pool = SD_pool/Mean_pool) %>% left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature_complete_filter) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_pool, SD_pool, CV_pool) %>% 
  dplyr::filter(Mean_pool > 0) %>% arrange(desc(Mean_pool))

# QCmix
sixmix_feature_info <- data.frame(Feature = colnames(data_sixmix)[-1],
                                  Mean_sixmix = data_sixmix %>% column_to_rownames("sampleID") %>% colMeans(), 
                                  SD_sixmix = data_sixmix %>% column_to_rownames("sampleID") %>% apply(2, sd)) %>%
  dplyr::mutate(CV_sixmix = SD_sixmix/Mean_sixmix) %>% left_join(annotations_comb, by = c("Feature" = "X.Scan.")) %>% 
  left_join(info_feature_complete_filter) %>% dplyr::select(Feature, mz, RT, Compound_Name, SpectrumID, 
                                            Precursor_MZ, Mean_sixmix, SD_sixmix, CV_sixmix) %>% 
  dplyr::filter(Mean_sixmix > 0) %>% arrange(desc(Mean_sixmix))


# Features to be removed Pools/Blank < 5
feature_to_remove <- blanks_feature_info %>% left_join(pools_feature_info) %>%
  dplyr::filter(Mean_blank > 0) %>% 
  dplyr::mutate(Pool_Blank = Mean_pool/Mean_blank) %>% 
  dplyr::filter(Pool_Blank < 5 | is.na(Pool_Blank))

# Data with blank removal
data_clean <- data_final %>% dplyr::select(-c(feature_to_remove$Feature)) %>%
  column_to_rownames("sampleID") %>%
  select_if(~sum(.) != 0) %>% rownames_to_column("sampleID")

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
                           column_to_rownames("sampleID"), ncomp = 2, center = TRUE, scale = TRUE)
PCA_raw_scores <- data.frame(PCA_raw$variates$X) %>% rownames_to_column("sampleID") %>% left_join(metadata_metabolomics)

i <- "group"

PCA_raw_plot <- PCA_raw_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Skin Metabolome", i, sep = " "),
            xlab = paste("PC1 (", round(PCA_raw$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_raw$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_raw_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()

# Keep sample only
data_sample <- data_clean2 %>% 
  dplyr::filter(!(str_detect(pattern = "six|Blank|pool_qc", sampleID))) %>%
  left_join(metadata_metabolomics %>% select(sampleID, TIC)) %>% 
  filter(!(TIC > 3000000000 | TIC < 200000000)) %>% # Remove outliers
  select(-TIC)

# PCA raw data - sample only
PCA_raw <- mixOmics::pca(data_sample %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))) %>%
                           column_to_rownames("sampleID"), ncomp = 2, center = TRUE, scale = TRUE)
PCA_raw_scores <- data.frame(PCA_raw$variates$X) %>% rownames_to_column("sampleID") %>% left_join(metadata_metabolomics)

i <- "group"

PCA_raw_plot <- PCA_raw_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Skin Metabolome", i, sep = " "),
            xlab = paste("PC1 (", round(PCA_raw$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_raw$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_raw_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed()


# RCLR transformation
data_final_clr <- decostand(data_sample %>% column_to_rownames("sampleID"), method = "rclr")

# PCA
PCA_whole <- mixOmics::pca(data_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                           ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores <- data.frame(PCA_whole$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics)

i <- "group"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Skin"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4)) + coord_fixed() 

i <- "date_of_skin_collection"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Skin"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") + #coord_fixed() +
  scale_color_viridis_c(
    option = "viridis",
    name   = "Collection date",
    labels = function(x) format(as.Date(x, origin = "1970-01-01"), "%Y-%m"))

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores$date_of_skin_collection)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + source + date_of_skin_collection, PCA_whole_scores, 
                     na.action = na.omit, by = "terms")

#ggsave(filename = "skin/figures/PCA_plot_collection_time_skin.svg", plot = PCA_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# There is a separation based on sample collection time
# Find features that drive separation between the two clusters

m <- 1.9
b <- 39

PCA_whole_scores_2 <- PCA_whole_scores %>%
  mutate(Cluster = factor(ifelse(PC2 > m * PC1 + b, "Cluster1", "Cluster2"), levels = c("Cluster1", "Cluster2"))) %>% 
  select(sampleID, Cluster) 

metadata_metabolomics_2 <- metadata_metabolomics %>% 
  left_join(PCA_whole_scores_2) 

# CHECK THAT CLUSTERS WERE SPLIT AS WANTED

PCA_whole_scores <- data.frame(PCA_whole$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics_2) 

i <- "Cluster"

PCA_plot <- PCA_whole_scores %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Skin"),
            xlab = paste("PC1 (", round(PCA_whole$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none")

PLSDA_cluster <- mixOmics::plsda(data_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                 PCA_whole_scores$Cluster, ncomp = 2, scale = TRUE)
PLSDA_cluster_scores <- data.frame(PLSDA_cluster$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics_2)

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

#ggsave(filename = "skin/figures/PLS-DA_plot_collection_time_skin.svg", plot = PLSDA_cluster_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


Loadings_group <- plotLoadings(PLSDA_cluster, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#perf_plsda_group <- perf(PLSDA_cluster, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.0068

# Extract VIPs
VIPs_group_cluster <- as.data.frame(mixOmics::vip(PLSDA_cluster))
VIPs_group_cluster_filter <- dplyr::filter(VIPs_group_cluster, VIPs_group_cluster$comp1 > 1)
VIPs_group_cluster_filter$ID <- rownames(VIPs_group_cluster_filter)
VIPs_group_cluster_select <- VIPs_group_cluster_filter %>% dplyr::select(ID, comp1)
VIPs_group_cluster_Load <- VIPs_group_cluster_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1)) %>% 
  dplyr::filter(is.na(Compound_Name))


# Remove all features associated with Sample Collection Time
data_sample_filtered <- data_sample %>%
  column_to_rownames("sampleID") %>%
  select(-all_of(VIPs_group_cluster_Load$ID)) %>%
  rownames_to_column("sampleID")


### See what it looks like
# RCLR transformation
data_final_clr_filtered <- decostand(data_sample_filtered %>% column_to_rownames("sampleID"), method = "rclr")

# PCA
PCA_whole_filtered <- mixOmics::pca(data_final_clr_filtered %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                    ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_filtered <- data.frame(PCA_whole_filtered$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics)

i <- "date_of_skin_collection"

PCA_plot <- PCA_whole_scores_filtered %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.6,
            title = paste("PCA - Skin"),
            xlab = paste("PC1 (", round(PCA_whole_filtered$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_filtered$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  theme(plot.title = element_text(size = 10), axis.title = element_text(size = 8),
        axis.text = element_text(size = 4), legend.position = "none") + #coord_fixed() +
  scale_color_viridis_c(
    option = "viridis",
    name   = "Collection date",
    labels = function(x) format(as.Date(x, origin = "1970-01-01"), "%Y-%m"))

#ggsave(filename = "skin/figures/PCA_plot_collection_time_skin_filtered.svg", plot = PCA_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_filtered, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_filtered$date_of_skin_collection)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + source + date_of_skin_collection, PCA_whole_scores_filtered, 
                     na.action = na.omit, by = "terms")
# PCA plot looks a lot better but still a significant effect of sample collection time


###########################################################################
### Create a clean data file without the features that are antibiotics ###
#########################################################################

annotated_abx <- annotations_comb %>%
  filter(str_detect(Compound_Name, "Amoxicillin|lindamycin|trimethoprim|Cefalexin|zithromycin|nitrofurantoin|Doxycycline|ampicillin|mycin|AmoxacillinNa")) %>% 
  select(X.Scan., Compound_Name, LibraryName, MQScore) 

data_sample_final <- data_sample_filtered %>% 
  select(-any_of(c(annotated_abx$X.Scan.)))

# CLR transformation
data_sample_final_clr <- decostand(data_sample_final %>% column_to_rownames("sampleID"), method = "rclr")



####################################################### 
##### COMPARE SKIN METABOLOME MOTHER AND INFANT #####
#####################################################

# PCA
PCA_whole_source <- mixOmics::pca(data_sample_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                  ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_source <- data.frame(PCA_whole_source$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics)

i <- "source"

PCA_plot_skin_source <- PCA_whole_scores_source %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Skin Metabolome source"),
            xlab = paste("PC1 (", round(PCA_whole_source$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_source$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_source %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("Mom" = "#9B2226", "Infant" = "#002C3D")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed() 
#ggsave(filename = "skin/figures/PCA_plot_skin_source.svg", plot = PCA_plot_skin_source, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


# PERMANOVA
dist_metabolites <- vegdist(data_sample_final_clr, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_source$source)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ source + subject_id + sample_timepoint, 
                     PCA_whole_scores_source, na.action = na.omit, by = "terms")
# Clear effect of source


# PLS-DA
PLSDA_source <- mixOmics::plsda(data_sample_final_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                PCA_whole_scores_source$source, ncomp = 2, scale = TRUE)
PLSDA_source_scores <- data.frame(PLSDA_source$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics)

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
# BER = 0.007

# Extract VIPs
VIPs_group_source <- as.data.frame(mixOmics::vip(PLSDA_source))
VIPs_group_source_filter <- dplyr::filter(VIPs_group_source, VIPs_group_source$comp1 > 1)
VIPs_group_source_filter$ID <- rownames(VIPs_group_source_filter)
VIPs_group_source_select <- VIPs_group_source_filter %>% dplyr::select(ID, comp1)
VIPs_group_source_Load <- VIPs_group_source_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1)) #%>% 
  #dplyr::filter(GroupContrib=="Infant")
#write.csv(VIPs_group_source_Load, "skin/vip/VIPs_group_source_Load.csv")

VIPs_group_source_Load_annotated <- VIPs_group_source_Load %>% 
  dplyr::filter(!is.na(Compound_Name))


### Look at ratio of top 100 discriminant features
VIPs_group_source_Load_mother <- VIPs_group_source_Load %>% dplyr::filter(GroupContrib == "Mom") %>% head(100)
VIPs_group_source_Load_infant <- VIPs_group_source_Load %>% dplyr::filter(GroupContrib == "Infant") %>% head(100)

data_source_ratio <- data_sample_final %>%
  dplyr::select("sampleID", VIPs_group_source_Load_mother$ID, VIPs_group_source_Load_infant$ID) %>%
  dplyr::mutate(mom = rowSums(select(., VIPs_group_source_Load_mother$ID))) %>%
  dplyr::mutate(infant = rowSums(select(., VIPs_group_source_Load_infant$ID))) %>%
  dplyr::mutate(Ratio = log(infant/mom + 1)) %>%
  left_join(metadata_metabolomics)

# Plot ratio
plot_data_source_ratio <- data_source_ratio %>% 
  ggboxplot(x = "source", y = "Ratio", add = "jitter", 
            add.params = list(color = "source", alpha = 0.6), color = "source", 
            xlab = "Source",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("Mom" = "#9B2226", "Infant" = "#002C3D")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "skin/figures/plot_data_source_ratio.svg", plot = plot_data_source_ratio, device = "svg", width = 1, height = 2.5, dpi = "retina")

model <- data_source_ratio %>% 
  lmer(formula = Ratio ~ source + sample_timepoint + (1|subject_id))
summary(model)
anova(model)




###############################################################
### LOOK AT THE EFFECT OF ABX ###
###############################################################


###############
### MOTHER ###
###############
data_sample_mom <- data_sample_final %>% 
  left_join(metadata_metabolomics %>% select(sampleID, source), by = "sampleID") %>% 
  dplyr::filter(source == "Mom") %>% 
  select(-source)

# CLR transformation
data_final_clr_mom <- decostand(data_sample_mom %>% column_to_rownames("sampleID"), method = "rclr")

# PCA
PCA_whole_mom <- mixOmics::pca(data_final_clr_mom %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                               ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom <- data.frame(PCA_whole_mom$variates$X) %>% rownames_to_column("sampleID") %>% 
  left_join(metadata_metabolomics, by = "sampleID")

i <- "sample_timepoint"

PCA_plot <- PCA_whole_scores_mom %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Skin Metabolome Mom"),
            xlab = paste("PC1 (", round(PCA_whole_mom$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("PC2 (", round(PCA_whole_mom$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            ggtheme = theme_classic()) +
  geom_point(data = PCA_whole_scores_mom %>% group_by((!!sym(i))) %>% 
               summarise_at(vars(matches("PC")), mean), aes(PC1, PC2, color = (!!sym(i))), size = 4, shape = 8) +
  scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) + 
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

#ggsave(filename = "skin/figures/PCA_plot_skin_mom.svg", plot = PCA_plot, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_mom, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_mom$sample_timepoint)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ sample_timepoint + maternal_age + bmi_mother_at_collection +
                       ethnicity + household_income + date_of_skin_collection + pid, 
                     PCA_whole_scores_mom, na.action = na.omit, by = "terms")

##############################
### Mother ABX vs Baseline ###
##############################
data_sample_mom_base_abx <- data_sample_mom %>% 
  left_join(metadata_metabolomics %>% select(sampleID, sample_timepoint), by = "sampleID") %>% 
  dplyr::filter(!sample_timepoint == "No ABX") %>% 
  select(-sample_timepoint)

# CLR transformation
data_sample_mom_base_abx_clr <- decostand(data_sample_mom_base_abx %>% column_to_rownames("sampleID"), method = "rclr")

PCA_whole_mom_base_abx <- mixOmics::pca(data_sample_mom_base_abx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                        ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom_base_abx <- data.frame(PCA_whole_mom_base_abx$variates$X) %>% rownames_to_column("sampleID") %>% 
  left_join(metadata_metabolomics, by = "sampleID")

i <- "sample_timepoint"

PCA_plot <- PCA_whole_scores_mom_base_abx %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Skin ABX vs Baseline"),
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
                                      PCA_whole_scores_mom_base_abx$sample_timepoint, ncomp = 2, scale = TRUE)

PLSDA_mom_base_abx_scores <- data.frame(PLSDA_mom_base_abx$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics) 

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
# BER = 0.48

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
  left_join(metadata_metabolomics %>% select(sampleID, sample_timepoint), by = "sampleID") %>% 
  dplyr::filter(!sample_timepoint == "Baseline") %>% 
  select(-sample_timepoint)

# CLR transformation
data_sample_mom_abx_noabx_clr <- decostand(data_sample_mom_abx_noabx %>% column_to_rownames("sampleID"), method = "rclr")

# PCA
PCA_whole_mom_abx_noabx <- mixOmics::pca(data_sample_mom_abx_noabx_clr %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                         ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_mom_abx_noabx <- data.frame(PCA_whole_mom_abx_noabx$variates$X) %>% rownames_to_column("sampleID") %>% 
  left_join(metadata_metabolomics, by = "sampleID")

i <- "sample_timepoint"

PCA_plot <- PCA_whole_scores_mom_abx_noabx %>%
  ggscatter(x = "PC1", y = "PC2", color = i, alpha = 0.5,
            title = paste("PCA - Skin Abx vs No ABX"),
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
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics) 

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
# BER = 0.43

# Extract VIPs
VIPs_mom_abx_noabx <- as.data.frame(mixOmics::vip(PLSDA_mom_abx_noabx))
VIPs_mom_abx_noabx_filter <- dplyr::filter(VIPs_mom_abx_noabx, VIPs_mom_abx_noabx$comp1 > 1)
VIPs_mom_abx_noabx_filter$ID <- rownames(VIPs_mom_abx_noabx_filter)
VIPs_mom_abx_noabx_select <- VIPs_mom_abx_noabx_filter %>% dplyr::select(ID, comp1)
VIPs_mom_abx_noabx_Load <- VIPs_mom_abx_noabx_select %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1))

VIPs_abx_combined_mom <- VIPs_mom_base_abx_Load %>%
  full_join(VIPs_mom_abx_noabx_Load, by = "ID") %>%
  dplyr::mutate(Concordance = case_when(GroupContrib.x == "ABX" & GroupContrib.y == "ABX" ~ "Yes_ABX_up",
                                        GroupContrib.x == "Baseline" & GroupContrib.y == "No ABX" ~ "Yes_ABX_down",
                                        TRUE ~ "No")) %>%
  dplyr::mutate(VIP_mean = rowMeans(data.frame(comp1.x, comp1.y), na.rm = TRUE)) %>%
  dplyr::filter(str_detect(pattern = "Yes", Concordance)) %>% arrange(desc(VIP_mean)) %>%
  dplyr::select(1,3,4,5,7,16,17) #%>% 
  #dplyr::filter(Concordance == "Yes_ABX_up")
#write_csv(x = VIPs_abx_combined_mom, file = "skin/vip/VIPs_abx_combined_mom.csv")

VIPs_abx_combined_mom_annotated <- VIPs_abx_combined_mom %>% 
  dplyr::filter(!is.na(Compound_Name.x))


### Look at ratio of top 100 discriminant features
VIPs_group_interv_Load_mom_abx <- VIPs_abx_combined_mom %>% dplyr::filter(Concordance == "Yes_ABX_up") %>% head(100)
VIPs_group_interv_Load_mom_noabx <- VIPs_abx_combined_mom %>% dplyr::filter(Concordance == "Yes_ABX_down") %>% head(100)

data_mom_ratio_abx <- data_sample_mom %>%
  dplyr::select("sampleID", VIPs_group_interv_Load_mom_abx$ID, VIPs_group_interv_Load_mom_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_group_interv_Load_mom_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_group_interv_Load_mom_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_metabolomics)

# Plot ratio
plot_data_mom_ratio_abx <- data_mom_ratio_abx %>% 
  mutate(sample_timepoint = factor(
    sample_timepoint, levels = c("Baseline", "No ABX", "ABX"))) %>%
  ggboxplot(x = "sample_timepoint", y = "Ratio", add = "jitter", 
            add.params = list(color = "sample_timepoint", alpha = 0.6), color = "sample_timepoint", 
            xlab = "Group - mother",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "skin/figures/plot_data_mom_ratio_abx.svg", plot = plot_data_mom_ratio_abx, device = "svg", width = 1.8, height = 2.5, dpi = "retina")

model_mom_abx_skin <- data_mom_ratio_abx %>% 
  lmer(formula = Ratio ~ sample_timepoint + maternal_age + bmi_mother_at_collection +
         ethnicity + household_income + date_of_skin_collection + (1|pid))
summary(model_mom_abx_skin)

emms_lmm_mom_abx_skin <- emmeans::emmeans(model_mom_abx_skin, ~ sample_timepoint)
contrast_lmm_mom_abx_skin <- pairs(emms_lmm_mom_abx_skin, adjust = "tukey")
contrast_mom_abx_skin <- as.data.frame(contrast_lmm_mom_abx_skin)
print(contrast_mom_abx_skin[contrast_mom_abx_skin$contrast == "ABX - Baseline", "p.value"])
print(contrast_mom_abx_skin[contrast_mom_abx_skin$contrast == "ABX - No ABX", "p.value"])
print(contrast_mom_abx_skin[contrast_mom_abx_skin$contrast == "Baseline - No ABX", "p.value"])




###############
### INFANT ###
###############


#### Next look at the infant
data_sample_filtered_interv_infant <- data_sample_final %>% 
  left_join(metadata_metabolomics %>% select(sampleID, group, source), by = "sampleID") %>% 
  dplyr::filter(group %in% c("ABX Exposed", "BF, No ABX")) %>% 
  dplyr::filter(source == "Infant") %>% 
  select(-group, -source)

# CLR transformation
data_final_clr_interv_infant <- decostand(data_sample_filtered_interv_infant %>% column_to_rownames("sampleID"), method = "rclr")

# PCA
PCA_whole_interv_infant <- mixOmics::pca(data_final_clr_interv_infant %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                         ncomp = 2, center = TRUE, scale = TRUE)
PCA_whole_scores_interv_infant <- data.frame(PCA_whole_interv_infant$variates$X) %>% rownames_to_column("sampleID") %>% 
  left_join(metadata_metabolomics, by = "sampleID")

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

#ggsave(filename = "skin/figures/PCA_plot_infant_skin.svg", plot = PCA_plot_infant, device = "svg", width = 2.5, height = 2.5, dpi = "retina")

# PERMANOVA
dist_metabolites <- vegdist(data_final_clr_interv_infant, method = "euclidean")
disper_donor <- betadisper(dist_metabolites, PCA_whole_scores_interv_infant$group)
anova(disper_donor)
permanova <- adonis2(dist_metabolites ~ group + child_age + delivery_mode + infant_sex + household_income +
                       exclusive_breastmilk + breastfeeding_freq + date_of_skin_collection + pid, 
                     PCA_whole_scores_interv_infant, na.action = na.omit, by = "terms")

# PLS-DA
PLSDA_infant <- mixOmics::plsda(data_final_clr_interv_infant %>% select_at(vars(-one_of(nearZeroVar(., names = TRUE)))),
                                PCA_whole_scores_interv_infant$group, ncomp = 2, scale = TRUE)

PLSDA_scores_infant <- data.frame(PLSDA_infant$variates$X) %>% 
  rownames_to_column("sampleID") %>% left_join(metadata_metabolomics) 

PLSDA_plot_infant <- PLSDA_scores_infant %>%
  ggscatter(x = "comp1", y = "comp2", color = "group", alpha = 0.5, title = "PLSDA - group",
            xlab = paste("Component 1 (", round(PLSDA_infant$prop_expl_var$X[1]*100, digits = 1),"%)", sep = ""), 
            ylab = paste("Component 2 (", round(PLSDA_infant$prop_expl_var$X[2]*100, digits = 1),"%)", sep = ""),
            legend.title = "Group", ggtheme = theme_classic()) +
  geom_point(data = PLSDA_scores_infant %>% group_by(group) %>% 
               summarise_at(vars(matches("comp")), mean), aes(comp1, comp2, color = group), size = 3, shape = 8) +
  scale_color_manual(values = c("ABX Exposed" = "#005566", "BF, No ABX" = "#0CBDC0")) +
  theme(plot.title = element_text(size = 8),axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") #+ coord_fixed()

#ggsave(filename = "feces/figures/PLSDA_interv_plot_infant.svg", plot = PLSDA_interv_plot_infant, device = "svg", width = 2.5, height = 2.5, dpi = "retina")


Loadings_group <- plotLoadings(PLSDA_infant, plot = FALSE, contrib = "max") 
Loadings_group <- Loadings_group$X %>%
  rownames_to_column() %>% dplyr::select(rowname, GroupContrib)

#perf_plsda_group <- perf(PLSDA_infant, validation = "Mfold", folds = 4, nrepeat = 99, progressBar = TRUE) 
#plot(perf_plsda_group, legend = TRUE)
# BER = 0.47

# Extract VIPs
VIPs_group_infant <- as.data.frame(mixOmics::vip(PLSDA_infant))
VIPs_group_filter_infant <- dplyr::filter(VIPs_group_infant, VIPs_group_infant$comp1 > 1)
VIPs_group_filter_infant$ID <- rownames(VIPs_group_filter_infant)
VIPs_group_select_infant <- VIPs_group_filter_infant %>% dplyr::select(ID, comp1)
VIPs_group_Load_infant <- VIPs_group_select_infant %>% 
  left_join(Loadings_group, by = c("ID" = "rowname")) %>% 
  left_join(info_feature_complete_filter, by = c("ID" = "Feature")) %>% arrange(desc(comp1)) #%>% 
  #dplyr::filter(GroupContrib=="BF, No ABX")
#write.csv(VIPs_group_Load_infant, "skin/vip/VIPs_group_Load_infant_ABX.csv")

VIPs_group_Load_infant_annotated <- VIPs_group_Load_infant %>% 
  dplyr::filter(!is.na(Compound_Name))

### Look at ratio of top 100 discriminant features
VIPs_group_Load_infant_abx <- VIPs_group_Load_infant %>% dplyr::filter(GroupContrib == "ABX Exposed") %>% head(100)
VIPs_group_Load_infant_noabx <- VIPs_group_Load_infant %>% dplyr::filter(GroupContrib == "BF, No ABX") %>% head(100)

data_infant_ratio <- data_sample_filtered_interv_infant %>%
  dplyr::select("sampleID", VIPs_group_Load_infant_abx$ID, VIPs_group_Load_infant_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_group_Load_infant_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_group_Load_infant_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_metabolomics)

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

#ggsave(filename = "skin/figures/plot_data_infant_ratio_abx.svg", plot = plot_data_infant_ratio_abx, device = "svg", width = 1, height = 2.5, dpi = "retina")

model_infant_abx_skin <- data_infant_ratio %>% 
  lmer(formula = Ratio ~ group + child_age + delivery_mode + infant_sex + household_income +
         exclusive_breastmilk + breastfeeding_freq + date_of_skin_collection + (1|pid))
summary(model_infant_abx_skin)




#######################################
### Check features in common with mom
VIPs_abx_combined_mom_2 <- VIPs_abx_combined_mom %>%
  mutate(GroupContrib.x = if_else(GroupContrib.x == "Baseline", "BF, No ABX", GroupContrib.x)) %>%
  mutate(GroupContrib.x = if_else(GroupContrib.x == "ABX", "ABX Exposed", GroupContrib.x)) %>%
  dplyr::rename(
    GroupContrib  = GroupContrib.x,
    Compound_Name = Compound_Name.x,
    comp1 = VIP_mean
  ) %>% 
  select(-Concordance)


VIPs_combined_source <- VIPs_abx_combined_mom_2 %>%
  inner_join(VIPs_group_Load_infant, by = c("ID", "Compound_Name")) %>%
  dplyr::mutate(Concordance = case_when(GroupContrib.x == "ABX Exposed" & GroupContrib.y == "ABX Exposed" ~ "Yes_ABX_up",
                                        GroupContrib.x == "BF, No ABX" & GroupContrib.y == "BF, No ABX" ~ "Yes_ABX_down",
                                        TRUE ~ "No")) %>%
  dplyr::mutate(VIP_mean = rowMeans(data.frame(comp1.x, comp1.y), na.rm = TRUE)) %>%
  dplyr::filter(str_detect(pattern = "Yes", Concordance)) %>% arrange(desc(VIP_mean)) %>%
  dplyr::select(ID, Compound_Name, mz, RT, Concordance, VIP_mean)
  #dplyr::filter(Concordance == "Yes_ABX_up")


### Look at ratio of the shared features

### Mother
VIPs_combined_mom_abx <- VIPs_combined_source %>% dplyr::filter(Concordance == "Yes_ABX_up") %>% head(100)
VIPs_combined_mom_noabx <- VIPs_combined_source %>% dplyr::filter(Concordance == "Yes_ABX_down") %>% head(100)

data_mom_ratio_combined <- data_sample_mom %>%
  dplyr::select("sampleID", VIPs_combined_mom_abx$ID, VIPs_combined_mom_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_combined_mom_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_combined_mom_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_metabolomics)

# Plot ratio
plot_data_mom_ratio_abx <- data_mom_ratio_combined %>% 
  mutate(sample_timepoint = factor(
    sample_timepoint, levels = c("Baseline", "No ABX", "ABX"))) %>%
  ggboxplot(x = "sample_timepoint", y = "Ratio", add = "jitter", 
            add.params = list(color = "sample_timepoint", alpha = 0.6), color = "black", 
            xlab = "Group - mother",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_y_continuous(limits = c(0, 4)) +
  scale_color_manual(values = c("ABX" = "#AE2012", "No ABX" = "#FFB833", "Baseline" = "#FB590E")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "skin/figures/plot_data_mom_ratio_abx_combined.svg", plot = plot_data_mom_ratio_abx, device = "svg", width = 1.8, height = 2.5, dpi = "retina")

model_mom_combined <- data_mom_ratio_combined %>% 
  lmer(formula = Ratio ~ sample_timepoint + maternal_age + bmi_mother_at_collection +
         ethnicity + household_income + date_of_skin_collection + (1|pid))
summary(model_mom_combined)

emms_lmm_mom_combined <- emmeans::emmeans(model_mom_combined, ~ sample_timepoint)
contrast_lmm_mom_combined <- pairs(emms_lmm_mom_combined, adjust = "tukey")
contrast_mom_combined <- as.data.frame(contrast_lmm_mom_combined)
print(contrast_mom_combined[contrast_mom_combined$contrast == "ABX - Baseline", "p.value"])
print(contrast_mom_combined[contrast_mom_combined$contrast == "ABX - No ABX", "p.value"])
print(contrast_mom_combined[contrast_mom_combined$contrast == "Baseline - No ABX", "p.value"])


### Infant
VIPs_combined_infant_abx <- VIPs_combined_source %>% dplyr::filter(Concordance == "Yes_ABX_up") %>% head(100)
VIPs_combined_infant_noabx <- VIPs_combined_source %>% dplyr::filter(Concordance == "Yes_ABX_down") %>% head(100)

data_infant_ratio_combined <- data_sample_filtered_interv_infant %>%
  dplyr::select("sampleID", VIPs_combined_infant_abx$ID, VIPs_combined_infant_noabx$ID) %>%
  dplyr::mutate(abx = rowSums(select(., VIPs_combined_infant_abx$ID))) %>%
  dplyr::mutate(no_abx = rowSums(select(., VIPs_combined_infant_noabx$ID))) %>%
  dplyr::mutate(Ratio = log(abx/no_abx + 1)) %>%
  left_join(metadata_metabolomics)

# Plot ratio
plot_data_infant_ratio_abx <- data_infant_ratio_combined %>% 
  ggboxplot(x = "group", y = "Ratio", add = "jitter", 
            add.params = list(color = "group", alpha = 0.6), color = "black", 
            xlab = "Group - Infant",
            title = "Differential features from PLS-DA model") +
  stat_compare_means() +
  scale_y_continuous(limits = c(0, 4)) +
  scale_color_manual(values = c("ABX Exposed" = "#005566", "BF, No ABX" = "#0CBDC0")) +
  theme(plot.title = element_text(size = 8), axis.title = element_text(size = 8),
        axis.text = element_text(size = 6), legend.position = "none") 

#ggsave(filename = "skin/figures/plot_data_infant_ratio_abx.svg", plot = plot_data_infant_ratio_abx, device = "svg", width = 1.3, height = 2.5, dpi = "retina")

model <- data_infant_ratio_combined %>% 
  lmer(formula = Ratio ~ group + child_age + delivery_mode + infant_sex + household_income +
         exclusive_breastmilk + breastfeeding_freq + date_of_skin_collection + (1|pid))
summary(model)




################################################
### Create mgf for microbemasst and SIRIUS ###
################################################


# Import full mgf and filter it
#dda <- Spectra("skin/mzmine/gnps.mgf", source = MsBackendMgf())
#dda_ids <- data.frame(ID = dda@backend@spectraData@listData$FEATURE_ID) %>%
#  dplyr::mutate(Interest = ID %in% VIPs_combined_source$ID)
#dda_filtered <- dda[dda_ids$Interest]
#export(dda_filtered, MsBackendMgf(), file = "skin/sirius/VIPs_combined_source.mgf", exportTitle = FALSE)


######################################################
# READ ALL RESULTS (.tsv) OBTAINED WITH microbeMASST #
######################################################
# Output of microbeMASST is too big for GitHub
customized_read_tsv <- function(file){
  read_tsv(file, col_types = cols(.default = "c")) %>%
    mutate(fileName = file)}

microbemasst_output <- list.files(path = "skin/microbemasst/ABXassociated_InfantandMom", full.names = TRUE, pattern = "counts_microbe.tsv") %>% # list all the files
  lapply(customized_read_tsv) %>% 
  reduce(bind_rows) %>% 
  dplyr::select(fileName, Taxaname_file,	Taxaname_alternative,	Taxa_NCBI)

distinct_MM <- microbemasst_output %>% 
  distinct(fileName, .keep_all = T) %>%
  mutate(feature = str_extract(fileName, "(?<=feature__)[0-9]+")) %>% 
  mutate(MM_match = "Yes") %>% 
  select(feature, MM_match)

distinct_MM <- read_csv("data/distinct_MM.csv") # .csv table that can be read to move on with the script

VIPs_combined_source_MM <- VIPs_combined_source %>% 
  left_join(distinct_MM %>% mutate(feature = as.character(feature)), by = c("ID" = "feature")) %>%
  mutate(MM_match = if_else(is.na(MM_match), "No", MM_match)) #%>% 
  #dplyr::filter(MM_match=="Yes")

plot_MM <- VIPs_combined_source_MM %>%
  count(MM_match) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = "All", y = prop, fill = MM_match)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#088743", "No"  = "#cccccb")) +
  labs(title = "Skin microbeMASST match", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "milk/figures/plot_MM.svg", plot = plot_MM, device = "svg", width = 1.2, height = 2.2, dpi = "retina")


###############
### SIRIUS ###
#############

canopus_combined_source <- read.delim("data/canopus_formula_summary.tsv")
canopus_combined_source$mappingFeatureId <- as.character(canopus_combined_source$mappingFeatureId)

VIPs_combined_source_MM_canopus <- VIPs_combined_source_MM %>% 
  left_join(canopus_combined_source, by = c("ID" = "mappingFeatureId")) %>% 
  select(ID, VIP_mean, Concordance, mz, RT, Compound_Name, MM_match, molecularFormula,
         NPC.pathway, NPC.pathway.Probability,
         NPC.superclass, NPC.superclass.Probability, 
         NPC.class, NPC.class.Probability) %>%
  mutate(NPC.class_new = case_when(NPC.class.Probability < 0.7 | is.na(NPC.class.Probability) ~ "Unknown",
                                   TRUE ~ NPC.class))
#write_csv(x = VIPs_combined_source_MM_canopus, file = "skin/vip/VIPs_combined_source_MM_canopus.csv")


VIPs_combined_source_MM_canopus_2 <- VIPs_combined_source_MM_canopus %>% 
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

plot_canopus <- VIPs_combined_source_MM_canopus_2 %>%
  count(NPC.class_new) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes(x = "All", y = prop, fill = NPC.class_new)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  #scale_fill_manual(values = c("Yes" = "#088743", "No"  = "#cccccb")) +
  labs(title = "Skin Canopus match", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "milk/figures/plot_canopus.svg", plot = plot_canopus, device = "svg", width = 1.2, height = 2.2, dpi = "retina")




#################################
### Detection of ABX in skin ###
#################################

data_sample_mom_abx <- data_sample_filtered %>% 
  left_join(metadata_metabolomics %>% select(sampleID, sample_timepoint, source), by = "sampleID") %>%
  dplyr::filter(source == "Mom") %>%  
  dplyr::filter(sample_timepoint == "ABX") %>% 
  select(-sample_timepoint) # n = 43

data_sample_mom_abx2 <- data_sample_mom_abx %>% 
  select(sampleID, any_of(c(annotated_abx$X.Scan.)))

data_sample_mom_abx2_long <- data_sample_mom_abx2 %>% 
  pivot_longer(-sampleID, names_to = "Feature", values_to = "PeakArea") %>%
  filter(PeakArea > 30000) %>% 
  left_join(annotated_abx, by = c("Feature" = "X.Scan.")) %>% 
  left_join(metadata_metabolomics %>% 
              select(sampleID, pid, group, antibiotic), by = "sampleID") %>%
  arrange(pid, sampleID)

data_sample_mom_abx2_long <- data_sample_mom_abx2_long[, c("pid", "sampleID", "group", "antibiotic", "Feature", "Compound_Name",
                                                     "PeakArea", "LibraryName", "MQScore")] 

data_sample_mom_abx2_long <- data_sample_mom_abx2_long %>%
  mutate(
    Compound_Name = case_when(
      Feature == 18289 ~ "Cephalexin",
      Feature == 28805 ~ "Azithromycin",
      Feature == 4910 ~ "Amoxicillin",
      Feature == 4805 ~ "Amoxicillin",
      Feature == 18439 ~ "Sulfamethoxazole_trimethoprim",
      Feature == 29639 ~ "Clindamycin",
      TRUE ~ Compound_Name)) %>% 
  mutate(
    Concordance = if_else(Compound_Name == antibiotic, "Yes", "No")) %>%
  mutate(
    Category = case_when(
      Feature == 4805 ~ "Metabolite", TRUE ~ "Parent"))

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

abx_detection_skin_mom_plot <- 
  ggplot(abx_mom_summary, aes(x = "Concordance", y = percent, fill = Concordance)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#AE2012", "No"  = "#cccccb")) +
  labs(title = "Skin ABX Detection", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "skin/figures/abx_detection_skin_mom_plot.svg", plot = abx_detection_skin_mom_plot, device = "svg", width = 1.2, height = 2.2, dpi = "retina")



###### Infant

data_sample_infant <- data_sample_filtered %>% 
  left_join(metadata_metabolomics %>% select(sampleID, group, source), by = "sampleID") %>%
  dplyr::filter(source == "Infant") %>% 
  dplyr::filter(group == "ABX Exposed") %>% 
  select(-group)

data_sample_infant_abx2 <- data_sample_infant %>% 
  select(sampleID, any_of(c(annotated_abx$X.Scan.)))

data_sample_infant_abx2_long <- data_sample_infant_abx2 %>% 
  pivot_longer(-sampleID, names_to = "Feature", values_to = "PeakArea") %>%
  filter(PeakArea > 30000) %>% 
  left_join(annotated_abx, by = c("Feature" = "X.Scan.")) %>% 
  left_join(metadata_metabolomics %>% 
              select(sampleID, pid, group, antibiotic), by = "sampleID") %>%
  arrange(pid, sampleID)

data_sample_infant_abx2_long <- data_sample_infant_abx2_long[, c("pid", "sampleID", "group", "antibiotic", "Feature", "Compound_Name",
                                                           "PeakArea", "LibraryName", "MQScore")] 

data_sample_infant_abx2_long <- data_sample_infant_abx2_long %>%
  mutate(
    Compound_Name = case_when(
      Feature == 18289 ~ "Cephalexin",
      Feature == 28805 ~ "Azithromycin",
      Feature == 4910 ~ "Amoxicillin",
      Feature == 4805 ~ "Amoxicillin",
      Feature == 18439 ~ "Sulfamethoxazole_trimethoprim",
      Feature == 29639 ~ "Clindamycin",
      TRUE ~ Compound_Name)) %>% 
  mutate(
    Concordance = if_else(Compound_Name == antibiotic, "Yes", "No"))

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

abx_detection_skin_infant_plot <- 
  ggplot(abx_infant_summary, aes(x = "Concordance", y = percent, fill = Concordance)) +
  geom_col(width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Yes" = "#0c5667", "No"  = "#cccccb")) +
  labs(title = "Skin ABX Detection", x = NULL, y = "Percentage") +
  theme_classic() +
  theme(axis.text  = element_text(size = 6),
        axis.title = element_text(size = 6),
        plot.title = element_text(size = 8), legend.position = "none")

#ggsave(filename = "skin/figures/abx_detection_skin_infant_plot.svg", plot = abx_detection_skin_infant_plot, device = "svg", width = 1.2, height = 2.2, dpi = "retina")

