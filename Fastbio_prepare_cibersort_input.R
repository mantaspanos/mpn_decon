# Cibersort requires input in a specific format.
# This script prepares the count matrix to the input compatible to be used by the cibersort webtool.
# Format of the table is :
#    First column is the hugo gene symbol
#    Second column is the enseble ID 
#    Following columns are the sampleIDs
# This scripts translates also the ensemble gene IDs as provided in the original count matrix to Hugo gene symbols and EntrezIDs

#Load packages
library(biomaRt)
library(tidyverse)

#Read the original count matrix 
counts <- read.table("~/Documents/projects/RNAseq/data/RNAseq_counts/counts_filtered_genes_samples_800.txt")
dim(counts)

# rownames(counts) : the rownames contain the names of the genes that we want to 

#This script is used to convert the ENSG to gene symbols 
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
#ensg_ids <- rownames(counts)[1:4]
t <- getBM(attributes = c('hgnc_symbol','ensembl_gene_id'), #'chromosome_name','start_position', 'end_position', 'band'
      filters = 'ensembl_gene_id', 
      values = rownames(counts), 
      mart = ensembl,
      useCache = FALSE)

# Biomart did not return the Symbol Ids for the following entries.
rownames(counts)[!rownames(counts)%in%t$ensembl_gene_id] -> engs_without_hgnc
# number of ENSG that did not return the symbol
length(engs_without_hgnc)

# I will remove them from the matrix since I do not have symbol id
counts[!(rownames(counts) %in% engs_without_hgnc), ] -> counts


counts  <- counts %>% rownames_to_column("ensembl_gene_id") %>% 
  left_join(., t, by=c("ensembl_gene_id")) %>% 
  dplyr::select(-one_of(c('ensembl_gene_id'))) 
  
# The count matrix includes some novel genes such as the ENSG00000093100 ,  ENSG00000167774 that do not have a geneSymbol
# Because I am interested in the geneSymbols for this analysis I am removing the lines with empty Genesymbols 
counts %>% filter(hgnc_symbol!="") -> counts

# According to cibersort the input needs to have "GeneSymbol" in the first column
counts <- counts %>% dplyr::rename("GeneSymbol"=hgnc_symbol) %>% 
  relocate("GeneSymbol") 

# Resulted to  1235 duplicated gene symbols. So I am summing the counts up for the dups and keep one symbol only 
#counts %>%
#  group_by(GeneSymbol) %>%
#  summarise_all(sum)  ->  counts

counts %>% mutate(median = apply(counts,1,median)) %>% 
  group_by(GeneSymbol) %>% 
  slice_max(median, with_ties = FALSE) -> counts
  

dim(counts)

counts  <-   counts %>% select(-one_of("median"))
  
write.table(x = counts,file = "~/Documents/projects/RNAseq/data/RNAseq_counts/counts_filtered_genes_samples_800_HGNC_oneCopyofDuplicates.txt",row.names = T,col.names = T,quote = F,sep = "\t")


cibersort_res <- read.csv("~/Downloads/CIBERSORTx_Job17_Results.csv")

cibersort_res <- cibersort_res %>%
                 select(-one_of(c("P.value","Correlation","RMSE","Absolute.score..sig.score."))) %>% 
                 mutate(Mixture= gsub(pattern = "^X",replacement = "",x=Mixture)) %>% 
                 rename("sampleName"="Mixture")


metadata  <- read.csv("~/Downloads/metadata_plusMedication_argisRevised.csv")
dim(metadata)[1] == 801

cibersort_with_metadata <-   left_join(cibersort_res, metadata, by =c("sampleName")) %>% 
                              select(c(colnames(cibersort_res),"timePoint","fasting")) %>% 
                              unite(col="group" , c("timePoint","fasting"), sep ="_")

library("factoextra")

#Root Mean Square Error (RMSE) is a measure of the deviation between the estimated immune cell fractions by CIBERSORT and the known or true immune cell fractions in a biological sample. It is commonly used to evaluate the accuracy of deconvolution methods in estimating the proportions of immune cell subtypes in heterogeneous tissues.
#In the case of CIBERSORT, RMSE is calculated by taking the square root of the average of the squared differences between the estimated cell fractions and the known fractions across all cell types in a given sample. The formula for calculating RMSE is:

# Find columns with only zerors
#dataset with many zeros is that tends to have a high degree of sparsity, meaning that many of the variables are correlated with each other.
# Find the column with only zero values
cols_with_zeros <- sapply(cibersort_with_metadata[,2:23], function(x) all(x == 0))

# Print the column name
names(cibersort_with_metadata)[cols_with_zeros]
names(cibersort_with_metadata)[apply(cibersort_with_metadata[,2:23],2, function(x) all(x == 0))]

#However some cell types have some values on some samples although mostly they have zeros
# Eg. In Eosinophils , samples "170_T2" "377_T1" have values although all others are zeros
#Therefore get a glimpse of the cell types that have more mainly zeros >90%

cibersort_with_metadata[, 2:23] %>%
  summarise_all(list(~ sum(. == 0)/n())) %>%
  filter_all(any_vars(. > 0.9)) %>% sort()

cibersort_with_metadata[, 2:23] %>%
  summarise_all(list(~ sum(. == 0)/n())) %>%
  filter_all(any_vars(. > 0.8)) 


cibersort_with_metadata[, 2:23] %>%
    summarise_all(list(~ sum(. == 0)/n())) %>%
    as.list() %>%  
    enframe() %>%
    mutate(value = map_dbl(value, ~sum(.x))) -> cibersort_zeros_intermediate_df

cibersort_zeros_intermediate_df <- data.frame(cibersort_zeros_intermediate_df$name,
                                                cibersort_zeros_intermediate_df$value) %>% 
                                    dplyr::rename(name =cibersort_zeros_intermediate_df.name) %>% 
                                    dplyr::rename(value = cibersort_zeros_intermediate_df.value) %>% 
                                    arrange(value) %>% 
                                    mutate(value = value*100)
    
ggplot(cibersort_zeros_intermediate_df ) +
  geom_point(aes(reorder(name, value), y=value)) +
  coord_flip()+
  xlab(" cell type estimations that are zero, percentage")+
  ylab(" cell types")


#remove cell types with percentage of zeros above 80%
cibersort_zeros_intermediate_df %>%
          filter(value>80) %>% 
          pull(name )

cibersort_with_metadata <- cibersort_with_metadata %>% select(-one_of("Macrophages.M1", "Dendritic.cells.resting",   
                                                                      "Macrophages.M2", "Eosinophils",
                                                                     "T.cells.follicular.helper" ,"T.cells.gamma.delta",
                                                                     "Mast.cells.activated" ))


# Create a PCA plot with the remaining cell types
cibersort.PCA <- prcomp(cibersort_with_metadata[, 2:16],  scale = T) 

#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_with_metadata$group,geom="point")

fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_with_metadata$group,
             palette = c("#00AFBB", "#E7B800", "#FC4E07","#FC5E07"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Groups")


##PCA groups separately  
### FASTERS
cibersort_res_PCA_Vegans <-   left_join(cibersort_with_metadata, metadata, by =c("sampleName")) %>% 
                                    select(c(colnames(cibersort_with_metadata),"timePoint","fasting")) %>% 
                                    filter(fasting=="F")
                    

cibersort.PCA <- prcomp(cibersort_res_PCA_Vegans[, 2:16], scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_res_PCA_Vegans$timePoint,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_Vegans$timePoint,
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()


fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_Vegans$timePoint,
             palette = c("#00AFBB", "#E7B800"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Vegans - color by group")


##PCA groups separately
# NONVEGANS
cibersort_res_PCA_non_Vegans <-   left_join(cibersort_with_metadata, metadata, by =c("sampleName")) %>% 
  select(c(colnames(cibersort_with_metadata),"timePoint","fasting")) %>% 
  filter(fasting=="NF")


cibersort.PCA <- prcomp(cibersort_res_PCA_non_Vegans[, 2:16], scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_res_PCA_non_Vegans$timePoint,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_non_Vegans$timePoint,
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()


fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_non_Vegans$timePoint,
             palette = c("#00AFBB", "#E7B800"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "non-Vegans - color by group")





##PCA sex
cibersort_res_PCA_sex <-   left_join(cibersort_with_metadata, metadata, by =c("sampleName")) %>% 
                                  select(c(colnames(cibersort_with_metadata),"sex")) 

cibersort.PCA <- prcomp(cibersort_res_PCA_sex[, 2:16], scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_res_PCA_sex$sex,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_sex$sex,
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()


fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_sex$sex,
             palette = c("#00AFBB", "#E7B800"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Sex")

## Keep only cell types that it is known for the two sexes to have differences
# Lymphocytes

cibersort_res_PCA_sex <-  select(cibersort_res_PCA_sex,starts_with("T"),
                                 starts_with("B"),
                                 starts_with("sampleName"),
                                 starts_with("sex"))


cibersort.PCA <- prcomp(cibersort_res_PCA_sex[, 1:7], scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_res_PCA_sex$sex,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_sex$sex,
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()


fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_sex$sex,
             palette = c("#00AFBB", "#E7B800"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Sex")

#Variation refers to the amount of difference or diversity that exists within a group or a set of data. 
#higher variation between groups can increase the power to detect significant differences between the groups.
# Therefore I examine the most varialble cell types


#Get the variation of the cell types using standard deviation
# Sd is a measure of how spread out the values are from the average or mean.
apply(cibersort_with_metadata[,2:16],2,function(x) sd(x)) %>% 
            sort() %>% 
            enframe() %>% 
            ggplot(. ) +
                geom_point(aes(reorder(name, value), y=value)) +
                coord_flip()+
                xlab(" cell types")+
                ylab(" standard deviation") 

apply(cibersort_with_metadata[,2:16],2,function(x) sd(x)) %>% 
  sort() %>% 
  enframe() %>% 
  filter(value>0.1) %>% 
  pull(name) -> high_variation_cell_types



##PCA groups separately  
### VEGANS
cibersort_res_PCA_Vegans_high_variable_ct <-   left_join(cibersort_with_metadata, metadata, by =c("sampleName")) %>% 
                                                dplyr::select(c(colnames(cibersort_with_metadata),"timePoint","fasting")) %>% 
                                                filter(fasting=="F") %>% 
                                                select(c(high_variation_cell_types,"timePoint","fasting","sampleName"))


cibersort.PCA <- prcomp(cibersort_res_PCA_Vegans_high_variable_ct[, high_variation_cell_types], scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_res_PCA_Vegans_high_variable_ct$timePoint,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_Vegans_high_variable_ct$timePoint,
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()


fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_Vegans_high_variable_ct$timePoint,
             palette = c("#00AFBB", "#E7B800"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Sex")


### NON-VEGANS
cibersort_res_PCA_nonVegans_high_variable_ct <-   left_join(cibersort_with_metadata, metadata, by =c("sampleName")) %>% 
  dplyr::select(c(colnames(cibersort_with_metadata),"timePoint","fasting")) %>% 
  filter(fasting=="NF") %>% 
  select(c(high_variation_cell_types,"timePoint","fasting","sampleName"))


cibersort.PCA <- prcomp(cibersort_res_PCA_nonVegans_high_variable_ct[, high_variation_cell_types], scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_res_PCA_nonVegans_high_variable_ct$timePoint,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_nonVegans_high_variable_ct$timePoint,
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()


fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_res_PCA_nonVegans_high_variable_ct$timePoint,
             palette = c("#00AFBB", "#E7B800"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "fasting")

#All groups
# Create a PCA plot with the remaining cell types
cibersort.PCA <- prcomp(cibersort_with_metadata[, high_variation_cell_types],  scale = T) 

#Graphiques
fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_with_metadata$group,
             palette = c("#00AFBB", "#E7B800", "#FC4E07","#FC5E07"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Groups")













table(apply(cibersort_with_metadata[,2:23],2,function(x) sd(x))>0.001)
which(apply(cibersort_with_metadata[,2:23],2,function(x) sd(x))>0.25)
cell_types_to_adjust_for <- names(cibersort_with_metadata[2:23])[apply(cibersort_with_metadata[,2:23],2,function(x) sd(x))>0.001]

cell_types_to_adjust_for <- names(cibersort_with_metadata[2:23])

library(ggpubr)
cibersort_with_metadata$group <- factor(cibersort_with_metadata$group, levels = c("T1_F", "T2_F","T1_NF","T2_NF"))

cibersort_with_metadata %>% dplyr::select(c("group","Neutrophils"))%>%
  gather(-group,key="var",value="value") %>%
  ggplot( aes(y=value, x=group, group=group, fill=group)) +
  geom_boxplot()   +facet_wrap(~var, scales = "free")+
  stat_compare_means(hide.ns = TRUE,   label = "p.signif",
                     comparisons = list(c("T1_F","T2_F"),c("T1_NF","T2_NF")),
                     method = "wilcox.test")


cibersort.PCA <- prcomp(cibersort_with_metadata[, 2:23] %>% select(all_of(cell_types_to_adjust_for)) , scale = T) 

#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_with_metadata$group,geom="point")

fviz_pca_ind(cibersort.PCA,geom="point", habillage=cibersort_with_metadata$group,
             palette = c("#00AFBB", "#E7B800", "#FC4E07","#FC5E07"),
             addEllipses = TRUE, # Concentration ellipses
             ellipse.level=0.95,
             #  ellipse.type="confidence",
             legend.title = "Groups")

cibersort_with_metadata <-   left_join(cibersort_res, metadata, by =c("sampleName")) %>% 
                              select(c(colnames(cibersort_res),"sex")) 

  
cibersort.PCA <- prcomp(cibersort_with_metadata[, 2:23] %>% select(all_of(cell_types_to_adjust_for)) , scale = T) 
#Graphiques
fviz_pca_ind(cibersort.PCA, col.ind = cibersort_with_metadata$sex,geom="point")

fviz_pca_biplot(cibersort.PCA,geom="point", habillage=cibersort$group[22:182],
                addEllipses=TRUE, ellipse.level=0.95,label="var",
                repel = TRUE) + theme_minimal()



fviz_contrib(cibersort.PCA, choice = "ind", axes = 1:2) + coord_flip()


fviz_contrib(cibersort.PCA, choice = "var", axes = 1:2) + coord_flip()


fviz_pca_biplot(cibersort.PCA, 
                # Individuals
                geom.ind = "point",
                fill.ind = cibersort$group[22:182], col.ind = "black",
                pointshape = 21, pointsize = 2,
                palette = "jco",
                addEllipses = TRUE,
                # Variables
                alpha.var ="contrib", col.var = "contrib",
                gradient.cols = "RdYlBu",
                
                legend.title = list(fill = cibersort$group[22:182], color = "Contrib",
                                    alpha = "Contrib"))


#### Correlate with complete blood counts?
complete_blood_count<- read.csv(file = "~/Documents/Secondary_employment/DimasLab/data/all_characteristics_plusMedicationUse.csv")

CBC_to_keep  <- c( "sampleID" ,"Timepoint","Fasting","Platelets" , "WBC", "Lemphocytes.no.",  "Eosonophils...",  "Eosonophils.no." ,
"Monocytes..."  , "Monocytes.no.",  "Basophils.no." , "Neutrophils..." , "Neutrophils.no.",
"RBC" ,"Lemphocytes..." ,  "Basophils...")

complete_blood_count<- complete_blood_count[,CBC_to_keep]

cibersort_with_CBC <-   left_join(cibersort_res, complete_blood_count, by =c("sampleName"="sampleID")) %>% 
  #select(c(colnames(cibersort_res),"TimePoint","Fasting")) %>% 
  unite(col="group" , c("Timepoint","Fasting"), sep ="_")

cor( cibersort_with_CBC$Monocytes,cibersort_with_CBC$Monocytes...)
cor( cibersort_with_CBC$Monocytes,cibersort_with_CBC$Monocytes.no.)

cor( cibersort_with_CBC$Neutrophils,cibersort_with_CBC$Neutrophils...)
cor( cibersort_with_CBC$Neutrophils,cibersort_with_CBC$Neutrophils.no.)

cor( cibersort_with_CBC$Eosinophils,cibersort_with_CBC$Eosonophils...)
cor( cibersort_with_CBC$Eosinophils,cibersort_with_CBC$Eosonophils.no.)
