
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(progressr)
  library(readxl)
  library(DESeq2)
  library(tibble)
})

ROOT <- normalizePath(file.path("..", ".."), mustWork = FALSE)
rel_path <- function(...) file.path(ROOT, ...)

FUZZIFIER_PATH <- rel_path("Fuzzifier_tidyverse", "fuzzifier.R")
if (!file.exists(FUZZIFIER_PATH)) {
  stop("Missing fuzzifier: ", FUZZIFIER_PATH)
}
source("../Fuzzifier_tidyverse/fuzzifier.R")

set.seed(123)




######################################
#Runner Dataset_Dataset_TCGA miRNA
######################################


MIRNA_FILE <- rel_path("Dataset_Dataset_TCGA", "miRNA.tsv")
MIRNA_META_FILE <- rel_path("Dataset_Dataset_TCGA", "miRNA_metadata.tsv")
OUT_Dataset_Dataset_TCGA_DIR <- rel_path("Fuzzifier_tidyverse", "plots", "test")

if (!file.exists(MIRNA_FILE)) stop("Missing input: ", MIRNA_FILE)
if (!file.exists(MIRNA_META_FILE)) stop("Missing input: ", MIRNA_META_FILE)
dir.create(OUT_Dataset_Dataset_TCGA_DIR, showWarnings = FALSE, recursive = TRUE)

mirna= readr::read_tsv(MIRNA_FILE)
mapping_mirna= readr::read_tsv(MIRNA_META_FILE)
mirna_long=mirna %>% pivot_longer(!id, names_to = "sample", values_to = "count")
mirna_mapped=merge(mirna_long,mapping_mirna[,c("cases","Tumor","sample_type")],by.x="sample",by.y="cases")
#mirna_mapped=mirna_mapped%>%filter(!Tumor%in%c("OV","SKCM","LGG","LIHC"))
mirna_mapped$count=log2(mirna_mapped$count+1)



mirna_name=unique(mirna_long$id)[10]

mirna_name="hsa-mir-21" 
mirna_data=mirna_mapped%>% filter(id %in% mirna_name)

# Generate 1000 random Gaussian counts (mean and sd from your real data, or fixed)
gauss_counts <- rnorm(10000, mean = mean(mirna_data$count, na.rm = TRUE), sd = 1)


# Make a dataframe for the simulated rows
gauss_df <- data.frame(
  sample = sample(1:200, size = 1000, replace = TRUE),   # random IDs (repeats allowed)
  id=mirna_name,
  count = gauss_counts,
  Tumor = "AGAUSS",
  sample_type = rep(c("Primary Tumor", "Solid Tissue Normal"), each = 500)  # 50/50 split
)

# Bind to original dataset
data <- rbind(mirna_data, gauss_df)

results <- run_gaussian_fuzzy_analysis(
  data = data,
  group_var = "Tumor",
  count_col = "count",
  sample_col = "sample",
  # omit condition_col if not present
  output_dir = OUT_Dataset_Dataset_TCGA_DIR
)

######################################
#Runner receptor
######################################


read_in_excel=function(file){
  data <- as.data.frame(read_excel(file))
  mapping=data.frame(names=names(data),colnames=unlist(data[1,]),age=unlist(data[2,]))
  mapping$colnames=gsub("\\s","_",mapping$colnames)
  print(mapping$colnames)
  names(data)=mapping$colnames
  data=data[-(1:2),]
  mapping$weight=gsub("\\.\\.\\.\\d+","",mapping$names)
  mapping=na.omit(mapping)
  print(dim(data))
  data=data %>% pivot_longer(
    cols =-c( "Gene_Name", "Amplicon_ID" ,"Assay_ID"),
    names_to ="patient",
    values_to = "count"
  )
  data=merge(data,mapping,by.x="patient",by.y="colnames",all.x = TRUE)
  data
}

RECEPTOR_DATA1 <- rel_path("Dataset_Receptor", "RZ_Targeted Hits_Rohdaten_Erwachsene_enable1.xlsx")
RECEPTOR_DATA2 <- rel_path("Dataset_Receptor", "RZ_Targeted Hits_Rohdaten_Kinder_90.Perzentile_Neutros_enable2.xlsx")
OUT_RECEPTOR_DIR <- rel_path("Dataset_Receptor", "gauss_test")

if (!file.exists(RECEPTOR_DATA1)) stop("Missing input: ", RECEPTOR_DATA1)
if (!file.exists(RECEPTOR_DATA2)) stop("Missing input: ", RECEPTOR_DATA2)
dir.create(OUT_RECEPTOR_DIR, showWarnings = FALSE, recursive = TRUE)

data1=read_in_excel(RECEPTOR_DATA1)
data1$table="Adults"
data2=read_in_excel(RECEPTOR_DATA2)
data2$table="Children"
data2$age="Children"
data=rbind(data1,data2)

data$count=as.numeric(data$count)

data=data%>%group_by(age,weight,Gene_Name)%>%mutate(weightn=paste0(weight," (n=",n(),")")) %>% unite("condition2", age,weightn, remove = FALSE,sep = " ") %>%
  mutate(condition2 = factor(condition2,
                             levels = c( "Adults class II obesity (n=2)",
                                         "Adults class I obesity (n=18)",
                                         "Adults overweight (n=22)",
                                         "Adults normalweight (n=40)",
                                         "Adults underweight (n=7)",
                                         "Young Adults class I obesity (n=2)",
                                         "Young Adults overweight (n=5)",
                                         "Young Adults normalweight (n=44)",
                                         "Young Adults underweight (n=15)",
                                         "Children kUmA-N (n=33)",
                                         "Children kUmNA-N (n=4)",
                                         "Children kNmA-N (n=32)",
                                         "Children kNmNA-N (n=38)"
                             )))



data=data%>%mutate(weights = recode(weight, 
                                    "class II obesity" = "overweight", 
                                    "class I obesity" = "overweight"))%>%group_by(weights,Gene_Name)%>%mutate(weightsn=paste0(weights," (n=",n(),")"))%>% unite("condition", table,weightsn, remove = FALSE,sep = " ")%>%ungroup()
data <- data %>%select(Gene_Name,patient,count) %>%
  pivot_wider(names_from = patient, values_from = count, values_fill = 0) %>%
  column_to_rownames("Gene_Name") %>%
  as.matrix() %>%
  {sf <- estimateSizeFactorsForMatrix(.); sweep(., 2, sf, "/")} %>%
  as.data.frame() %>%
  rownames_to_column("Gene_Name") %>%
  pivot_longer(-Gene_Name, names_to = "patient", values_to = "normalized_count") %>%
  right_join(data, by = c("Gene_Name", "patient"))

data$log2count=log2(data$normalized_count+1)
hist(data$log2count)

results <- run_gaussian_fuzzy_analysis(
  data = data,
  features_col = "Gene_Name",
  group_var = "condition",
  count_col = "log2count",
  sample_col = "patient",
  output_dir = OUT_RECEPTOR_DIR,
  remove_outliers=TRUE,
  cutoff=0.15
)
