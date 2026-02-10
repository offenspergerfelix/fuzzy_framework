library(msigdbr)
library(tidyverse)
msigdbr_species()
#all_gene_sets = msigdbr(species = "Homo sapiens")
# Homo sapiens, Mus musculus, Saccharomyces cerevisiae
all_gene_sets = msigdbr(species = "Saccharomyces cerevisiae", category = "C2", subcategory = "CP:REACTOME")

names(all_gene_sets)
gene_set_list= plyr::ddply(all_gene_sets, "gs_name" , summarise, genes=list(unique(ensembl_gene)), .drop=FALSE)


merge_right=unique(all_gene_sets[,c("gs_exact_source","gs_name")])
msigdb_gmt=merge(gene_set_list,merge_right,by = "gs_name")
names(msigdb_gmt)=c("name","genes","id")

msigdb_gmt=msigdb_gmt[,c("id","name","genes")]


msigdb_gmt$genes=lapply(msigdb_gmt$genes,function(x)paste(x,collapse="\t"))
msigdb_gmt=apply(msigdb_gmt,2,as.character)
write.table(msigdb_gmt,"./example/YEAST_MSIGDB_REACTOME_ENSEMBL_221110.gmt",sep="\t",quote=FALSE,row.names=FALSE, col.names=FALSE)

