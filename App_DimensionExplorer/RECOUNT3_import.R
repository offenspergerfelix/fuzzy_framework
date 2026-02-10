library("recount3")

human_projects <- available_projects()
sra_projects=subset(human_projects, file_source == "sra")

proj_info_interactive <- interactiveDisplayBase::display(sra_projects); stopifnot(nrow(proj_info_interactive) == 1)


dir.create(paste0("./example/",proj_info_interactive$project))
rse_gene_interactive <- create_rse(proj_info_interactive,type = "gene")


assay(rse_gene_interactive, "counts") <- transform_counts(rse_gene_interactive)


counts_out=as.data.frame(assay(rse_gene_interactive, "counts"))
counts_out=cbind(data.frame(ID=row.names(counts_out)),counts_out)
write.table(counts_out,file=paste0("./example/",proj_info_interactive$project,"/counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

rse_gene_interactive_expanded=expand_sra_attributes(rse_gene_interactive)
condmap_out=as.data.frame(colData(rse_gene_interactive_expanded)[, ncol(colData(rse_gene_interactive)):ncol(colData(rse_gene_interactive_expanded))])
condmap_out=cbind(data.frame(sample=row.names(condmap_out)),condmap_out)

condmap_out["BigWigURL"]=NULL
write.table(condmap_out,file=paste0("./example/",proj_info_interactive$project,"/condmap.tsv"),sep="\t",quote=FALSE)
