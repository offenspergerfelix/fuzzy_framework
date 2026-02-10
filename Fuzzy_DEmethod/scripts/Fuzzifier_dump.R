calc_weighted_zscore=function(background_stats,background_one_gene){
  
  if(any(is.na(background_one_gene$FC))) return(NA)
  merged=base::merge(background_stats,background_one_gene,by=c("A","B"))
  merged$weight_new=merged$weight_total*merged$weight
  
  mean_total=sum(merged$weight_new*merged$mean)/sum(merged$weight_new)
  qc=sum((merged$weight_new-1)*merged$var+merged$weight_new*merged$mean^2)
  sd_total = sqrt( (qc - (sum(merged$weight_new))*mean_total^2)/(sum(merged$weight_new)-1) )
  zscore=(merged$FC[1] - mean_total)/sd_total
  return(zscore)
}



calc_Gene_Background=function(genename,foldchanges,background_inter_stats,background_c1_stats,background_c2_stats){
  foldchanges_sub=foldchanges[foldchanges$id==genename,]
  
  matrices<-alply(foldchanges_sub,1, function(x) round(as.matrix( outer( as.numeric(x[grepl('^A',colnames(foldchanges))]) , as.numeric(x[grepl('^B',colnames(foldchanges))]) , '*'  )) ,3) )
  
  background_gene=lapply(1:length(matrices),function(x)melt_WFC(matrices,x,foldchanges_sub$FC[x],foldchanges_sub$FDist[x]))
  zscores_inter=unlist(lapply(background_gene,function(x)calc_weighted_zscore(background_inter_stats,x)))
  names(zscores_inter)=paste0("Zscore_inter_",1:length(zscores_inter))
  
  zscores_c1=unlist(lapply(background_gene,function(x)calc_weighted_zscore(background_c1_stats,x)))
  names(zscores_c1)=paste0("Zscore_cond1_",1:length(zscores_c1))
  
  zscores_c2=unlist(lapply(background_gene,function(x)calc_weighted_zscore(background_c2_stats,x)))
  names(zscores_c2)=paste0("Zscore_cond2_",1:length(zscores_c2))
  
  return(c(zscores_inter,zscores_c1,zscores_c2))
} 

calc_Gene_Background=function(genename,foldchanges,background_stats){
  foldchanges_sub=foldchanges[foldchanges$id==genename,]
  
  matrices<-alply(foldchanges_sub,1, function(x) round(as.matrix( outer( as.numeric(x[grepl('^A',colnames(foldchanges))]) , as.numeric(x[grepl('^B',colnames(foldchanges))]) , '*'  )) ,3) )
  
  background_gene=lapply(1:length(matrices),function(x)melt_WFC(matrices,x,foldchanges_sub$FC[x],foldchanges_sub$FDist[x]))
  zscores=unlist(lapply(background_gene,function(x)calc_weighted_zscore(background_stats,x)))
  names(zscores)=paste0("Zscore_",1:length(zscores))
  
  
  return((zscores))
}  




##########
##########
#########

bool=unlist(raw_signals[,"id"]==genename)




plot_ggpairs=function(genename,log=TRUE,title=TRUE){
  
  samples_c1=mapping_sample$sample[mapping_sample$condition==c1 ]
  samples_c2=mapping_sample$sample[mapping_sample$condition==c2]
  
  pairs=rbind(data.frame(name="c1",sample=samples_c1,signal=unlist(dataset@raw_signals[dataset@raw_signals$id==genename,..samples_c1])),data.frame(name="c2",sample=samples_c2,signal=unlist(dataset@raw_signals[dataset@raw_signals$id==genename,..samples_c2])))
  gg=ggpaired(pairs, x = "name", y = "signal",
              color = "name", line.color = "gray", line.size = 0.4,
              palette = "jco")+theme(legend.position = "none")
  if(title)gg+ggtitle(paste0(genename,"->",systematic2standard(genename)))+ stat_compare_means(paired = TRUE)
  
  
  if(log ==TRUE)gg=gg+scale_y_continuous(trans ="log10")
  
  return(gg)
}


fuzzy_summary=data.frame(signal_mean=unlist(fuzzy_signals_summarised$mean[bool,]),signal_sd=unlist(fuzzy_signals_summarised$sd[bool,]),intra1_mean=unlist(fuzzy_intra_summarised_list[[c1]]$mean[bool,]),intra1_sd=unlist(fuzzy_intra_summarised_list[[c1]]$sd[bool,]),intra2_mean=unlist(fuzzy_intra_summarised_list[[c2]]$mean[bool,]),intra2_sd=unlist(fuzzy_intra_summarised_list[[c2]]$sd[bool,]),inter_mean=unlist(fuzzy_inter_summarised_list[[paste0(c1,'_VS_',c2)]]$mean[bool,]),inter_sd=unlist(fuzzy_inter_summarised_list[[paste0(c1,'_VS_',c2)]]$sd[bool,]))
fuzzy_summary$fuzzyset=paste0("fuzzy_set",1:nrow(fuzzy_summary))

fuzzy_summary_flat=reshape2::melt(fuzzy_summary,id.vars="fuzzyset")
fuzzy_summary_flat$is.mean=grepl("mean",fuzzy_summary_flat$variable)

library(ggnewscale)

plot_ggpairs(genename)


ggplot(subset(fuzzy_summary_flat,is.mean==TRUE),aes(fuzzyset, variable)) +
  geom_tile(aes(fill = value), colour = "grey50") +
  scale_fill_distiller("means",palette ="Blues",limits = c(0,1),direction=1)+
  new_scale("fill") + 
  geom_tile(aes(fill = value),  colour = "grey50",data =  subset(fuzzy_summary_flat,is.mean==FALSE))+scale_fill_distiller("sd",palette ="Reds", limits = c(0,1),direction=1)