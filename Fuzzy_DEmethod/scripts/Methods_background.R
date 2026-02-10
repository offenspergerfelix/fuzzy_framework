## Section
## Goal: Main methods
## main task: most important calculation methods
## main task: complicated plotting methods
setClass("Background_subclass", representation(from = "character",to = "character",background = "data.table", background_stats = "data.table",mean_curve="numeric", sd_curve="numeric",fuzzy_concepts="list"),prototype=prototype(from=NULL,to=NULL, background=data.table(), background_stats=data.table(), mean_curve=as.numeric(), sd_curve=as.numeric(),fuzzy_concepts=list()))

setClass("Background", representation(name = "character",combined_signals="data.table",foldchanges = "data.table", foldchangeMatrix = "data.table",background="data.table", backgroundStats="data.table",backgroundObjects="list"),prototype=prototype(name=NULL,combined_signals=data.table(), foldchanges=data.table(), foldchangeMatrix=data.table(), background=data.table(), backgroundStats=data.table(),backgroundObjects=list()))


#inter_foldchanges=list()
#inter_foldchanges_fromto=list()

#inter_foldchanges_matrix=list()
#inter_fuzzy_single=list()
#fuzzy_inter_summarised_list=list()

#inter_background=list()
#inter_background_stats=list()


#get_foldchanges=function(raw_signals,sample1,sample2){
#  s1=as.matrix(raw_signals[,..sample1])
#  s2=as.matrix(raw_signals[,..sample2])
#  fc=(s2)/(s1)
#  return(fc)
#}

group_foldchanges=function(fuzzy_signals_c1,fuzzy_signals_c2,fuzzy_signals_mean,main_membership,log_signals,sample1,sample2){
  ID=fuzzy_signals_mean$ID
  fuzzy_values1=remove_idfield(fuzzy_signals_c1)
  names(fuzzy_values1)=paste0("FuzzySet_FROM_",names(fuzzy_values1))
  fuzzy_values2=remove_idfield(fuzzy_signals_c2)
  names(fuzzy_values2)=paste0("FuzzySet_TO_",names(fuzzy_values2))
  
  fuzzy_values=remove_idfield(fuzzy_signals_mean)
  names(fuzzy_values)=paste0("FuzzySet_MEAN_",names(fuzzy_values))
  groups=main_membership
  
  #fuzzy_distance
  #s1=as.matrix(raw_signals[,..sample1])
  #s2=as.matrix(raw_signals[,..sample2])
  #s1log=log2(s1)
  #s2log=log2(s2)
  
  #s1log[is.infinite(s1log)]=NA
  #s2log[is.infinite(s2log)]=NA
  s1log=as.matrix(log_signals[,..sample1])
  s2log=as.matrix(log_signals[,..sample2])
  if(FCS_TO_ZERO==TRUE){
    s1log[is.na(s1log)]=0
    s2log[is.na(s2log)]=0
  }
  fc=unlist(s1log-s2log)
  names(fc)="FC"
  out=cbind(data.frame(sample1=rep(sample1,nrow(fuzzy_values1)),sample2=rep(sample2,nrow(fuzzy_values2))),cbind(cbind(as.data.frame(fuzzy_values1),as.data.frame(fuzzy_values2)),as.data.frame(fuzzy_values)))
  out$FROM=s1log
  out$TO=s2log
  out$G=groups
  out$ID=ID
  out$FC=as.numeric(fc)

  return(out)
}


melt_WFC=function(matrices,FC){
  tmp=setNames(reshape2::melt(matrices,id.vars=NULL), c('FuzzySet', 'weight'))
  tmp$FC=rep(FC,ncol(matrices))
  tmp=tmp[tmp$weight!=0,]
  
  return(tmp)
}

calc_fuzzyBackground=function(foldchanges,doplots=FALSE,detailed=FALSE,caption="",FROM,TO){
  
  
  matrices<-foldchanges[,grepl("FuzzySet_MEAN_",colnames(foldchanges))]
  #heatmap.2(matrices[[10]],  trace = "none", dendrogram="none", Rowv=FALSE, Colv=FALSE, col =  brewer.pal(9, "YlGnBu"))
  
  background_matrix=as.data.table(melt_WFC(na.omit(matrices),foldchanges$FC))
  
  background_matrix=  background_matrix[!background_matrix$FC=="Inf",]
  
  background_matrix$FC=round(unlist(background_matrix$FC),1)
  
  background_matrix=na.omit(background_matrix)
  
  background_FC=background_matrix %>% group_by(FuzzySet,FC) %>% summarise_all(sum)
  if(doplots){
  if(detailed==TRUE){
    gg=ggplot(background_FC,aes(y=weight+1,x=FC)) + geom_bar(stat="identity")+facet_grid(.~FuzzySet) +theme(axis.text = element_text(size = 4,face = "bold"))+ggtitle(caption)+ coord_flip()+ scale_y_continuous(trans ="log10")
    print(gg)
  }else{
    weighted_mean=ddply(background_FC, .(FuzzySet), plyr::summarize, 
                        wmean=round(questionr::wtd.mean(FC, weight, na.rm=TRUE), 2))  
    background_FC=base::merge(background_FC,weighted_mean,by="FuzzySet",all=TRUE)
    gg=ggplot(background_FC,aes(x=FuzzySet,y=FC,weight=weight,fill=wmean)) + geom_boxplot() +theme(axis.text = element_text(size = 8,face = "bold"),axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+ggtitle(caption)+scale_y_continuous(limits=c(-10,10))
    print(gg)
  }
  }
  background_FC$FROM=FROM
  background_FC$TO=TO
  
  return(background_FC)
  
}

plot_combined_background=function(background,caption=""){
      ymin=FC_min/2
      ymax=FC_max/2

      zCuts <-seq(ymin,ymax, length.out = 11)
  
      background_FC=background
      weighted_mean=ddply(background_FC, .(FuzzySet,FROM,TO), plyr::summarize, 
                          wmean=round(questionr::wtd.mean(FC, weight, na.rm=TRUE), 2))  
      background_FC=base::merge(background_FC,weighted_mean,by=c("FuzzySet","FROM","TO"),all=TRUE)
      background_FC$color_bin=cut(background_FC$wmean, zCuts)
      gg=ggplot(background_FC,aes(x=FuzzySet,y=FC,weight=weight,fill=color_bin)) + geom_boxplot(outlier.size = .01,lwd=0.2) +facet_grid(FROM~TO)+
        theme(axis.text = element_text(size = 4,face = "bold"),axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),strip.text = element_text(size = 5))+
        ggtitle(caption)+scale_y_continuous(limits=c(ymin,ymax))+scale_fill_brewer(palette = "RdBu", drop = FALSE)
      print(gg)

}


get_weightedBackground=function(background,background_feature){
  names(background)[names(background)=="weight"]="weight_all"
  tmp=base::merge(as.data.frame(background),as.data.frame(background_feature[,-c("FC")]),by=c("FuzzySet"))
  tmp$weight_new=tmp$weight_all*tmp$weight
  return(data.frame(FC=tmp$FC,weight=tmp$weight_new))
}
get_vector_weightedBackground=function(background,background_feature){
  background_weighted=get_weightedBackground(background,background_feature)
  background_weighted=rep(background_weighted$FC,background_weighted$weight*100)
  return(background_weighted) 
}
weighted.var <- function(x, w, na.rm = FALSE) {
  if (na.rm) {
    w <- w[i <- !is.na(x)]
    x <- x[i]
  }
  sum.w <- sum(w)
  sum.w2 <- sum(w^2)
  mean.w <- sum(x * w) / sum(w)
  (sum.w / (sum.w^2 - sum.w2)) * sum(w * (x - mean.w)^2, na.rm =
                                       na.rm)
}
calc_Background_stats=function(background){
  stats=na.omit(background) %>%
    dplyr::group_by(FuzzySet) %>%
    dplyr::summarize(weight_total = sum(weight),
                     mean = weighted.mean(FC,weight),
                     var=weighted.var(FC,weight),
                     sd= radiant.data::weighted.sd(FC,weight),.groups="drop")
  return(stats)
}


get_stat_curves=function(concept,stats){
  
  concept=dataset@fuzzyObject@fuzzy_concept
  #stats=background_stats
  ##WHY??
  names(concept)=paste0("FuzzySet_MEAN_",names(concept))
  
  #concept=concept*stats$weight_total
  concept$index=1:nrow(concept)
  
  concept_melt=reshape2::melt(concept,id.vars="index")
  concept_merge=base::merge(stats,concept_melt,by.x="FuzzySet",by.y="variable")
  curves=na.omit(concept_merge) %>%
    dplyr::group_by(index) %>%
    dplyr::summarize(weight_total = sum(value),
                     mean = weighted.mean(mean,value),
                     sd= weighted.sd(sd,value),.groups="drop")
  curves$interval=dataset@fuzzyObject@interval
  return(curves)
}

calc_comparison_background=function(dataset,objectName,c1=1,c2=2,sub_samples,comparisons="",detailed=FALSE,caption="",all_combinations=TRUE){
  start_time <- Sys.time()
  
  fuzzy_signals_sub=dataset@fuzzyObject@fuzzy_values[sub_samples]

  fuzzy_signals=combine_fuzzy_signals(fuzzy_signals_sub,interval=dataset@fuzzyObject@interval,fuzzy_concept=dataset@fuzzyObject@fuzzy_concept)$median
  fuzzy_signals$ID=fuzzy_signals_sub[[1]]$ID
  main_membership=get_mainmembership_dt(fuzzy_signals)
  if(is.null(dim(comparisons))){comparisons=combn(sub_samples,2)
  if(all_combinations){comparisons=cbind(comparisons,t(data.frame(c1=comparisons[c2,],c1=comparisons[c1,])))
  #comparisons=cbind(comparisons,combn(rev(comparisons),2)) ??
  }
  }else if(all_combinations){ comparisons=t(as.data.frame(setNames(CJ(as.character(comparisons[c1,]),as.character(comparisons[c2,])),c(c1,c2))))
  }
  foldchanges=list()
  foldchange_matrix=data.frame(matrix(nrow=nrow(raw_signals),ncol=0))
  
  backgrounds=list()
  backgroundObjects=list()
  for(s in 1:ncol(comparisons)){

    fcs_group=group_foldchanges(dataset@fuzzyObject@fuzzy_values[[comparisons[c1,s]]],dataset@fuzzyObject@fuzzy_values[[comparisons[c2,s]]],fuzzy_signals,main_membership,dataset@log_signals,comparisons[c1,s],comparisons[c2,s])
    background=as.data.table(calc_fuzzyBackground(fcs_group,detailed=FALSE,caption=paste0(comparisons[c1,s],"_VS_",comparisons[c2,s]),FROM=comparisons[c1,s],TO=comparisons[c2,s]))
    background_stats=as.data.table(calc_Background_stats(background))
    curves=get_stat_curves(dataset@fuzzyObject@fuzzy_concept,background_stats)
    fuzzy_concepts=fuzzify_linear(curves)
    
    backgroundObjects[[paste0(comparisons[c1,s],"_VS_",comparisons[c2,s])]]=new("Background_subclass",from=comparisons[c1,s],to=comparisons[c2,s],background=background,background_stats=background_stats,mean_curve=curves$mean,sd_curve=curves$sd,fuzzy_concepts=fuzzy_concepts)

    backgrounds[[paste0(comparisons[c1,s],"_VS_",comparisons[c2,s])]]=background
    foldchange_matrix[,paste0(comparisons[c1,s],"_VS_",comparisons[c2,s])]=fcs_group$FC
   # if(nrow(foldchanges)==0) foldchanges=fcs_group
  #  else foldchanges=rbind(foldchanges,fcs_group)
    foldchanges[[length(foldchanges)+1]]=fcs_group

  }
  
  
  
  foldchanges=do.call(rbind,foldchanges)
  foldchange_matrix=suppressWarnings(as.numeric_matrix(foldchange_matrix))
  if(DETAILED_PRINT==TRUE) write.table(foldchange_matrix,paste0(outputfolder,"/",objectName,"_FC_matrix.tsv"),row.names = FALSE,col.names = TRUE,quote = FALSE,sep="\t")
  #background=calc_fuzzyBackground(foldchanges,detailed=detailed,caption=caption)
  background=do.call(rbind,backgrounds)
  plot_combined_background(background,caption=caption)
  
  background_stats=calc_Background_stats(background)
  
  backgroundObject=new("Background", name =objectName,combined_signals=as.data.table(fuzzy_signals),foldchanges=as.data.table(foldchanges), foldchangeMatrix = as.data.table(foldchange_matrix),background=as.data.table(background),backgroundStats=as.data.table(background_stats),backgroundObjects=backgroundObjects)

  
  end_time <- Sys.time()
  print(paste("[Method calc_comparison_background]", end_time - start_time))
  return(backgroundObject)
}
