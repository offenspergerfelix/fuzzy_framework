

fuzzify_line=function(sd,offset){
  centers=round(c(-2*sd+offset,-1*sd+offset,0+offset,sd+offset,2*sd+offset),1)
  interval= round(seq(FC_min,FC_max, by = .1),1)
  fuzzy_concept=as.data.frame(lapply(centers,function(x)sd*dnorm(interval, mean = x, sd =  sd )))
  names(fuzzy_concept)=as.character(centers)
  fuzzy_concept[interval<centers[1],1]=1-rowSums(fuzzy_concept[interval<centers[1],-1])
  fuzzy_concept[interval>centers[length(centers)],length(centers)]=1-rowSums(fuzzy_concept[interval>centers[length(centers)],-length(centers)])
  rownames(fuzzy_concept)=interval
  return(fuzzy_concept)
}


fuzzify_linear=function(curves,offset=TRUE){

  fuzzy_concepts=apply(curves,1,function(x)fuzzify_line(x[4],x[3]))
  names(fuzzy_concepts)= curves$interval
  fuzzy_concepts_nooffset=apply(curves,1,function(x)fuzzify_line(x[4],0))
  names(fuzzy_concepts_nooffset)=curves$interval
  return(list(with_offset=fuzzy_concepts,without_offset=fuzzy_concepts_nooffset))
}

get_signaldependent_fuzzy_values_new=function(fc_summary,backgroundObjects,offset=TRUE,doplots=FALSE){
  #backgroundObjects=dataset@intraObjects[["bone_marrow"]]@backgroundObjects
  fc_summary$log2_signal=fc_summary$FROM
  
  
  fObjects=list()  
  
  comparison=paste0(fc_summary$sample1,"_VS_",fc_summary$sample2)

  for(c in unique(comparison)){
  
    backgroundObject_fuzzyconcepts=backgroundObjects[[c]]@fuzzy_concepts
    if(offset){
      backgroundObject_fuzzyconcepts=backgroundObject_fuzzyconcepts$with_offset
    }else{
      backgroundObject_fuzzyconcepts=backgroundObject_fuzzyconcepts$without_offset
    }
    for( i in (dataset@fuzzyObject@interval)){
      #    print(paste("Foldchanges in",i,"->",sum(round(fc_summary$defuzzified,1)==i)))
      fc_summary_sub=fc_summary[comparison==c,]
      if(any(round(fc_summary_sub$log2_signal,1)==i,na.rm = TRUE)){
        
        backgroundObject_interval=backgroundObject_fuzzyconcepts[[as.character(i)]]
        names(backgroundObject_interval)=paste0("FuzzySet_",1:ncol(backgroundObject_interval))
        
        fc_sub= fc_summary_sub[round(fc_summary_sub$log2_signal,1)==as.character(i),]
      
        fObjects[[paste0(c,">",i)]]=data.frame(ID=fc_sub$ID,backgroundObject_interval[as.character(round(fc_sub$FC,1)),])
        
      }
    }
    
  }
  ###
  joined_fuzzy_values=do.call(rbind,fObjects)
  joined_fuzzy_values$IDx=with(joined_fuzzy_values, ave(seq_along(ID), ID, FUN=seq_along))
  
  split_joined_fuzzy_values=lapply(unique(joined_fuzzy_values$IDx),function(x)joined_fuzzy_values[joined_fuzzy_values$IDx==x,])
  split_joined_fuzzy_values=lapply(split_joined_fuzzy_values,function(x)x[order(x$ID),!names(x)%in%c("IDx")])
  names(split_joined_fuzzy_values)=paste(1:length(split_joined_fuzzy_values),"name")
  
  combined=combine_fuzzy_signals(split_joined_fuzzy_values,defuzzify=FALSE)
  combined_plt=combined$mean[,!names(combined$mean)%in%"ID"]
  combined_plt$membership_sum=rowSums(combined_plt)
  combined_melt=reshape2::melt(combined_plt,id.vars=NULL)
  if(doplots)print(ggplot(combined_melt,aes(value,color=value>0.5))+geom_histogram()+facet_grid(.~variable))
  see_cutoff=combined_plt[,!names(combined_plt)%in%c("membership_sum")]
  #lapply(seq(0,1,by=0.1),function(x) print(paste("cutoff",x,"->",paste(names(table(rowSums(see_cutoff>x))),table(rowSums(see_cutoff>x)),sep="=",collapse=";" ))))
  
  combined$mean$main_membership=get_mainmembership_dt(combined$mean[,!names(combined$mean)%in%"ID"])
  return(combined$mean)
}



       