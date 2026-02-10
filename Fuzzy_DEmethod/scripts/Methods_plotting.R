as.numeric_matrix <- function(m,exclude=c()){
  m2 <- apply(m,  2,  function(x) as.numeric(paste(x)))
  colnames(m2) <- colnames(m)
  rownames(m2) <- rownames(m)
  m2=m2[,!colnames(m2)%in% exclude]
  return(m2)
}

plot_colHistogram=function(numeric_matrix,alpha=0.1,highlight=c(),caption='Densities altogether',use_log=FALSE,discrete=FALSE,pseudocount=FALSE){
  numeric_matrix=remove_idfield(numeric_matrix)
  
  numeric_matrix= reshape2::melt(numeric_matrix,id.vars=character())
  if(length(highlight)){
    numeric_matrix$highlight=numeric_matrix$variable%in%highlight
  }else{
    numeric_matrix$highlight=numeric_matrix$variable
  }
  # ERROR:   attempt to replicate an object of type 'closure'
  # set alpha
  #gg1=ggplot(numeric_matrix %>% 
  #             dplyr::group_by(variable) %>% 
  #            dplyr::arrange(value) %>% 
  #             plyr::mutate(cumulative = row_number()),aes(x=value, y=cumulative, color=highlight)) + 
  #  geom_point(size=0.5,alpha=alpha)+
  #  theme(legend.position="none")+xlab("raw signal")+ggtitle("Complete distribution")
  
  
  gg1=ggplot(numeric_matrix,aes(value,color=highlight))+  stat_ecdf(geom = "step")+    theme(legend.position="none")+xlab("raw signal")+ggtitle("Complete distribution")

 
  
  gg01=ggplot(numeric_matrix, aes(value, colour=highlight, group=variable)) + geom_density(bw=1)+
    theme(legend.position="none")+xlab("raw signal")+ggtitle("Complete distribution")
  
  #gg11=ggplot(numeric_matrix %>% 
  #              group_by(variable) %>% 
  #              arrange(value) %>% 
  #              mutate(cumulative = row_number()),aes(x=value, y=cumulative, color=highlight)) + 
  #  geom_point(size=0.5,alpha=alpha)+
  #  theme(legend.position="none")+xlab("raw signal")+ggtitle("Lower .75 quantile of the distribution")+
  #  scale_x_continuous(limits=c(0,quantile(numeric_matrix$value, 0.75,na.rm=TRUE)))
  
  gg11=ggplot(numeric_matrix,aes(value,color=highlight))+  stat_ecdf(geom = "step")+    theme(legend.position="none")+xlab("raw signal")+ggtitle("Lower .75 quantile of the distribution")+
    scale_x_continuous(limits=c(0,quantile(numeric_matrix$value, 0.75,na.rm=TRUE)))
  
  
  gg12=ggplot(numeric_matrix, aes(value, colour=highlight, group=variable)) + geom_density(bw=1)+
    theme(legend.position="none")+xlab("raw signal")+ggtitle("Lower .75 quantile of the distribution")+
    scale_x_continuous(limits=c(0,quantile(numeric_matrix$value, 0.75,na.rm=TRUE)))
  

  
  if(pseudocount){
    numeric_matrix$value=log2(numeric_matrix$value+1)
    lab="log2( signal +1)"
  }else{
    numeric_matrix$value=log2(numeric_matrix$value)
    lab="log2( signal )"
  }
  
 # gg2=ggplot(numeric_matrix %>% 
#               group_by(variable) %>% 
#               arrange(value) %>% 
#               mutate(cumulative = row_number()),aes(x=value, y=cumulative, color=highlight)) + 
#    geom_point(size=0.5,alpha=alpha)+
#    theme(legend.position="none")+xlab(lab)+ggtitle("Log distribution")
  
  gg2=ggplot(numeric_matrix,aes(value,color=highlight))+  stat_ecdf(geom = "step")+    theme(legend.position="none")+xlab(lab)+ggtitle("Log distribution")

  gg02=ggplot(numeric_matrix, aes(value, colour=highlight, group=variable)) + geom_density(bw=1)+
    theme(legend.position="none")+xlab(lab)+ggtitle("Log distribution")
  
  #gg=ggarrange(gg11,gg12,gg13,nrows=1)
  gg=ggarrange(gg01,gg1,gg12,gg11,gg02,gg2,ncol=2,nrow=3)
  return(gg)
  
}
plot_fuzzyConcept=function(interval,fuzzy_concept){
  p=plot(interval,fuzzy_concept[[1]],type='l',ylim=c(0,1.1),col=rgb(red = 0, green = 0, blue = 1, alpha = 1),ylab="probability",xlab="signal")
  for(i in 2:length(fuzzy_concept)){        
    p=p+lines(interval,fuzzy_concept[[i]],type='l', col=rgb(red = 0, green = 0, blue = 1, alpha = 1))          
  }
  p=p+lines(interval,rowSums(fuzzy_concept),type='l', col=rgb(red = 1, green = 0, blue = 0, alpha = 1))          
}


plot_fuzzyConcept_withdata=function(interval,fuzzy_concept,data){
  
  p=plot(interval,fuzzy_concept[[1]],type='l',ylim=c(0,1.1),col=rgb(red = 0, green = 0, blue = 1, alpha = 1),ylab="membership",xlab="signal")
  for(i in 2:length(fuzzy_concept)){        
    p=p+lines(interval,fuzzy_concept[[i]],type='l', col=rgb(red = 0, green = 0, blue = 1, alpha = 1))          
  }
  p=p+lines(interval,rowSums(fuzzy_concept),type='l', col=rgb(red = 1, green = 0, blue = 0, alpha = 1))   
  
  
  den <- apply(data,2,function(x)density(x))
  max=max(unlist(lapply(den,function(x)x$y)))
  
  for(i in 1:length(den)){   
    den[[i]]$y=den[[i]]$y/max
    p=p+lines(den[[i]],type='l', col=rgb(red = 0, green = 1, blue = 0, alpha = 0.1))   
  }
  print(p)
  return(p)
}



control_topRows=function(input_matrix){

  numeric_matrix=remove_idfield(input_matrix)
  
  for( i in 1:10){
    ix=sort(rowSums( numeric_matrix,na.rm=TRUE), index.return=TRUE, decreasing=TRUE)$ix[i]
    hist(unlist(numeric_matrix[ix,]/colSums(numeric_matrix[,],na.rm=TRUE)),main=paste0("Top",i," measured feature (",input_matrix[ix,"ID"],")"),ylab="Number of samples",xlab="Fraction of signals mapped to a single feature",col="royalblue")
  }
  
}


plot_fc_windowmean=function(input_signals,centroid=NULL){
  input_signals=as.data.table(input_signals)
  window_length=1000
  shift=100
  foldchanges=list()
  sds=list()
  signals=input_signals
  #signals=input_signals[order(rowSums(remove_idfield(input_signals),na.rm=TRUE),decreasing=TRUE),]
  for(i in seq(1,(nrow(signals)-window_length),by=shift)){
    small_counts=data.table(remove_idfield(signals[i:(i+window_length),]))
    
    if(is.null(centroid)){
      fcs=lapply(1:floor(ncol(small_counts)/2),function(x) {
        y=x+floor(ncol(small_counts)/2)
        f=log2((small_counts[,..y]+1)/(small_counts[,..x]+1))
        names(f)=paste0("sample",x,"to",y)
        return(f)
      })
    }else{
      fcs=lapply(1:ncol(small_counts),function(x) {
        f=(centroid[i:(i+window_length)])-(small_counts[,..x])
        names(f)=paste0("sample",x,"tocentroid")
        return(f)
      })
    }
    all_fcs=do.call(cbind,fcs)
    melt_fcs=reshape2::melt(all_fcs,id.vars=c())
    foldchanges[[as.character(i)]]=apply(all_fcs,2,mean,na.rm=TRUE)
    sds[[as.character(i)]]=apply(all_fcs,2,sd,na.rm=TRUE)
  }
  
  new_names=names(foldchanges)
  foldchanges=as.data.frame(do.call(rbind,foldchanges))
  foldchanges$start=as.numeric(new_names)
  melt_overview=reshape2::melt(foldchanges,id.vars=c("start"))
  sds=as.data.frame(do.call(rbind,sds))
  sds$start=as.numeric(new_names)
  melt_sub=reshape2::melt(sds,id.vars=c("start"))
  melt_overview=base::merge(melt_overview,melt_sub,by=c("start","variable"))
  
  #melt_overview$value[is.infinite(melt_overview$value)]=NA
  
  gg=(ggplot(melt_overview,aes(x=start,y=value.x,group=variable,color=variable))+geom_line()+ geom_ribbon(aes(ymin=(value.x-value.y), ymax=(value.x+value.y)),color=NA, alpha=0.01)+
        ggtitle(paste("Mean of FC for counts in window of size",window_length,"\n shifted by",shift))+
        ylab("log2FC")+xlab("window start position"))
  factors=melt_overview %>% dplyr::group_by(variable) %>% dplyr::summarize(fc_median=median(value.x))
  gg=gg+geom_hline(data=factors,aes(yintercept = fc_median,color=variable),linetype = "dashed")+theme(legend.position="none")
  print(gg)
  return(factors)
}


