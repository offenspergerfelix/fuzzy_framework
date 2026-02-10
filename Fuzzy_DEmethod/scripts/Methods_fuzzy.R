setClass("FuzzyObject", representation(name = "character",interval = "numeric", fuzzy_concept = "data.table",fuzzy_values="list", main_membership="data.table"),prototype=prototype(name=NULL, interval=numeric(), fuzzy_concept=data.table(), fuzzy_values=list(), main_membership=data.table()))

maxCol_col = inline::cfunction(sig = c(x = "matrix"), body = '
    int nr = INTEGER(getAttrib(x, R_DimSymbol))[0], nc = INTEGER(getAttrib(x, R_DimSymbol))[1]; 
    double *px = REAL(x), *buf = (double *) R_alloc(nr, sizeof(double));
    for(int i = 0; i < nr; i++) buf[i] = R_NegInf;

    SEXP ans = PROTECT(allocVector(INTSXP, nr));
    int *pans = INTEGER(ans);

    for(int j = 0; j < nc; j++) {
        for(int i = 0; i < nr; i++) {
            if(px[i + j*nr] > buf[i]) {
                buf[i] = px[i + j*nr];
                pans[i] = j + 1;
            }
        }
    }

    UNPROTECT(1);
    return(ans);
', language = "C")


transform_rank_to_fuzzy=function(signals_index,rownames,interval,fuzzy_concept){
  ## for transform signal to fuzzy use next line
  #signals_index=match(signals,interval)
  fuzzy_values=fuzzy_concept[signals_index,]
  fuzzy_values$ID=rownames
  return(fuzzy_values)
}

equally_fuzzify=function(signals,IDs,use_rank=TRUE,n_fuzzysets,centers=c(),objectName,doplots=TRUE){

  centers=na.omit(centers)
  signals=remove_idfield(signals)
  signals[signals==Inf]=NA
  signals[signals==-Inf]=NA
  
  # if use_rank -> equal number of objects in every class; n can be modified in centers and interval
  if(use_rank){
    ranks=as.data.table(apply(signals,2,function(x)rank(x)))
    #plot_colHistogram(ranks)
    
    rank_range=seq(from=0,to= max(ranks,na.rm=TRUE))
    diff=(max(signals,na.rm=TRUE)-min(signals,na.rm=TRUE))/ n_fuzzysets
    
    interval=seq(min(signals,na.rm=TRUE), max(signals,na.rm=TRUE),length.out	=length(rank_range))
    if(length(centers)==0){
      centers <- seq(min(signals,na.rm=TRUE)+0.5*diff, max(signals,na.rm=TRUE)-0.5*diff,length.out = n_fuzzysets)
      #centers=centers[-c(1,length(centers))]
      centers=round(centers,1)
    }
    diff=mean(diff(centers))
    fuzzy_concept <- as.data.frame(lapply(centers,function(x)diff*dnorm(interval, mean = x, sd =  diff/2 )))
    names(fuzzy_concept)=centers
    fuzzy_concept[interval<centers[1],1]=1-rowSums(fuzzy_concept[interval<centers[1],-1])
    fuzzy_concept[interval>centers[length(centers)],length(centers)]=1-rowSums(fuzzy_concept[interval>centers[length(centers)],-length(centers)])
    
    
    #plot_fuzzyConcept(interval,fuzzy_concept)
    if(doplots)plot_fuzzyConcept(rank_range,fuzzy_concept)
    
    fuzzy_signals=apply(ranks,2,function(x)transform_rank_to_fuzzy(x,IDs,interval,fuzzy_concept))
    
    
    
  }else{
    interval <- seq(min(signals,na.rm=TRUE), max(signals,na.rm=TRUE), by = .1)
    interval=round(interval,1)
    # Choose the mean as 2.5 and standard deviation as 0.5.
    if(length(centers)==0){
      
      centers <- seq(min(signals,na.rm=TRUE), max(signals,na.rm=TRUE),length.out = n_fuzzysets+2)
      centers=centers[-c(1,length(centers))]
      centers=round(centers,1)
      
    }
    
    diff=mean(diff(centers))
    fuzzy_concept <- as.data.frame(lapply(centers,function(x)diff*dnorm(interval, mean = x, sd =  diff/2 )))
    names(fuzzy_concept)=as.character(centers)
    fuzzy_concept[interval<centers[1],1]=1-rowSums(fuzzy_concept[interval<centers[1],-1])
    fuzzy_concept[interval>centers[length(centers)],length(centers)]=1-rowSums(fuzzy_concept[interval>centers[length(centers)],-length(centers)])

    if(doplots)plot_fuzzyConcept_withdata(interval,fuzzy_concept,signals)
    
    
    fuzzy_signals=apply(signals,2,function(x)transform_rank_to_fuzzy(match(round(x,1),interval),IDs,interval,fuzzy_concept))
    
   
  }
  
  
  main_membership=get_mainmembership_list(fuzzy_signals)
  colnames(main_membership)=names(fuzzy_signals)
  #if(doplots)plot_colHistogram(main_membership,caption="Main membership of the features",discrete=TRUE)
  fuzzyObject=new("FuzzyObject", name =objectName,interval = interval, fuzzy_concept = as.data.table(fuzzy_concept),fuzzy_values=fuzzy_signals, main_membership=as.data.table(main_membership))

  
  return(fuzzyObject)
  
}


height_defuzzify=function(fuzzy_values){
  fuzzy_values=remove_idfield(fuzzy_values)
  return(unlist( rowSums(t(t(fuzzy_values) * as.numeric(names(fuzzy_values))))))
}

height_defuzzify_list=function(fuzzy_values){
  
  return(lapply(fuzzy_values,function(x)height_defuzzify(x)))
}

combine_fuzzy_signals=function(fuzzy_signals,fuzzy_concept=NULL,interval=NULL,defuzzify=FALSE,doplots=FALSE){

  if(defuzzify){
    
    defuzzified= height_defuzzify_list(fuzzy_signals)
    defuzzified=do.call(cbind,defuzzified)
    defuzzified_means=unlist(rowMeans(defuzzified,na.rm=TRUE))
    fuzzy_mean_signals=transform_rank_to_fuzzy(match(round(defuzzified_means,1),interval),rownames(log_signals),interval,fuzzy_concept)
    
    defuzzified_medians=unlist(rowMedians(defuzzified,na.rm=TRUE))
    fuzzy_median_signals=transform_rank_to_fuzzy(match(round(defuzzified_medians,1),interval),rownames(log_signals),interval,fuzzy_concept)
    
    
    output=list()
    output[["mean"]]=fuzzy_mean_signals
    output[["median"]]=fuzzy_median_signals
    return(output)
    
  }else{
    fuzzy_combined_flat=list()
    for(i in names(fuzzy_signals)){
      fuzzy_signals_temp=fuzzy_signals[[i]]
      
      fuzzy_signals_flat=reshape2::melt(fuzzy_signals_temp,id.vars=c("ID"))
      fuzzy_signals_flat$name=i
      fuzzy_combined_flat[[i]]=fuzzy_signals_flat
    }
    fuzzy_combined_flat=do.call(rbind,fuzzy_combined_flat)
#    fuzzy_combined_flat%>%group_by(ID,variable)%>%summarise(sd=sd(value,na.rm = TRUE),mean=mean(value,na.rm = TRUE),.groups="keep")
    
    
    fuzzy_summarised_flat=fuzzy_combined_flat %>% dplyr::group_by(ID,variable) %>% dplyr::summarise(mean=mean(value,na.rm = TRUE), median=median(value,na.rm = TRUE),sd=sd(value,na.rm = TRUE),.groups = "keep")
    
    fuzzy_sd_wide=reshape2::dcast(fuzzy_summarised_flat, ID ~ variable, value.var="sd")
   if(doplots) plot_colHistogram(fuzzy_sd_wide,caption="SD of memberships",discrete=FALSE)
    
    fuzzy_mean_wide= reshape2::dcast(fuzzy_summarised_flat, ID ~ variable, value.var="mean")
    if(doplots)plot_colHistogram(fuzzy_mean_wide,caption="Means of memberships",discrete=FALSE)
    
    fuzzy_median_wide= reshape2::dcast(fuzzy_summarised_flat, ID ~ variable, value.var="median")
    if(doplots)plot_colHistogram(fuzzy_median_wide,caption="Medians of memberships",discrete=FALSE)
    #fuzzy_mean_wide=fuzzy_mean_wide[,!names(fuzzy_mean_wide)%in%"id"]
    #fuzzy_sd_wide=fuzzy_sd_wide[,!names(fuzzy_sd_wide)%in%"id"]
    
    output=list()
    output[["mean"]]=fuzzy_mean_wide
    output[["sd"]]=fuzzy_sd_wide
    output[["median"]]=fuzzy_median_wide
    
    return(output)
    
  }
}


get_mainmembership_dt=function(fuzzy_dt){
  fuzzy_dt=remove_idfield(fuzzy_dt)
  fuzzy_dt[is.na(fuzzy_dt)]=0
  #main_membership=suppressWarnings(unlist(apply(fuzzy_dt,1,which.max)))
  main_membership=maxCol_col(as.matrix(fuzzy_dt))
  main_membership[rowSums(fuzzy_dt)==0]=NA

  return(main_membership)
}
get_mainmembership_list=function(fuzzy_list){

  #fuzzy_list=lapply(fuzzy_list,function(x)replace(x, is.na(x), 0))
  mm_list=lapply(fuzzy_list,function(x)get_mainmembership_dt(x))
  if(length(mm_list)>1){main_membership=as.data.frame(do.call(cbind,mm_list))
  }else{main_membership= as.data.frame(mm_list) }
  return(main_membership)
}

