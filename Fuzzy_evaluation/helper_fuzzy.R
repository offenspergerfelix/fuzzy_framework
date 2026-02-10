library(tidyverse)
generate_fuzzy_concepts=function(params=list(c(-4,-2,0),c(-2,0,2),c(0,2,4)),interval=seq(-10,10,by=0.01),names=NULL,type="tri",open_sides=TRUE,scale=TRUE){
  df_list=list()
  for(pi in 1:length(params)){
    #get parameters per fuzzy set
    p=params[[pi]]
    #build function for fuzzy set
    if(type=="tri"){
      y=rep(0,length(interval))
      
      s_interval=interval[interval>= p[1]&interval < p[2]]
      y[interval>= p[1]&interval < p[2]]= (s_interval-p[1])/(p[2]-p[1])
      s_interval=interval[interval>= p[2]&interval < p[3]]
      y[interval>= p[2]&interval < p[3]]= (p[3]-s_interval)/(p[3]-p[2])
      
      
      #      y=y*(p[2]-p[1])
    }else if(type=="trap"){
      
      y=rep(0,length(interval))
      
      s_interval=interval[interval>= p[1]&interval < p[2]]
      y[interval>= p[1]&interval < p[2]]= (s_interval-p[1])/(p[2]-p[1])
      
      y[interval>= p[2]&interval < p[3]]=1
      
      s_interval=interval[interval>= p[3]&interval < p[4]]
      y[interval>= p[3]&interval < p[4]]= (p[4]-s_interval)/(p[4]-p[3])
      
      
    }else if(type=="gauss"){
      y=dnorm(interval,mean=p[1],sd=p[2])
      #here the max is not p[2]
      p[2]=p[1]
    }else if(type=="crisp"){
      y=rep(0,length(interval))
      y[interval>=p[1]&interval<p[2]]=1
    }else{
      print("No type selected")
    }
    #set left and right open
    if(scale) y=y/max(y)
    
    if(open_sides){
      if(pi==1){
        y[interval<p[2]]=1
      }
      if(pi==length(params)){
        y[interval>=p[2]]=1
        
      }
    }
    
    if(scale) y=y/max(y)
    
    #name the fuzzy sets
    
    if(is.null(names)){
      df_list[[length(df_list)+1]]=data.frame(x=interval,y=y,set=paste0("FC",length(df_list)))
      
    }else{
      df_list[[length(df_list)+1]]=data.frame(x=interval,y=y,set=names[pi])
    }
    
  }
  fuzzy_concept=as.data.frame(do.call(rbind,df_list))
  return(fuzzy_concept)
}


plot_fc=function(fc){
  ggplot(fc,aes(x=x,y=y,color=set))+geom_line()+
    xlab("interval")+ylab("membership")
}


fuzzify_data=function(data_in,fuzzy_concept,col_value=2,col_feature=1,col_sample=1,col_condition=7,zero_to=c(0,1,0)){
  
  x=unlist(data_in[,col_value])
  #print(x)
  diff=abs(outer(-fuzzy_concept$x, x, "+"))
  df_out=lapply(1:ncol(diff),function(n){
    xn=diff[,n]
    df=fuzzy_concept[which(xn == min(xn)),]
    n_df=nrow(df)
    names(df)=c("signal","membership","set","signal_in")
    df$signal_in=rep(x[n],n_df)
    df$features=rep(data_in[x,col_feature],n_df)
    if(!is.na(col_condition))df$condition=rep(data_in[x,col_condition],n_df)
    if(!is.na(col_sample))df$sample=rep(data_in[x,col_sample],n_df)
    df
  })
  if(!is.null(zero_to)){
   # print("Used zero_to in fuzzify data")
    df_out=lapply(df_out,function(x){
      if(all(x$signal==0)){
        x$y=zero_to
      }
      x
    })
  }
#  df_out=lapply(1:length(df_out),function(x){
#    temp=df_out[[x]]
#    names(temp)=c("signal","membership","set","signal_in")
#    temp$features=rep(data_in[x,col_feature],temp(df))
#    if(!is.na(col_condition))temp$condition=data_in[x,col_condition]
#    if(!is.na(col_sample))temp$sample=data_in[x,col_sample]
#    temp
#  })
  
  fuzzy_values=as.data.frame(do.call(rbind,df_out))
  
  return(fuzzy_values)
}

fuzzify_data=function(data_in,fuzzy_concept,col_value=2,col_feature=1,col_sample=1,col_condition=7,zero_to=c(0,1,0)){
  
  data_in=as.data.frame(data_in)
  x=unlist(data_in[,col_value])
  
  x[is.na(x)]=0
  #print(x) 
  
  diff=abs(outer(-(fuzzy_concept$x[fuzzy_concept$set==fuzzy_concept$set[1]]), x, "+"))
  rowmin=unlist(apply(diff, 2, FUN = which.min))
  set_mems= lapply(unique(fuzzy_concept$set),function(s){
    set_mem=fuzzy_concept[fuzzy_concept$set==s,]
    df=set_mem[rowmin,]
    names(df)=c("signal","membership","set")
    df$signal_in=x
    df$features=unlist(data_in[,col_feature])
    if(!is.na(col_condition))df$condition=unlist(data_in[,col_condition])
    if(!is.na(col_sample))df$sample=unlist(data_in[,col_sample])
    df
  })
  
  fuzzy_values=as.data.frame(do.call(rbind,set_mems))
  
  return(fuzzy_values)
}
calculate_gini=function(fuzzy_values){
  #gini index
  gini_values <- fuzzy_values %>%
    dplyr::group_by(set, condition) %>%
    dplyr::summarize(y_sum = sum(membership), .groups = 'drop') %>%
    dplyr::group_by(set) %>%
    dplyr::summarize(metric = 1 - sum((y_sum / sum(y_sum))^2),weight=sum(y_sum), .groups = 'drop')
  
  
  gini_values$type="gini"
  gini_values=rbind(gini_values,data.frame(set="total",metric=  sum( gini_values$metric* (gini_values$weight/sum(gini_values$weight)) ,na.rm=TRUE),weight=1,type="gini_total"))
  gini_values$weight=NULL
  
  
  gini_values
}

mean_fuzzy_dist=function(fv,classes,plot=FALSE){
  
  fdist=list()
  for(x in 1:nrow(fv)){
    for(y in 1:nrow(fv)){
      dist=emdist::emd2d(matrix(fv[x,classes]),matrix(fv[y,classes]))
      fdist[[length(fdist)+1]]=unlist(c(fv[x,"features"],fv[x,"sample"],fv[x,"condition"],fv[y,"features"],fv[y,"sample"],fv[y,"condition"],dist))
      
    }
  }
  fuzzy_dist=as.data.frame(do.call(rbind, fdist))
  names(fuzzy_dist)=c("features","sample1","condition1","feature2","sample2","condition2","dist")
  fuzzy_dist$dist=as.numeric(fuzzy_dist$dist)
  fuzzy_dist$same_sample=(fuzzy_dist$sample1==fuzzy_dist$sample2)
  fuzzy_dist$same_condition=(fuzzy_dist$condition1==fuzzy_dist$condition2)
  fuzzy_dist=fuzzy_dist%>%filter(same_sample==FALSE)
  if(plot)print(ggplot(fuzzy_dist,aes(x=same_condition,y=dist))+geom_violin(scale="count"))
  
  distances=fuzzy_dist%>%group_by(features,same_condition)%>% summarize(mean_dist=mean(dist),.groups="keep")%>%ungroup()
  
  
  distances$comparison="within_conditions"
  distances$comparison[distances$same_condition==FALSE]="between_conditions"
  distances$same_condition=NULL
  distances=distances%>%pivot_wider(names_from="comparison",values_from="mean_dist")
  distances
}

calculate_uniformity <- function(fuzzy_values) {
  # Summarize membership per set
  counts <- fuzzy_values %>%
    dplyr::group_by(set) %>%
    dplyr::summarize(y_sum = sum(membership, na.rm = TRUE), .groups = "drop")
  
  # Number of sets (k)
  k <- nrow(counts)
  
  # Relative proportions
  proportions <- counts$y_sum / sum(counts$y_sum)
  
  # Uniformity measure U
  U <- (1 / k) * sum((proportions - 1/k)^2)
  
  return(U)
}

calculate_prop_fuzzysets <- function(fuzzy_values) {
  counts=fuzzy_values %>%dplyr::group_by(set) %>%
    dplyr::summarize(y_sum = sum(membership,na.rm=TRUE), .groups = 'drop')
  min(counts$y_sum/sum(counts$y_sum))
}

transform_to_wide=function(fv_long){
  
  fuzzy_values=fv_long%>%
    dplyr::select(c(membership,set,features,sample,condition))%>%
    pivot_wider(
      names_from = set,
      values_from = membership
    )
  return(fuzzy_values)
  
}


compute_pvalues=function(pw_freq,pw_size,cutoffs=c(0,4,10,50,100,10000)){
  pw_freq[is.na(pw_freq)]=0
  pvals=rep(1,length(pw_freq))
  
  cuts=cut(pw_size,cutoffs)
  
  for(c in unique(cuts)){
    
    pwf=pw_freq[cuts==c]
    pw_zscore=rep(0,length(pwf))
    pwf[is.na(pwf)]=0
    
    pw_zscore[pwf!=0]=(pwf[pwf!=0]-mean(pwf[pwf!=0]))/sd(pwf[pwf!=0])
    cdf=ecdf(abs(pw_zscore))
    pval=unlist(lapply(pw_zscore,function(x)1-cdf(x)))
    pval[pw_zscore<0]=1
    pvals[cuts==c]=pval
  }
  
  pvals[pw_freq==0]=1
  
  
  return(pvals)
}

compute_hypergeom=function(pw_freq){
  
  return(phyper(n[1], n[2], n[3], n[4], lower.tail=FALSE))
}


get_pathway_memberships=function(fv_results,pathways){
  memberships_pw=data.frame(matrix(ncol = 5, nrow = 0))
  names(memberships_pw)=c("pw_name","pw_freq","pw_membership","pw_size","set_membership")
  for(p in unique(pathways$term)){
    genes=unlist(pathways$gene[pathways$term==p])
    n_genes=length(genes)
    membership_pw=sum(fv_results$membership[fv_results$feature %in% genes])
    membership_set=sum(fv_results$membership)
    freq=membership_pw/n_genes
    memberships_pw[nrow(memberships_pw)+1,]=c(p,freq,membership_pw,n_genes,membership_set)
  }
  memberships_pw[,-1]=apply(memberships_pw[,-1],2,as.numeric)
  
  memberships_pw$p_value=compute_pvalues(memberships_pw$pw_freq,memberships_pw$pw_size)
  memberships_pw$p_adjusted=p.adjust(memberships_pw$p_value, method="BH")
  
  return(memberships_pw)
}
