```{r}

mapping_mirna_wide=mapping_mirna %>%pivot_wider(names_from =sample_type,values_from = sample_ID)
mapping_mirna_wide=mapping_mirna_wide[lapply(mapping_mirna_wide$`Solid Tissue Normal`,length)==1 & lapply(mapping_mirna_wide$`Primary Tumor`,length)==1,]


mirna_normal=mirna[,unlist(mapping_mirna_wide$`Solid Tissue Normal`)]
mirna_tumor=mirna[,unlist(mapping_mirna_wide$`Primary Tumor`)]

mirna_fc=log2(mirna_normal+1) -log2(mirna_tumor+1)

rownames(mirna_fc)=mirna$id
mean=apply(mirna_fc,MARGIN = 1,function(x)mean(x,na.rm=TRUE))
sd=apply(mirna_fc,MARGIN = 1,function(x)sd(x,na.rm=TRUE))
mirna_fc=(mirna_fc-mean)/sd
plot(apply(mirna_fc,MARGIN = 1,mean),apply(mirna_fc,MARGIN = 1,sd))




names(mirna_fc)=unlist(mapping_mirna_wide$submitter_ID)

mirna_fc$id=rownames(mirna_fc)

mirna_long=mirna_fc %>% pivot_longer(!id, names_to = "sample", values_to = "count")
mirna_merged=merge(mirna_long,mapping_mirna_wide[,c("project","submitter_ID")],by.x="sample",by.y="submitter_ID")


fc_trap=generate_fuzzy_concepts(params=list(c(-5.25,-4.75,-3.25,-2.75),c(-3.25,-2.75,-1.25,-.75),c(-1.25,-.75,.75,1.25),c(.75,1.25,2.75,3.25),c(2.75,3.25,4.75,5.25)) ,type="trap",interval=seq(-4,4,by=0.01), names = c("DOWN","down","NEUTRAL","up","UP"))
plot_fc(fc_trap)
fv_trap=fuzzify_data(mirna_merged,fc_trap,col_value="count",col_feature="id",col_sample="sample",col_condition="project",zero_to=NULL)
fuzzy_values=transform_to_wide(fv_trap)
head(fuzzy_values)
```
```{r}
fv_trap_condition=fv_trap%>%group_by(condition,features,set)%>%  summarise(membership= mean(membership, na.rm = TRUE))


ggplot(fv_trap_condition,aes(x=membership,fill=set))+geom_histogram()+facet_grid(set~condition)

```


```{r}

fuzzy_values_condition=fuzzy_values%>%group_by(condition,features)%>%  summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)))
DT::datatable(fuzzy_values_condition,options = list(scrollX = TRUE))


edge_pred=t(as.data.frame(apply(detailed_edges,MARGIN = 1,function(x){
  for(r in names(rules)){
    if(x["TYPE"]==r){
      return( as.numeric(x[paste(classes,"FROM",sep=".")]) %*%  rules[[r]])
    }
    
  }
  return(rep(0,length(classes))) 
  
})))



colnames(edge_pred)=paste(classes,"PRED",sep=".")
detailed_edges=cbind(detailed_edges,edge_pred)


# Define a faster EMD function for vectors (avoiding row-wise loops)
emd_1d_fast <- function(v1, v2) {
  sum(abs(cumsum(v1) - cumsum(v2)))
}

# Extract the relevant columns in a vectorized way
pred_cols <- paste(classes, "PRED", sep = ".")
to_cols   <- paste(classes, "TO", sep = ".")

#.Compute EMD efficiently for all rows at once
detailed_edges$pred_diff <- mapply(
  emd_1d_fast,
  split(detailed_edges[pred_cols], seq(nrow(detailed_edges))),  # Extract row-wise vectors efficiently
  split(detailed_edges[to_cols], seq(nrow(detailed_edges)))
)





library(data.table)


# Define a fast Euclidean distance function
euclidean_dist_fast <- function(v1, v2) {
  sqrt(sum((v1 - v2)^2))
}

# Convert to data.table for better performance
setDT(detailed_edges)

# Define relevant columns


# Compute Euclidean distance efficiently for all rows
detailed_edges[, pred_diff := euclidean_dist_fast(unlist(.SD[, pred_cols, with = FALSE]), 
                                                  unlist(.SD[, to_cols, with = FALSE])), 
               by = 1:nrow(detailed_edges)]


emd_1d <- function(v1, v2) {
  cumsum_v1 <- cumsum(v1)
  cumsum_v2 <- cumsum(v2)
  
  emd <- sum(abs(cumsum_v1 - cumsum_v2))
  return(emd)
}


detailed_edges$pred_diff=apply(detailed_edges,MARGIN=1,function(x)emd_1d(matrix(x[paste(classes,"PRED",sep=".")]),matrix(x[paste(classes,"TO",sep=".")]) ))
detailed_edges$score=1-normalize_minmax(detailed_edges$pred_diff,min=0,max=length(classes)-1)



```{r setup, include=FALSE}


find_contextandmarker_features=function(fuzzy_values_condition,cutoff=0.75){
  
  filtered_specific_up=fuzzy_values_condition%>%filter((UP)>cutoff )
  filtered_unspecific_up=fuzzy_values_condition%>%filter((UP+up)>cutoff )
  
  filtered_specific_down=fuzzy_values_condition%>%filter((DOWN)>cutoff )
  filtered_unspecific_down=fuzzy_values_condition%>%filter((DOWN+down)>cutoff )
  
  filtered_list=list(filtered_specific_up,filtered_unspecific_up,filtered_specific_down,filtered_unspecific_down)
  stat_list=lapply(filtered_list,function(x)x%>%group_by(features)%>%summarize(count=n(),condition=paste(sort(condition), collapse="+")))
  names(stat_list)=c("specific_up","unspecific_up","specific_down","unspecific_down")
  stat_list=lapply(names(stat_list),function(x){
    t=stat_list[[x]]
    temp=names(t)
    temp[-1]=paste(temp[-1],x,sep="_")
    names(t)=temp
    t
  })
  stat_df=stat_list%>% purrr::reduce(full_join, by = "features")
  
  ggplot(stat_df,aes(x=count_specific_up,y=count_unspecific_up))+geom_count()
  
  marker=rbind(
    stat_df%>%dplyr::filter((count_specific_up==1&count_unspecific_up==1))%>%select(features,condition_specific_up)%>%dplyr::rename(condition = condition_specific_up) %>% add_column(type="UP"),
    stat_df%>%dplyr::filter((count_specific_down==1&count_unspecific_down==1))%>%select(features,condition_specific_down)%>%dplyr::rename(condition = condition_specific_down) %>% add_column(type="DOWN")
  )
  marker=merge(marker,fuzzy_values_condition,by=c("features","condition"))
  ggplot(marker,aes(x=condition,fill=type))+geom_bar(stat="count")
  
  marker$type=NULL
  marker$count=NULL
  context=rbind(filtered_unspecific_up,filtered_unspecific_down)
  
  return(list(marker=marker,context=context))
}


learn_context_networks=function(fv_regulator,fv_target,mapping,network,directory_rules,filter_by="context",cutoff_feature=0.75){
  conditions=unique(mapping$condition)
  
  fv_target$condition=mapping$condition[match(fv_target$sample,mapping$id)]
  fv_regulator$condition=mapping$condition[match(fv_regulator$sample,mapping$id)]
  
  fv_regulator_condition=fv_regulator%>%group_by(condition,features)%>%  summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)))
  important_regulators=find_contextandmarker_features(fv_regulator_condition)
  
  fv_target_condition=fv_target%>%group_by(condition,features)%>%  summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)))
  important_targets=find_contextandmarker_features(fv_target_condition,cutoff = cutoff_feature)
  
  
  annotated_networks=sapply(conditions,function(c){
    
    fv1=important_regulators[[filter_by]]%>%filter(condition == c)
    fv2=important_targets[[filter_by]]%>%filter(condition == c)
    filtered_network=network%>%filter(FROM %in% fv1$features & TO %in% fv2$features)
    if(nrow(network)>0){
      return(annotate_network(filtered_network,fv1,fv2,directory_rules))
    }else{
      warnings(paste("No edges left for:",c))
    }
    
    
  },simplify = FALSE,USE.NAMES = TRUE)
  
  return(annotated_networks)
}



assign_to_best_network=function(fuzzy_values_regulator,fuzzy_values_target,mapping,directory_rules,network,make_plots=TRUE,iteration=NULL){
  network=network%>%group_by(network)%>%mutate(network_size=n())
  
  classes=names(fuzzy_values_regulator)
  classes=classes[!classes %in% c("sample","condition","features")]
  
  
  #    detailed_edges=do.call(rbind, lapply(1:nrow(mapping),function(c) cbind(network,rbind(mapping[rep(c,nrow(network))   ,]    ))))
  #    detailed_edges=merge(detailed_edges,fuzzy_values_target%>% select(!condition),by.x=c("TO","id"),by.y=c("features","sample"))
  #    detailed_edges=merge(detailed_edges,fuzzy_values_regulator%>% select(!condition),by.x=c("FROM","id"),by.y=c("features","sample"), suffixes = c(".TO",".FROM"))
  
  
  detailed_edges <- network %>%
    mutate(key = 1) %>%  
    inner_join(mapping %>% mutate(key = 1), by = "key") %>% 
    select(-key) 
  
  fuzzy_values_target_clean <- fuzzy_values_target %>% select(-condition)
  fuzzy_values_regulator_clean <- fuzzy_values_regulator %>% select(-condition)
  
  detailed_edges <- detailed_edges %>%
    left_join(fuzzy_values_target_clean, by = c("TO" = "features", "id" = "sample")) %>%
    left_join(fuzzy_values_regulator_clean, by = c("FROM" = "features", "id" = "sample"), suffix = c(".TO", ".FROM"))
  
  
  files_rules=list.files(directory_rules)
  rules=lapply(files_rules,function(x)as.matrix(read.table(paste0(directory_rules,x),header=FALSE,sep="\t")))
  names(rules)=gsub(".tsv","",files_rules)
  
  
  
  edge_pred=as.data.frame(matrix(NA, nrow = nrow(detailed_edges), ncol = length(classes)))
  for(r in names(rules)){
    edge_pred[detailed_edges["TYPE"]==r,]<- t(apply(detailed_edges[detailed_edges["TYPE"]==r,paste(classes,"FROM",sep=".")], 1, function(row) row %*%  rules[[r]]))
    
  }
  
  
  colnames(edge_pred)=paste(classes,"PRED",sep=".")
  detailed_edges=cbind(detailed_edges,edge_pred)
  detailed_edges=na.omit(detailed_edges)
  rowwise_euclidean <- function(A, B) {
    sqrt(rowSums((A - B)^2))
  }
  pred_cols <- paste(classes, "PRED", sep = ".")
  to_cols   <- paste(classes, "TO", sep = ".")
  
  detailed_edges$pred_diff=rowwise_euclidean(detailed_edges[pred_cols],detailed_edges[to_cols])
  
  detailed_edges$score=1-normalize_minmax(detailed_edges$pred_diff,min=0,max=length(classes)-1)
  
  
  network_summary=detailed_edges%>%group_by(id,network)%>%summarise(mean_score=mean(score),origin=unique(condition),network_size=unique(network_size) ,.groups="drop")
  
  
  if(make_plots){print(
    ggplot(network_summary,aes(y=mean_score,x=as.factor(network),group=id,color=origin))+geom_line(alpha=0.05)+facet_wrap(.~origin)+
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+ggtitle(paste("Score per sample, iteration",iteration))
  )}
  
  best_entries <- network_summary %>%
    group_by(id) %>%
    slice_max(order_by = mean_score, n = 1)
  
  score_overall=mean(best_entries$mean_score)
  
  if(make_plots){print(
    ggplot(best_entries,aes(y=mean_score,x=as.factor(network)))+geom_boxplot()+geom_hline(yintercept=score_overall,color="red") +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
      ggtitle(paste("Score per context, iteration",iteration))
  )}
  
  confusion=best_entries%>%group_by(network,origin)%>%summarise(count=n(),.groups="drop")
  confusion_scaled=confusion%>%group_by(origin)%>%mutate(count=count/sum(count))
  
  if(make_plots){print(
    ggplot(confusion_scaled,aes(x=network,y=origin,fill=count))+geom_tile()+ geom_text(aes(label=round(count,2)),color="white")+
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
      ggtitle(paste("Label transfer, iteration",iteration))
  )}
  return(list(new_mapping=best_entries,score=score_overall,confusion_matrix=confusion))
}




```