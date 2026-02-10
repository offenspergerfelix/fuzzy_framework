normalize_minmax <- function(x,min=NULL,max=NULL, na.rm = TRUE) {
  if(is.null(min)&is.null(max)){
    
    return((x- min(x)) /(max(x)-min(x)))
    
  }else{
    return((x-min) /(max-min))
    
  }
}
annotate_network=function(network, fv_regulator, fv_target = NULL, directory_rules=NULL){
    # Backward-compatible call: annotate_network(network, fv, RULES_DIR)
    if(is.null(directory_rules) && is.character(fv_target) && length(fv_target) == 1){
      directory_rules <- fv_target
      fv_target <- fv_regulator
    }
    if(is.null(fv_target)){
      fv_target <- fv_regulator
    }
    classes=names(fv_regulator)
    classes=classes[!classes %in% c("sample","condition","features")]

    if(ncol(network)!=3)stop("ERROR (annotate_network): network not allowed columns: FROM, TO, TYPE")
    names(network)=c("FROM","TO","TYPE")
    fv_regulator=as.data.frame(fv_regulator)
    fv_target=as.data.frame(fv_target)
    if(!all(classes %in% names(fv_target))){
      stop("ERROR (annotate_network): fv_target is missing required class columns. Check input or use annotate_network(network, fv_regulator, fv_target, directory_rules).")
    }
    
    # Ensure one row per feature; aggregate duplicates to avoid non-unique rownames
    if (anyDuplicated(fv_regulator$features)) {
      fv_regulator <- fv_regulator %>%
        dplyr::select(c("features", classes)) %>%
        dplyr::group_by(features) %>%
        dplyr::summarise(dplyr::across(dplyr::all_of(classes), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
    }
    if (anyDuplicated(fv_target$features)) {
      fv_target <- fv_target %>%
        dplyr::select(c("features", classes)) %>%
        dplyr::group_by(features) %>%
        dplyr::summarise(dplyr::across(dplyr::all_of(classes), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
    }

    rownames(fv_regulator)=fv_regulator$features
    rownames(fv_target)=fv_target$features
    
    detailed_edges=cbind(network,fv_regulator[network$FROM,classes]%>%rename_with(~ paste0( .x,".FROM")))
    detailed_edges=cbind(detailed_edges,fv_target[network$TO,classes]%>%rename_with(~ paste0( .x,".TO")))

    #detailed_edges=merge(network,fuzzy_values,by.x="TO",by.y="features",all.x=TRUE)
    #detailed_edges=merge(detailed_edges,fuzzy_values,by.x="FROM",by.y="features",all.x=TRUE, suffixes = c(".TO",".FROM"))

    if(!nrow(detailed_edges)>0){
      warning("ERROR (annotate_network): No overlap of network and fuzzy values")
      
}else{
    #Evaluate Rules

    files_rules=list.files(directory_rules)
    rules=lapply(files_rules,function(x)as.matrix(read.table(file.path(directory_rules, x),header=FALSE,sep="\t")))
    names(rules)=gsub(".tsv","",files_rules)

    # Map common edge type labels to available rule names
    type_map <- c("+" = "activator", "-" = "suppressor",
                  "activator" = "+", "suppressor" = "-")
    for (t in unique(detailed_edges$TYPE)) {
      if (!(t %in% names(rules)) && !is.na(type_map[t]) && (type_map[t] %in% names(rules))) {
        detailed_edges$TYPE[detailed_edges$TYPE == t] <- type_map[t]
      }
    }
    if (!all(unique(detailed_edges$TYPE) %in% names(rules))) {
      stop("ERROR (annotate_network): No matching rule tables for edge TYPE labels. Check rules directory or TYPE values.")
    }
    
    edge_pred=as.data.frame(matrix(NA, nrow = nrow(detailed_edges), ncol = length(classes)))
    for(r in names(rules)){
      edge_pred[detailed_edges["TYPE"]==r,]<- t(apply(detailed_edges[detailed_edges["TYPE"]==r,paste(classes,"FROM",sep=".")], 1, function(row) row %*%  rules[[r]]))
      
    }
    
    
    colnames(edge_pred)=paste(classes,"PRED",sep=".")
    

    #edge_pred=t(as.data.frame(apply(detailed_edges,MARGIN = 1,function(x){
    #    for(r in names(rules)){
   #         if(x["TYPE"]==r){
  #             return( as.numeric(x[paste(classes,"FROM",sep=".")]) %*%  rules[[r]])
 #           }
#
  #      }
 #                    return(rep(0,length(classes))) 
#
   # })))
  #  colnames(edge_pred)=paste(classes,"PRED",sep=".")
    detailed_edges=cbind(detailed_edges,edge_pred)
    rowwise_euclidean <- function(A, B) {
      sqrt(rowSums((A - B)^2))
    }
    pred_cols <- paste(classes, "PRED", sep = ".")
    to_cols   <- paste(classes, "TO", sep = ".")
    
    detailed_edges$pred_diff=rowwise_euclidean(detailed_edges[pred_cols],detailed_edges[to_cols])
    
    detailed_edges$score=1-normalize_minmax(detailed_edges$pred_diff,min=0,max=length(classes)-1)
  #  detailed_edges$pred_diff=apply(detailed_edges,MARGIN=1,function(x)emd_1d(matrix(x[paste(classes,"PRED",sep=".")]),matrix(x[paste(classes,"TO",sep=".")]) ))
 #   detailed_edges$pred_score=1-normalize_minmax(detailed_edges$pred_diff,min=0,max=length(classes)-1)

    #Evaluate Transition

#    edge_fv=t(as.data.frame(apply(detailed_edges,MARGIN = 1,function(x){
#
#    as.numeric(x[paste(classes,"FROM",sep=".")]) %*% t(as.numeric(x[paste(classes,"TO",sep=".")]))
#    
#    })))
#
#
#    colnames(edge_fv)=apply(expand.grid(classes,classes),1,function(x)paste(x,collapse="-"))
#    detailed_edges=cbind(detailed_edges,edge_fv)


  #  detailed_edges$score=detailed_edges$pred_score#detailed_edges$pred_score*detailed_edges$score_fv
    return(detailed_edges)
}
}


plot_annotated_network=function(detailed_edges,fuzzy_values,name="",filter_score=0,edge_color_dict=NULL,save=NULL,width=25,height=25,layout="stress"){
  classes=names(fuzzy_values)
  classes=classes[!classes %in% c("sample","condition","features")]

    library("igraph") 
    library(ggraph)

    nedges=nrow(detailed_edges)
    detailed_edges=detailed_edges%>%filter(score>=filter_score)
    fedges=nrow(detailed_edges)/nedges



    fuzzy_values_net=fuzzy_values[fuzzy_values$features%in%detailed_edges$FROM |fuzzy_values$features%in%detailed_edges$TO ,]
    fuzzy_values_net$condition=NULL
    net=graph_from_data_frame(d=detailed_edges,v=fuzzy_values_net)

    E(net)$width <- E(net)$score  +0.1


    ncolors=100

    cat_per_class=ncolors/(length(classes)-1)
    breaks_per_class=cat_per_class*(0:(length(classes)-1))
    score=rep(0,length(V(net)$name))

    SelectVAttr = function(graph, aName) {
        NamePattern = paste0("^", aName, "$")
        Index = grep(NamePattern, names(vertex_attr(graph)))
        vertex_attr(graph)[[Index]]
    }
    for(i in 1:length(classes)){
    score=score+SelectVAttr(net, classes[i])*(breaks_per_class[i])
    }

    V(net)$color=score



    gg=ggraph(net, layout) +
    ggtitle(paste(name,"\nregulatory edges:",round(fedges,2))) + 
    geom_edge_link(aes(color = TYPE) ,
                    arrow = arrow(
        length = unit(2, "mm")
        ),
        end_cap = circle(10, "mm"),
        start_cap = circle(10, "mm")) +
    geom_label(aes(x=(xend+x)/2, y = (yend+y)/2, label=TYPE,fill=score),size=3, get_edges()) +
    geom_node_point(aes(color=(color)),size=15) +
    geom_node_text(aes(label = name), size = 4,color="azure4",fontface="bold", repel = FALSE) +
    scale_colour_gradient2(low = "darkblue", mid = "white", high = "darkred", midpoint = 50, limits = c(0, 100),breaks=breaks_per_class,labels=classes)+
        scale_fill_binned(low = "white",high = "darkred",na.value = "grey50",limits = c(0, 1))  +
    scale_edge_color_manual(values=edge_color_dict)  +
    theme_graph()

    if(!is.null(save))ggsave(save,plot=gg,width=width,height=height)
    print(gg)
}





find_contextandmarker_features = function(fuzzy_values_condition, cutoff=0.75) {
  filtered_specific_up = fuzzy_values_condition %>% filter((UP) > cutoff)
  filtered_unspecific_up = fuzzy_values_condition %>% filter((UP + up) > cutoff)
  filtered_specific_down = fuzzy_values_condition %>% filter((DOWN) > cutoff)
  filtered_unspecific_down = fuzzy_values_condition %>% filter((DOWN + down) > cutoff)
  
  filtered_list = list(filtered_specific_up, filtered_unspecific_up, filtered_specific_down, filtered_unspecific_down)
  stat_list = lapply(filtered_list, function(x) {
    x %>% group_by(features) %>% summarize(count = n(), condition = paste(sort(condition), collapse = "+"))
  })
  names(stat_list) = c("specific_up", "unspecific_up", "specific_down", "unspecific_down")
  stat_list = lapply(names(stat_list), function(x) {
    t = stat_list[[x]]
    temp = names(t)
    temp[-1] = paste(temp[-1], x, sep = "_")
    names(t) = temp
    t
  })
  stat_df = stat_list %>% purrr::reduce(full_join, by = "features")
  
  ggplot(stat_df, aes(x = count_specific_up, y = count_unspecific_up)) + geom_count()
  
  marker = rbind(
    stat_df %>% dplyr::filter((count_specific_up == 1 & count_unspecific_up == 1)) %>% 
      select(features, condition_specific_up) %>% 
      dplyr::rename(condition = condition_specific_up) %>% 
      add_column(type = "UP"),
    stat_df %>% dplyr::filter((count_specific_down == 1 & count_unspecific_down == 1)) %>% 
      select(features, condition_specific_down) %>% 
      dplyr::rename(condition = condition_specific_down) %>% 
      add_column(type = "DOWN")
  )
  marker = merge(marker, fuzzy_values_condition, by = c("features", "condition"))
  ggplot(marker, aes(x = condition, fill = type)) + geom_bar(stat = "count")
  
  marker$type = NULL
  marker$count = NULL
  context = rbind(filtered_unspecific_up, filtered_unspecific_down)
  
  return(list(marker = marker, context = context))
}

learn_context_networks = function(fv_regulator, fv_target, mapping, network, directory_rules, filter_by = "context", cutoff_feature = 0.75, cutoff_network=0.8,weights=c(0.5,0.25,0.25),make_plots=TRUE,iteration=NULL) {
  conditions = unique(mapping$condition)
  
  fv_target$condition = mapping$condition[match(fv_target$sample, mapping$id)]
  fv_regulator$condition = mapping$condition[match(fv_regulator$sample, mapping$id)]
  
  fv_regulator_condition = fv_regulator %>% group_by(condition, features) %>% 
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  important_regulators = find_contextandmarker_features(fv_regulator_condition)
  
  fv_target_condition = fv_target %>% group_by(condition, features) %>% 
    summarise(across(where(is.numeric), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  important_targets = find_contextandmarker_features(fv_target_condition, cutoff = cutoff_feature)
  
  annotated_networks = sapply(conditions, function(c) {
    fv1 = important_regulators[[filter_by]] %>% filter(condition == c)
    fv2 = important_targets[[filter_by]] %>% filter(condition == c)
    
    ## todo : 
    if (weights[2] !=0 &weights[3]!=0){
      filtered_network = network %>% filter(FROM %in% fv1$features & TO %in% fv2$features)
    }else if(weights[2] != 0){
      filtered_network = network %>% filter(FROM %in% fv1$features)
    }else if(weights[3]!=0){
      filtered_network = network %>% filter(TO %in% fv2$features)
    }else{
      filtered_network=network
    }
   # print(paste("Network size before",nrow(filtered_network)))
    if (nrow(filtered_network) > 0) {
      return(annotate_network(filtered_network, fv1, fv2, directory_rules))
    } else {
      warnings(paste("No edges left for:", c))
    }
  }, simplify = FALSE, USE.NAMES = TRUE)
  not_null_names=names(annotated_networks)[unlist(lapply(annotated_networks,function(x)!is.null(x)))]
  
  result_network=do.call(rbind,lapply(not_null_names,function(x){annotated_networks[[x]]%>%filter(score>cutoff_network)%>%select(FROM,TO,TYPE)%>%mutate(network=x) }))
  
  if(make_plots){
    print(
      ggplot(result_network,aes(x=network))+geom_bar(stat="count")+
        ggtitle(paste("Network size per context, iteration", iteration))
    )
  }
  
  return(list(network=result_network,network_list=annotated_networks,regulators=important_regulators[[filter_by]],targets=important_targets[[filter_by]]))
}

assign_to_best_network = function(fuzzy_values_regulator, fuzzy_values_target, mapping, directory_rules,context_networks, make_plots = TRUE, iteration = NULL,weights=c(0.5,0.25,0.25)) {
  network = context_networks$network %>% group_by(network) %>% mutate(network_size = n())
  
  classes = names(fuzzy_values_regulator)
  classes = classes[!classes %in% c("sample", "condition", "features")]
  
  detailed_edges = network %>%
    mutate(key = 1) %>%
    inner_join(mapping %>% mutate(key = 1), by = "key", relationship="many-to-many") %>%
    select(-key)
  
  fuzzy_values_target_clean = fuzzy_values_target %>% select(-condition)
  fuzzy_values_regulator_clean = fuzzy_values_regulator %>% select(-condition)
  
  detailed_edges = detailed_edges %>%
    left_join(fuzzy_values_target_clean, by = c("TO" = "features", "id" = "sample")) %>%
    left_join(fuzzy_values_regulator_clean, by = c("FROM" = "features", "id" = "sample"), suffix = c(".TO", ".FROM"))
  
  files_rules = list.files(directory_rules)
  rules = lapply(files_rules, function(x) as.matrix(read.table(paste0(directory_rules, x), header = FALSE, sep = "\t")))
  names(rules) = gsub(".tsv", "", files_rules)
  
  edge_pred = as.data.frame(matrix(NA, nrow = nrow(detailed_edges), ncol = length(classes)))
  for (r in names(rules)) {
    edge_pred[detailed_edges["TYPE"] == r, ] = t(apply(detailed_edges[detailed_edges["TYPE"] == r, paste(classes, "FROM", sep = ".")], 1, function(row) row %*% rules[[r]]))
  }
  
  colnames(edge_pred) = paste(classes, "PRED", sep = ".")
  detailed_edges = cbind(detailed_edges, edge_pred)
  detailed_edges = na.omit(detailed_edges)
  
  rowwise_euclidean = function(A, B) {
    sqrt(rowSums((A - B)^2))
  }
  pred_cols = paste(classes, "PRED", sep = ".")
  to_cols = paste(classes, "TO", sep = ".")
  
  
  
  
  detailed_edges$pred_diff = rowwise_euclidean(detailed_edges[pred_cols], detailed_edges[to_cols])
  detailed_edges$score = 1 - normalize_minmax(detailed_edges$pred_diff, min = 0, max = length(classes) - 1)
  
  
  ####new block compare regulator and targets to mean 
  
  regulators_scores=context_networks$regulators %>%
    left_join(fuzzy_values_regulator_clean, by = c("features" = "features"), suffix = c(".context", ".sample"), relationship="many-to-many")
  
  regulators_scores$pred_diff = rowwise_euclidean(regulators_scores[ paste(classes, "context", sep = ".")], regulators_scores[ paste(classes, "sample", sep = ".")])
  regulators_scores$score = 1 - normalize_minmax(regulators_scores$pred_diff, min = 0, max = length(classes) - 1)
  regulators_summary= regulators_scores%>% group_by(condition, sample) %>% 
    summarise(regulator_score = mean(score),.groups="keep")%>%ungroup()
  
  targets_scores=context_networks$targets %>%
    left_join(fuzzy_values_target_clean, by = c("features" = "features"), suffix = c(".context", ".sample"), relationship="many-to-many")
  
  targets_scores$pred_diff = rowwise_euclidean(targets_scores[ paste(classes, "context", sep = ".")], targets_scores[ paste(classes, "sample", sep = ".")])
  targets_scores$score = 1 - normalize_minmax(targets_scores$pred_diff, min = 0, max = length(classes) - 1)
  targets_summary= targets_scores%>% group_by(condition, sample) %>% 
    summarise(target_score = mean(score),.groups="keep")%>%ungroup()
  
  network_summary = detailed_edges %>% group_by(id, network) %>% 
    summarise(network_score = mean(score), origin = unique(condition), network_size = unique(network_size), .groups = "drop")
  
  
  sample_summary=network_summary%>%left_join(regulators_summary, by = c("id" = "sample", "network" = "condition")) %>%
    left_join(targets_summary, by = c("id" = "sample", "network" = "condition"))
  
  sample_summary$mean_score=sample_summary$network_score*weights[1]+sample_summary$regulator_score*weights[2]+sample_summary$target_score*weights[3]
  
  if (make_plots) {
    print(
      ggplot(sample_summary, aes(y = mean_score, x = as.factor(network), group = id, color = origin)) +
        geom_line(alpha = 0.05) + facet_wrap(. ~ origin) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        ggtitle(paste("Score per sample, iteration", iteration))
    )
  }
  
  before_entries = sample_summary %>% filter(network==origin)
  score_before = mean(before_entries$mean_score)
  
  
  best_entries = sample_summary %>% group_by(id) %>% slice_max(order_by = mean_score, n = 1, with_ties = FALSE)
  score_overall = mean(best_entries$mean_score)
  
  if (make_plots) {
    print(
      ggplot(best_entries, aes(y = mean_score, x = as.factor(paste(network,"\n",origin)))) +
        geom_boxplot() +
        facet_wrap(.~network,scale="free_x")+
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        ggtitle(paste("Score per transition (best entries), iteration", iteration))
    )
  }
  
  if (make_plots) {
    print(
      ggplot(best_entries, aes(y = mean_score, x = as.factor(network))) +
        geom_boxplot() + geom_hline(yintercept = score_overall, color = "red") +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        ggtitle(paste("Score per context, iteration", iteration))
    )
  }
  
  confusion = best_entries %>% group_by(network, origin) %>% summarise(count = n(), .groups = "drop")
  confusion_scaled = confusion %>% group_by(origin) %>% mutate(count = count / sum(count))
  
  if (make_plots) {
    print(
      ggplot(confusion_scaled, aes(x = network, y = origin, fill = count)) +
        geom_tile() + geom_text(aes(label = round(count, 2)), color = "white") +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        ggtitle(paste("Label transfer, iteration", iteration))
    )
  }
  
  label_diff=sum(((confusion)%>%filter(origin!=network))$count)/nrow(mapping)
  return(list(new_mapping = best_entries, score = score_overall,score_before=score_before, confusion_matrix = confusion,label_diff=label_diff))
}


run_em=function(regulator_values,target_values,context_mapping,full_network,directory_rules,cutoff_feature=0.66,cutoff_network=0.8,weights=c(0.5,0.25,0.25),cutoff_diff=0.05,max_iter=10,make_plots=TRUE){
  
  
  stats_names <- c("iteration", "score", "label_diff","n_edges")
  stats <- data.frame(matrix(ncol = length(stats_names), nrow = 0))
  colnames(stats) <- stats_names
  
  
  iteration=1
  while(iteration>0){
    print(paste("---starting iteration",iteration,"------"))
    
    context_networks=learn_context_networks(regulator_values,target_values,context_mapping,full_network,directory_rules=directory_rules,cutoff_feature =cutoff_feature,cutoff_network=cutoff_network,weights=weights,make_plots=make_plots)
    
    results=assign_to_best_network(fuzzy_values_regulator=regulator_values,fuzzy_values_target=target_values,mapping=context_mapping,context_networks=context_networks,directory_rules=directory_rules ,iteration=iteration,weights=weights,make_plots=make_plots)
    
    
    stats[nrow(stats)+1, ] <- c(iteration, results$score, results$label_diff,nrow(context_networks$network))
    print(paste("Score of the iteration:", round(results$score,3),"; Score before iteration:", round(results$score_before,3), "; Label diff:", results$label_diff))
    
    if( results$label_diff < cutoff_diff | iteration >= max_iter)iteration=0 #break
    else iteration=iteration+1
    
    context_mapping=results$new_mapping%>%select(id,network)%>%rename(condition=network)
  }
  
  return(list(networks=context_networks,mapping=context_mapping,assignment=results,stats=stats))
}
