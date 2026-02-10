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
    if(scale)y=y/max(y)
    
    if(open_sides){
      if(pi==1){
        y[interval<p[2]]=1
      }
      if(pi==length(params)){
        y[interval>=p[2]]=1
        
      }
    }
    
    if(scale)y=y/max(y)
    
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


plot_fc=function(fc,fc_names,color_key=NULL,xlim=NULL){
  fc$set=factor(fc$set,levels=fc_names)
  
  gg=ggplot(fc,aes(x=x,y=y,color=set))+geom_line()+
    xlab("interval")+ylab("membership")
  if(!is.null(color_key))gg=gg+scale_color_manual(values=color_key)
  if(!is.null(xlim))gg=gg+xlim(xlim)
  
  gg
}

trap_mu_open <- function(x, a, b, c, d, open_left = FALSE, open_right = FALSE) {
  mu <- pmax(pmin(pmin((x - a) / (b - a), 1), (d - x) / (d - c)), 0)
  if (open_left)  mu[x <= b] <- 1
  if (open_right) mu[x >= c] <- 1
  mu
}

make_fuzzy_df <- function(fs, i, j, w, interval = seq(0, 20, by = 0.01)) {
  params <- lapply(0:(fs - 1), function(k) {
    step   <- (j / 2 + w)
    center <- i + (k - (fs - 1) / 2) * step
    c(
      center - w / 2 - j / 2,
      center - w / 2,
      center + w / 2,
      center + w / 2 + j / 2
    )
  })

  map_dfr(seq_along(params), function(s) {
    a <- params[[s]][1]; b <- params[[s]][2]; c <- params[[s]][3]; d <- params[[s]][4]
    open_left  <- (s == 1)
    open_right <- (s == fs)

    tibble(
      x   = interval,
      set = s,
      mu  = trap_mu_open(interval, a, b, c, d, open_left = open_left, open_right = open_right),
      i   = i,
      j   = j,
      w   = w
    )
  })
}

fuzzify_data=function(data_in,params,type,open_sides=TRUE,scale=TRUE,names=NULL,col_value=2,col_features=1,col_sample=NULL,col_condition=NULL){
  
  x_vals <- data_in[[col_value]]
  if(!is.numeric(x_vals)){
    x_vals <- as.numeric(x_vals)
  }
  if(any(is.na(x_vals))){
    x_vals[is.na(x_vals)] <- 0
  }
  fv=generate_fuzzy_concepts(params=params ,type=type,interval=x_vals, names = names,open_sides=open_sides,scale=scale)
  names(fv)=c("signal","membership","set")
  fv$signal_in <- fv$signal
  fv=lapply(unique(fv$set),function(x){
    temp=fv[fv$set==x,]
    temp$features=data_in[[col_features]]
    if(!is.null(col_sample))temp$sample=data_in[[col_sample]]
    if(!is.null(col_condition))temp$condition=data_in[[col_condition]]
    temp
  })

  return(do.call(rbind,fv))
  
}
#fuzzify_data=function(data_in,fuzzy_concept,col_value=2,col_feature=1,col_sample=1,col_condition=7,zero_to=c(0,1,0)){
#  
#  x=unlist(data_in[,col_value])
#  #print(x)
#  diff=abs(outer(-fuzzy_concept$x, x, "+"))
#  df_out=lapply(1:ncol(diff),function(n){
#    xn=diff[,n]
#    df=fuzzy_concept[which(xn == min(xn)),]
#    n_df=nrow(df)
#    names(df)=c("signal","membership","set","signal_in")
#    df$signal_in=rep(x[n],n_df)
#    df$features=rep(data_in[x,col_feature],n_df)
#    if(!is.na(col_condition))df$condition=rep(data_in[x,col_condition],n_df)
#    if(!is.na(col_sample))df$sample=rep(data_in[x,col_sample],n_df)
#    df
#  })
#  if(!is.null(zero_to)){
#    # print("Used zero_to in fuzzify data")
#    df_out=lapply(df_out,function(x){
#      if(all(x$signal==0)){
#        x$y=zero_to
#      }
#      x
#    })
#  }
  #  df_out=lapply(1:length(df_out),function(x){
  #    temp=df_out[[x]]
  #    names(temp)=c("signal","membership","set","signal_in")
  #    temp$features=rep(data_in[x,col_feature],temp(df))
  #    if(!is.na(col_condition))temp$condition=data_in[x,col_condition]
  #    if(!is.na(col_sample))temp$sample=data_in[x,col_sample]
  #    temp
  #  })
  
#  fuzzy_values=as.data.frame(do.call(rbind,df_out))
#  
#  return(fuzzy_values)
#}

#fuzzify_data=function(data_in,fuzzy_concept,col_value=2,col_feature=1,col_sample=1,col_condition=7,zero_to=c(0,1,0),fc_wide=FALSE){
#  if(fc_wide)fuzzy_concept$set="combined"
#  data_in=as.data.frame(data_in)
#  x=unlist(data_in[,col_value])
#  
#  x[is.na(x)]=0
#  #print(x) 
#  
#  diff=abs(outer(-(fuzzy_concept$x[fuzzy_concept$set==fuzzy_concept$set[1]]), x, "+"))
#  rowmin=unlist(apply(diff, 2, FUN = which.min))
#  set_mems= lapply(unique(fuzzy_concept$set),function(s){
#    set_mem=fuzzy_concept[fuzzy_concept$set==s,]
#    df=set_mem[rowmin,]
#    if(!fc_wide)names(df)=c("signal","membership","set")
#    df$signal_in=x
#    df$features=unlist(data_in[,col_feature])
#    if(!is.na(col_condition))df$condition=unlist(data_in[,col_condition])
#    if(!is.na(col_sample))df$sample=unlist(data_in[,col_sample])
#    df
#  })
  
#  fuzzy_values=as.data.frame(do.call(rbind,set_mems))
#  
#  return(fuzzy_values)
#
#}



#fuzzify_data=function(data_in,fuzzy_concept,col_value=2,col_feature=1,col_sample=1,col_condition=7,zero_to=c(0,1,0),fc_wide=FALSE){
#  if(fc_wide)fuzzy_concept$set="combined"
#
# Convert data_in to data.frame only if it's not already a data.frame
#if (!is.data.frame(data_in)) {
#  data_in <- as.data.frame(data_in)
#}

# Extract and preprocess the x vector
#x <- data_in[[col_value]]
#x[is.na(x)] <- 0

# Precompute the fuzzy concept for the first set
#fuzzy_x <- -fuzzy_concept$x[fuzzy_concept$set == fuzzy_concept$set[1]]

# Calculate the minimal difference indices without using apply or outer
#diff_matrix <- abs(matrix(fuzzy_x, nrow = length(fuzzy_x), ncol = length(x), byrow = TRUE) + x)
#rowmin <- max.col(-diff_matrix)  # max.col gives the index of the maximum; negate to find the minimum
#diff_matrix=NULL
## Continue with the rest of the operations as before
#fuzzy_list <- split(fuzzy_concept, fuzzy_concept$set)

#set_mems <- vector("list", length(fuzzy_list))

#for (i in seq_along(fuzzy_list)) {
#  set_mem <- fuzzy_list[[i]]
#  df <- set_mem[rowmin, , drop = FALSE]
  
  # Rename columns if needed
#  if (!fc_wide) {
#    names(df) <- c("signal", "membership", "set")
#  }
  
  # Add additional columns directly to the dataframe
#  df$signal_in <- x
#  df$features <- data_in[[col_feature]]
  
#  if (!is.na(col_condition)) {
 #   df$condition <- data_in[[col_condition]]
#  }
  
 # if (!is.na(col_sample)) {
#    df$sample <- data_in[[col_sample]]
#  }
#  
#  set_mems[[i]] <- df
#}


#fuzzy_values=as.data.frame(do.call(rbind,set_mems))

#return(fuzzy_values)

#}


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

calculate_uniformity <- function(fuzzy_values) {
  counts <- fuzzy_values %>%
    dplyr::group_by(set) %>%
    dplyr::summarize(y_sum = sum(membership, na.rm = TRUE), .groups = "drop")

  k <- nrow(counts)
  proportions <- counts$y_sum / sum(counts$y_sum)
  U <- (1 / k) * sum((proportions - 1 / k)^2)
  U
}

get_kegg_genes <- function(pathway_id) {
  genes <- KEGGREST::keggGet(pathway_id)[[1]]$GENE
  if (is.null(genes)) return(NULL)
  gene_list <- genes[seq(1, length(genes), by = 2)]
  tibble(Term = pathway_id, Gene = gene_list)
}

normalize_vec <- function(x, na.rm = TRUE) {
  if (na.rm) x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  (x - min(x)) / (max(x) - min(x))
}

harmonic_mean <- function(x, na.rm = TRUE) {
  if (na.rm) x <- x[!is.na(x)]
  x <- x[x > 0]
  if (length(x) == 0) return(0)
  x <- sort(x, decreasing = TRUE)
  sum(x * (1 / (order(x, decreasing = TRUE))))
}

emd <- function(v1, v2) {
  cumsum_v1 <- cumsum(v1)
  cumsum_v2 <- cumsum(v2)
  
  emd <- sum(abs(cumsum_v1 - cumsum_v2))
  return(emd)
}
emd_1d <- function(v1, v2) {
  cumsum_v1 <- cumsum(as.vector(v1))
  cumsum_v2 <- cumsum(as.vector(v2))
  
  emd <- sum(cumsum_v1 - cumsum_v2)
  return(emd)
}

mean_fuzzy_dist=function(fv,classes,plot=FALSE){
  
  fdist=list()
  for(x in 1:nrow(fv)){
    for(y in 1:nrow(fv)){
      dist=emd_1d(matrix(fv[x,classes]),matrix(fv[y,classes]))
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






run_gaussian_fuzzy_analysis <- function(
    data,
    group_var,      
    features_col = "id",
    count_col = "count",
    sample_col = "sample",
    condition_col = "condition",
    FSnames = c("--", "-", "0", "+", "++"),
    type = "trap", #also add basestructure etc???
    output_dir = "./plots",
    remove_outliers = TRUE,
    outlier_percent = 0 ,  # e.g. remove 1% low & high per group-feature
    cutoff =0.1
) {
  # --- Load required packages ---
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(rlang)
  library(progressr)
  
  if(remove_outliers) warning(paste("Removing outliers for each feature per",group_var,"(",outlier_percent,"if 0 iqr rule is applied)"))
  # --- Create output directory ---
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  
  # --- Check columns exist ---
  required_cols <- c(group_var, count_col, features_col, sample_col)
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(paste("Missing columns in data:", paste(missing_cols, collapse = ", ")))
  }
  
  # --- Identify unique features ---
  features <- unique(data[[features_col]])
  
  # --- Initialize result collector ---
  results <- list()
  
  # --- Progress bar setup ---
  handlers(global = TRUE)
  with_progress({
    p <- progressor(steps = length(features))
    
    # --- Loop over features ---
    for (f in features) {
      p(message = paste("Processing feature:", f))
      
      # Subset data for one feature
      df_feature <- data %>% filter(.data[[features_col]] == f)
      
      # --- Optional outlier removal ---
      if (remove_outliers) {
        if (outlier_percent > 0) {
          # Percentile-based trimming
          df_feature_cut <- df_feature %>%
            group_by(.data[[group_var]]) %>%
            mutate(
              lower_cut = quantile(.data[[count_col]], outlier_percent, na.rm = TRUE),
              upper_cut = quantile(.data[[count_col]], 1 - outlier_percent, na.rm = TRUE)
            ) %>%
            ungroup() %>%
            filter(.data[[count_col]] >= lower_cut & .data[[count_col]] <= upper_cut) %>%
            select(-lower_cut, -upper_cut)
        } else {
          # IQR-based trimming (Tukey rule)
          df_feature_cut <- df_feature %>%
            group_by(.data[[group_var]]) %>%
            mutate(
              Q1 = quantile(.data[[count_col]], 0.25, na.rm = TRUE),
              Q3 = quantile(.data[[count_col]], 0.75, na.rm = TRUE),
              IQR = Q3 - Q1,
              lower_cut = Q1 - 1.5 * IQR,
              upper_cut = Q3 + 1.5 * IQR
            ) %>%
            ungroup() %>%
            filter(.data[[count_col]] >= lower_cut & .data[[count_col]] <= upper_cut) %>%
            select(-Q1, -Q3, -IQR, -lower_cut, -upper_cut)
        }
      } else {
        df_feature_cut <- df_feature
      }
      
      
      # --- Summary statistics per group ---
      summary <- df_feature_cut %>%
        group_by(.data[[group_var]]) %>%
        summarise(
          mean = mean(.data[[count_col]], na.rm = TRUE),
          sd   = sd(.data[[count_col]], na.rm = TRUE),
          .groups = "drop"
        )
      
      # --- Initialize temporary lists ---
      fuzzy_concepts <- list()
      fuzzy_values_list <- list()
      theoretical_functions <- list()
      
      # --- Iterate per group ---
      for (i in seq_len(nrow(summary))) {
        mean_i <- summary[["mean"]][i]
        sd_i   <- summary[["sd"]][i]
        
        
        # Define fuzzy parameters
        base_structure = c(mean_i - sd_i, mean_i - 0.5 * sd_i, mean_i + 0.5 * sd_i, mean_i + sd_i)
        params <- list(
          base_structure - 3 * sd_i,
          base_structure - 1.5 * sd_i,
          base_structure,
          base_structure + 1.5 * sd_i,
          base_structure + 3 * sd_i
        )
        
        # Interval for Gaussian curve
        interval <- seq(
          min(df_feature[[count_col]], na.rm = TRUE) - 1,
          max(df_feature[[count_col]], na.rm = TRUE) + 1,
          by = 0.01
        )
        
        # --- Fuzzy Concept (theoretical) ---
        fuzzy_concept <- fuzzify_data(
          data.frame(id = interval, i = interval),
          params = params,
          type = type,
          open_sides = TRUE,
          col_value = "i",
          col_features = "id",
          col_sample = NULL,
          col_condition = NULL,
          scale = FALSE,
          names = FSnames
        )
        fuzzy_concept[[group_var]] <- summary[[group_var]][i]
        fuzzy_concept[[features_col]] <- f
        fuzzy_concepts[[i]] <- fuzzy_concept
        
        # --- Fuzzy Values (actual data fuzzified) ---
        fuzzy_values <- fuzzify_data(
          df_feature,
          params = params,
          type = type,
          open_sides = TRUE,
          col_value = count_col,
          col_features = features_col,
          col_sample = sample_col,
          col_condition = group_var,
          scale = FALSE,
          names = FSnames
        )
        fuzzy_values[["background"]] <- summary[[group_var]][i]
        fuzzy_values[[features_col]] <- f
        fuzzy_values_list[[i]] <- fuzzy_values
        
        # --- Theoretical Gaussian function ---
        theoretical_functions[[i]] <- setNames(
          data.frame(
            x = interval,
            y = dnorm(interval, mean = mean_i, sd = sd_i),
            value = summary[[group_var]][i]
          ),
          c("x", "y", group_var)
        )
        theoretical_functions[[i]][[features_col]] <- f
      }
      
      # Combine results for this feature
      fc_df <- do.call(rbind, fuzzy_concepts)
      theoretical_df <- do.call(rbind, theoretical_functions)
      fv_df <- do.call(rbind, fuzzy_values_list)
      
      # --- Fuzzy Concept Plot ---
      p1 <- ggplot() +
        geom_density(
          data = df_feature,
          aes(x = .data[[count_col]], fill = .data[[group_var]]),
          alpha = 0.4
        ) +
        geom_line(data = theoretical_df, aes(x = x, y = y), linewidth = 1) +
        geom_line(data = fc_df, aes(x = signal, y = membership, color = set), linewidth = 1) +
        facet_wrap(as.formula(paste("~", group_var)), ncol = 2) +
        xlab(count_col) + ylab("Density / Membership") +
        ggtitle(paste("Feature:", f)) +
        scale_color_manual(values = c("darkblue", "lightblue", "grey", "orange", "red"), breaks = FSnames) +
        theme_minimal()
      
      p1 <- ggplot() +
        geom_density(
          data = df_feature,
          aes(x = .data[[count_col]], fill = .data[[group_var]]),
          alpha = 0.4,
          position = "identity"
        ) +
        # ensure these layers don't accidentally inherit fill/group mapping
        geom_line(data = theoretical_df, aes(x = x, y = y),
                  linewidth = 1, inherit.aes = FALSE, color = "black") +
        geom_line(data = fc_df, aes(x = signal, y = membership, color = set),
                  linewidth = 1, inherit.aes = FALSE) +
        facet_wrap(as.formula(paste("~", group_var)), ncol = 10,    labeller = labeller(.cols = function(x) gsub(" ", "\n", x))  # newline in facet titles
        ) +   # correct facet_wrap formula
        xlab(count_col) + ylab("Density / Membership") +
        ggtitle(paste("Feature:", f)) +
        scale_color_manual(values = c("darkblue", "lightblue", "grey", "orange", "red"),
                           breaks = FSnames) +
        theme_minimal() +
        coord_flip()   # <-- flips axes cleanly
      
      ggsave(file.path(output_dir, paste0("gauss_test_", f, "_1_fuzzyconcepts.pdf")), p1)
      
      # --- Mean Membership Heatmap ---
      fv_df_condition <- fv_df %>%
        group_by(across(all_of(c("set", group_var, "background")))) %>%
        summarise(membership = mean(membership), .groups = "drop")
      
      fv_df_condition$set <- factor(fv_df_condition$set, levels = FSnames)
      fv_df_condition$background <- factor(fv_df_condition$background, levels = unique(fv_df_condition$background))
      
      p2 <- ggplot(fv_df_condition, aes(x = set, y = background, fill = membership)) +
        geom_tile(color = "white") +
        facet_wrap(as.formula(paste("~", group_var))) +
        scale_fill_gradient(low = "white", high = "darkred") +
        xlab("Set") + ylab("Background") +
        ggtitle(paste("Feature:", f)) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      ggsave(file.path(output_dir, paste0("gauss_test_", f, "_2_fuzzyvalues.pdf")), p2)
      
      # --- Observed - Expected ---
      expected <- data.frame(set = FSnames, expected = c(0.02, 0.21, 0.54, 0.21, 0.02))
      fv_diff <- fv_df_condition %>%
        left_join(expected, by = "set") %>%
        mutate(diff = abs(membership - expected))
      
      breaks_custom <- c(-Inf, 0.05, 0.1, 0.25, 0.5, Inf)
      colors_custom <- c("darkgreen", "yellowgreen", "yellow", "orange", "red", "darkred")

      
      fv_diff <- fv_diff %>%
        mutate(diff_bin = cut(diff, breaks = breaks_custom, include.lowest = TRUE, right = FALSE))
      fv_diff$set <- factor(fv_diff$set, levels = FSnames)
      

      p3 <- ggplot(fv_diff, aes(x = set, y = background, fill = diff_bin)) +
        geom_tile(color = "white") +
        scale_fill_manual(values = colors_custom, name = "diff") +
        facet_wrap(as.formula(paste("~", group_var))) +
        xlab("Set") + ylab("Background") +
        ggtitle(paste("Observed - Expected:", f)) +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      ggsave(file.path(output_dir, paste0("gauss_test_", f, "_3_diff.pdf")), p3)
      
      # --- Summary of difference threshold ---
      summary_df <- fv_diff %>%
        group_by(across(all_of(c(group_var, "background")))) %>%
        summarise(all_diff_small = all(diff < cutoff), .groups = "drop")
      
      p4 <- ggplot(summary_df, aes(x = background, y = .data[[group_var]], fill = all_diff_small)) +
        geom_tile(color = "white") +
        scale_fill_manual(values = c("TRUE" = "green", "FALSE" = "red")) +
        theme_minimal() +
        labs(fill = paste("All diffs <",cutoff), x = "Background", y = group_var) +
        ggtitle(paste("Summary:", f)) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
      ggsave(file.path(output_dir, paste0("gauss_test_", f, "_4_summary.pdf")), p4)
      
      
      
      # --- Store results per feature ---
      results[[f]] <- list(
        summary_stats = summary,
        fuzzy_concepts = fc_df,
        fuzzy_values = fv_df,
        theoretical = theoretical_df,
        differences = fv_diff,
        summary_diff = summary_df,
        plots = list(p1 = p1, p2 = p2, p3 = p3, p4 = p4)
      )
      
      
      
      # --- Compute EMD (Earth Mover's Distance) for each group/background ---
      joined_df <- fv_df_condition %>%
        # Joine mit 'expected' und synchronisiere die Sortierung
        inner_join(expected, by = "set") %>% mutate(set=factor(set,levels=FSnames)) %>%arrange(set)
      
      # Berechne EMD mit synchronisierten Daten
      emd_df <- joined_df %>%
        group_by(across(all_of(c(group_var, "background")))) %>%
        summarise(
          emd = emd_1d(membership, expected),
          .groups = "drop"
        )
      
      # --- EMD Heatmap Plot ---
      # --- Create discrete bins for EMD ---
      # --- Safe creation of discrete bins for EMD ---

      # Define breaks and labels
      breaks_custom <- c(-Inf,-2, -1, -0.5, 0.5, 1,2, Inf)
      labels_custom <- c("<= -2","[-2, -1)", "[-1, -0.5)", "[-0.5, 0.5)", "[0.5, 1)","[1, 2)", ">= 2")
      
      # Define matching colors
      colors_custom <- c("#08306B", "#2171B5", "#DEEBF7","white", "#FEE6CE", "#F16913", "#7F0000")
      
      # Make a named color dictionary (labels = names, colors = values)
      color_dict <- setNames(colors_custom, labels_custom)
      
      # Cut variable into bins
      emd_df <- emd_df %>%
        mutate(
          emd_bin = cut(
            emd,
            breaks = breaks_custom,
            include.lowest = TRUE,
            right = FALSE,
            labels = labels_custom
          )
        )
      
      # Make sure factor levels match color order
      emd_df$emd_bin <- factor(emd_df$emd_bin, levels = labels_custom)
      
      # Plot
      p5 <- ggplot(emd_df, aes(x = background, y = .data[[group_var]], fill = emd_bin)) +
        geom_tile(color = "white") +
        scale_fill_manual(values = color_dict, name = "EMD bin") +
        theme_minimal() +
        labs(
          x = "Background",
          y = group_var
        ) +
        ggtitle(paste("EMD between observed and expected fuzzy values:", f)) +
        theme(
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
        )
      

      
      # --- Save EMD plot ---
      ggsave(file.path(output_dir, paste0("gauss_test_", f, "_5_emd.pdf")), p5)
      
      # --- Store in results ---
      results[[f]]$emd <- emd_df
      results[[f]]$plots$p5 <- p5
      
      
      ##write plot with distances
    }
  })
  
  return(results)
}
