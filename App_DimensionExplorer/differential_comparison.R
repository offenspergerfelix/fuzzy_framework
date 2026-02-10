observeEvent(input$calc_diffexp, {
  message("[differental_comparison.R] Run deseq")
  PROGRESS_TEXT<<-"Running DESeq2 comparisons..."
  progress <- Progress$new(session, min=0, max=length(DIMENSIONS))
  on.exit(progress$close())
  progress$set(message = 'Sorry, this will take a while. Performance issues...',
               detail = 'DIMENSIONS:')
  
  deseq_results=list()
  
  
  output$diffexp <- renderUI({
    plotOutput("plot_all")
  })
  
  start_time <- Sys.time()

  output$diffexp_progress=renderText(PROGRESS_TEXT)
  
  deseq_results=lapply(DIMENSIONS,function(dim) {
    progress$set(value = match(dim,DIMENSIONS))
    
    deseq_run=DESeq_comparisons(dim)
    vulcanos=lapply(names(deseq_run[[dim]][[1]]),function(x) deseq_run[[dim]][[1]][[x]]$vulcano)
    
    return(deseq_run)
  })
  names(deseq_results)=DIMENSIONS
  end_time <- Sys.time()
  time_diff=end_time - start_time
  print(time_diff)
  DESEQ_RESULTS<<-deseq_results
  all_vulcanos <- list()
  for(dim in names(deseq_results)){
    comps <- deseq_results[[dim]][[1]]
    if(is.null(comps)) next
    vv <- lapply(names(comps), function(x) comps[[x]]$vulcano)
    all_vulcanos <- c(all_vulcanos, vv)
  }
  output$plot_all <- renderPlot({
    if(length(all_vulcanos) == 0){
      plot.new()
      text(0.5,0.5,"No volcano plots available.")
    }else{
      gga <- ggarrange(plotlist = all_vulcanos, ncols = 4)
      print(gga)
    }
  })
  PROGRESS_TEXT<<-"Finished."
  output$diffexp_progress=renderText(PROGRESS_TEXT)
  progress$close()
})




DESeq_comparisons=function(dimension){
  
  
  DIFF_list=list()
  max_fc=0
  ## setup dimensions
  elements=unlist(unique(CONDMAP[dimension]))
  if(is.null(REFERENCES)){
    dim_reference=elements[1]
  }else{
    dim_reference=REFERENCES$V2[REFERENCES$V1==dimension]
    if(length(dim_reference)==0) dim_reference=elements[1]
  }
  element_order=c(dim_reference,elements[!elements %in% dim_reference])
  
  condmap=CONDMAP
  condmap$element_order=match(unlist(condmap[dimension]),as.factor(element_order))-1
  
  progress_inner <- Progress$new(session, min=0, max=length(element_order)-1)
  on.exit(progress_inner$close())
  progress_inner$set(message = 'Inner steps',
               detail = 'STEPS:')
  
  for( i in 1:(length(element_order)-1)){
    progress_inner$set(value = i)
    
    
    c_from=condmap[condmap['element_order']==(0),]
    c_to=condmap[condmap['element_order']==i,]
    rest_dimensions=DIMENSIONS[!DIMENSIONS %in% dimension]
    joinable=c()
    
    
    for(x in rest_dimensions){
      
      if( any(unlist(c_from[x]) %in% unlist(c_to[x])) ){
        joinable=c(joinable,x)
      }
    }
    ## test what happens if joinable=0
    #message(paste0("joinable",joinable))
    
    c=merge(c_from,c_to,by = joinable)
    c_long=rbind(c_from,c_to)
    
    dimension_pattern=paste0(DIMENSIONS,"*")
    matches <- unique (grep(paste(dimension_pattern,collapse="|"), 
                            names(c), value=TRUE)) 
    
    progress_comp <- Progress$new(session, min=0, max=nrow(unique(c[,matches])))
    progress_comp$set(message = 'Now running DESEQ',
                       detail = 'Comparisons:')
    for(r in 1:nrow(unique(c[,matches]))) {
      progress_comp$set(value = r)
      
      row=unique(c[,matches])[r,]
      print(row)
      comp=merge(c,row,by=matches,all=FALSE)
      grep_x=grep("*.x",matches)
      grep_y=grep("*.y",matches)
      comparison_name=paste0(paste(row[,grep_x],collapse="_"),"_VS_",paste(row[,grep_y],collapse="_"),"|",paste(row[,-c(grep_x,grep_y)],collapse="_"))
      DIFF_list[[comparison_name]]=list()
      
      
      coldata=c_long[c_long$sample %in% c(unique(unlist(comp[c("sample.x","sample.y")]))) ,]
      print(coldata)
      coldata$element_order <- as.factor(coldata$element_order)
      if("0" %in% levels(coldata$element_order)){
        coldata$element_order <- relevel(coldata$element_order, ref = "0")
      }
      sample_cols <- as.character(coldata$sample)
      missing_cols <- setdiff(sample_cols, colnames(COUNTDATA))
      if(length(missing_cols) > 0){
        stop(paste0("Missing samples in count matrix: ", paste(missing_cols, collapse = ", ")))
      }
      base_countdata <- COUNTDATA
      if(!is.null(COUNTDATA_USED) && nrow(COUNTDATA_USED) > 0){
        base_countdata <- COUNTDATA_USED
      }else if(!is.null(COUNTDATA_USED) && nrow(COUNTDATA_USED) == 0){
        stop("No rows left in count matrix after subsetting (check gene filter/pathway selection).")
      }
      countdata <- base_countdata[, sample_cols, drop = FALSE]
      countdata <- as.data.frame(lapply(countdata, as.numeric))
      if(!("ID" %in% colnames(base_countdata))) stop("COUNTDATA is missing the 'ID' column.")
      if(nrow(countdata) == 0) stop("No rows left in count matrix after subsetting.")
      ids <- as.character(base_countdata$ID)
      if(length(ids) != nrow(countdata)) stop("ID length does not match count matrix rows.")
      if(any(is.na(ids))) stop("ID column contains NA values.")
      if(anyDuplicated(ids)) {
        warning("Duplicate IDs found; making row names unique.")
        ids <- make.unique(ids)
      }
      rownames(countdata) <- ids
      countdata <- as.matrix(countdata)
      
      ### only accept raw counts
      dds <- DESeqDataSetFromMatrix(countData = round(countdata),
                                    colData = coldata,
                                    design= ~ element_order)
      
      DIFF_list[[comparison_name]]$attr=row
      
      
        dds <- DESeqDataSetFromMatrix(countData = round(countdata),
                                      colData = coldata,
                                      design= ~ element_order)
   
      
      
      dds <- DESeq(dds)
      DIFF_list[[comparison_name]]$normalized_counts <- counts(dds, normalized=TRUE)
      
      coef_names <- resultsNames(dds)
      coef_name <- coef_names[coef_names != "Intercept"][1]
      if(is.na(coef_name) || is.null(coef_name)){
        stop("No DESeq2 coefficient available for element_order (check factor levels and design).")
      }
      res <- results(dds, name=coef_name)
      if(requireNamespace("apeglm", quietly = TRUE)){
        res <- lfcShrink(dds, coef=coef_name, type="apeglm")
      }
      df_res=as.data.frame(res)
      df_res$ID=rownames(df_res)
      res_diff=tibble(b1 =abs(df_res$'log2FoldChange')>1 , b2= df_res$'padj'<0.05) %>% replace_na(list(b1=FALSE,b2=FALSE) )
      DIFF_list[[comparison_name]]$result=df_res
      vulcano=ggplot(as.data.frame(res),aes(log2FoldChange,-log10(pvalue)))+geom_point()+
        geom_vline(xintercept = c(1,-1), color='blue', linetype='dashed')+geom_hline(yintercept = -log10(0.05), color='red', linetype='dashed')+
        geom_point(data =df_res[sign(df_res$'log2FoldChange')==1 & res_diff$b1 & res_diff$b2,], color="red")+
        geom_point(data =df_res[sign(df_res$'log2FoldChange')==-1 & res_diff$b1 & res_diff$b2,], color="blue")+
        theme(text = element_text(size=5))+
          ggtitle(paste("DESeq vulcano plot\n",comparison_name))
        
      max_fc_local=max(abs(df_res$log2FoldChange),na.rm=TRUE)
      if(max_fc_local>max_fc) max_fc = max_fc_local
      DIFF_list[[comparison_name]]$vulcano=vulcano
      
      
    }
    progress_comp$close()
  }
  progress_inner$close()
 return(list(DIFF_list,max_fc)) 
}
