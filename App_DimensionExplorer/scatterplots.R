observeEvent(input$calc_scatter, {
  update_scatter()
})

observeEvent(input$selected_pathway2, {
  req(input$selected_pathway2)
  
  update_countdata(input$selected_pathway2,2)
  update_scatter()
  
})


update_scatter=function(){
  
  
  message("[scatterplots.R] Update Scatterplots")
  

  req(input$first_order_dim2,input$second_order_dim2)
  if(is.null(DESEQ_RESULTS[[input$first_order_dim2]])){
    output$scatter <- renderUI({tags$p("Run DESeq2 first to enable scatterplots.")})
    return()
  }

    
    ## Make differential comparisons and plots
    results=DESEQ_RESULTS[[input$first_order_dim2]]
    deseq_results=results[[1]]
    
    base_ids <- NULL
    if(!is.null(COUNTDATA_USED) && nrow(COUNTDATA_USED) > 0){
      base_ids <- COUNTDATA_USED$ID
    }else if(!is.null(COUNTDATA) && nrow(COUNTDATA) > 0){
      base_ids <- COUNTDATA$ID
    }
    if(is.null(base_ids)){
      output$scatter <- renderUI({tags$p("No count data available for scatterplots.")})
      return()
    }
    deseq_results_filtered=lapply(names(deseq_results),function(x){
      res <- deseq_results[[x]]$result
      if(!("ID" %in% colnames(res))){
        res$ID <- rownames(res)
      }
      res[res$ID %in% base_ids, , drop = FALSE]
    })
    names(deseq_results_filtered)=names(deseq_results)
    deseq_comparisons=as.data.frame(do.call(rbind,lapply(names(deseq_results),function(x)unlist(deseq_results[[x]]$attr))))
    deseq_comparisons$names=names(deseq_results)


    dim1_col <- input$first_order_dim2
    dim2_col <- input$second_order_dim2
    dim2_col_y <- paste0(dim2_col, ".y")
    dim2_col_x <- paste0(dim2_col, ".x")
    dim2_use <- NULL
    if(dim2_col_y %in% colnames(deseq_comparisons)){
      dim2_use <- dim2_col_y
    }else if(dim2_col %in% colnames(deseq_comparisons)){
      dim2_use <- dim2_col
    }else if(dim2_col_x %in% colnames(deseq_comparisons)){
      dim2_use <- dim2_col_x
    }
    if(is.null(dim2_use)){
      output$scatter <- renderUI({tags$p("Selected second dimension is not present in DESeq comparisons.")})
      return()
    }
    element_order=unlist(unique(deseq_comparisons[[dim2_use]]))
    ref2 <- element_order[1]
    if(!is.null(REFERENCES)){
      ref2 <- REFERENCES$V2[REFERENCES$V1==dim2_col]
      if(length(ref2)==0) ref2 <- element_order[1]
    }
    element_order=c(ref2, element_order[!element_order %in% ref2])
    deseq_comparisons$element_order=match(unlist(deseq_comparisons[[dim2_use]]),as.factor(element_order))-1
    
    output$scatter <- renderUI({plotOutput("scatter_plot", height = "600px")})
    scatter_rows <- list()
    for( i in 1:(length(element_order)-1)){
      print(paste("plots for",element_order[i+1]))
      
      c_from=deseq_comparisons[deseq_comparisons['element_order']==0,]
      c_to=deseq_comparisons[deseq_comparisons['element_order']==i,]
      rest_dimensions=DIMENSIONS[!DIMENSIONS %in% input$first_order_dim2 & !DIMENSIONS %in% input$second_order_dim2]
      joinable=intersect(rest_dimensions, colnames(deseq_comparisons))
      if(paste0(dim1_col,".x") %in% colnames(deseq_comparisons)) joinable <- c(joinable, paste0(dim1_col,".x"))
      if(paste0(dim1_col,".y") %in% colnames(deseq_comparisons)) joinable <- c(joinable, paste0(dim1_col,".y"))
      
      if(length(joinable) == 0){
        c=merge(c_from,c_to,by = NULL, suffixes = c(".x",".y"))
      }else{
        c=merge(c_from,c_to,by = joinable, suffixes = c(".x",".y"))
      }
      names(c) <- make.unique(names(c), sep = ".")
      deseq_table=data.frame()
      if(nrow(c) == 0){
        next
      }
      for(r in 1:nrow((c))) {
        if(!("names.x" %in% colnames(c)) || !("names.y" %in% colnames(c))) next
        name_x <- c[r,"names.x"]
        name_y <- c[r,"names.y"]
        if(length(name_x) == 0 || length(name_y) == 0) next
        if(is.na(name_x) || is.na(name_y)) next
        if(!(name_x %in% names(deseq_results_filtered))) next
        if(!(name_y %in% names(deseq_results_filtered))) next
  
        deseq_table_temp=combine_results(deseq_results_filtered[[name_x]],deseq_results_filtered[[name_y]])
        if(is.null(deseq_table_temp) || nrow(deseq_table_temp) == 0){
          next
        }
        deseq_table_combined=cbind(deseq_table_temp,c[r,], row.names = NULL)
        names(deseq_table_combined) <- make.unique(names(deseq_table_combined), sep = ".")
        if(dim2_col_y %in% colnames(c)){
          deseq_table_combined$cond2_level <- c[r, dim2_col_y]
        }else if(dim2_col %in% colnames(c)){
          deseq_table_combined$cond2_level <- c[r, dim2_col]
        }else if(dim2_col_x %in% colnames(c)){
          deseq_table_combined$cond2_level <- c[r, dim2_col_x]
        }else{
          deseq_table_combined$cond2_level <- element_order[i+1]
        }
        cond1_y <- paste0(dim1_col, ".y")
        cond1_x <- paste0(dim1_col, ".x")
        if(cond1_y %in% colnames(c)){
          deseq_table_combined$cond1_level <- c[r, cond1_y]
        }else if(dim1_col %in% colnames(c)){
          deseq_table_combined$cond1_level <- c[r, dim1_col]
        }else{
          deseq_table_combined$cond1_level <- "comparison"
        }
        if(cond1_x %in% colnames(c) && cond1_y %in% colnames(c)){
          deseq_table_combined$cond1_pair <- paste0(c[r,cond1_x], " vs ", c[r,cond1_y])
        }else{
          deseq_table_combined$cond1_pair <- deseq_table_combined$cond1_level
        }
        deseq_table=rbind(deseq_table,deseq_table_combined)
      }
      print(paste("plots for",element_order[i+1]))
 
      if(nrow(deseq_table) > 0){
        scatter_rows[[length(scatter_rows)+1]] <- deseq_table
      }
     
    }
    
    output$scatter_plot <- renderPlot({
      if(length(scatter_rows) == 0){
        plot.new()
        text(0.5,0.5,"No comparable results for this selection.")
      }else{
        scatter_df <- do.call(rbind, scatter_rows)
        if(!is.null(scatter_df$cond1_level)){
          cond1_levels <- unique(CONDMAP[[dim1_col]])
          if(!is.null(REFERENCES)){
            ref1 <- REFERENCES$V2[REFERENCES$V1==dim1_col]
            if(length(ref1)==0) ref1 <- cond1_levels[1]
          }else{
            ref1 <- cond1_levels[1]
          }
          cond1_order <- c(ref1, cond1_levels[!cond1_levels %in% ref1])
          cond1_order <- cond1_order[cond1_order %in% scatter_df$cond1_level]
          scatter_df$cond1_level <- factor(scatter_df$cond1_level, levels = cond1_order)
        }
        scatter_df$cond2_level <- factor(scatter_df$cond2_level, levels = element_order[element_order %in% scatter_df$cond2_level])
        gg <- scatter(scatter_df, paste0("log2 fc ", ref2), paste0("log2 fc ", dim2_col), results[[2]], character(0))
        col_vars <- c(rest_dimensions, "cond2_level")
        col_vars <- col_vars[col_vars %in% names(scatter_df)]
        if("cond1_level" %in% names(scatter_df)){
          if(length(col_vars) > 0){
            facet_formula <- as.formula(paste("cond1_level ~", paste(col_vars, collapse="+")))
            gg <- gg + facet_grid(facet_formula)
          }else{
            gg <- gg + facet_grid(cond1_level ~ .)
          }
        }
        print(gg)
      }
    })

  print("Function end")
}






combine_results=function(deseq_result1,deseq_result2){
  if(is.null(deseq_result1) || is.null(deseq_result2)) return(NULL)
  if(!("ID" %in% colnames(deseq_result1))) deseq_result1$ID <- rownames(deseq_result1)
  if(!("ID" %in% colnames(deseq_result2))) deseq_result2$ID <- rownames(deseq_result2)
  if(nrow(deseq_result1) == 0 || nrow(deseq_result2) == 0) return(NULL)
  deseq_table=merge(deseq_result1,deseq_result2,by="ID")
  if(nrow(deseq_table) == 0) return(NULL)
  deseq_table$sign.x=sign(deseq_table$'log2FoldChange.x')
  deseq_table$sign.y=sign(deseq_table$'log2FoldChange.y')
  deseq_table$signif.x=abs(deseq_table$'log2FoldChange.x')>1 & abs(deseq_table$'padj.x')<0.05 
  deseq_table$signif.y=abs(deseq_table$'log2FoldChange.y')>1 & abs(deseq_table$'padj.y')<0.05 
  deseq_table$signif= deseq_table$signif.x & deseq_table$signif.y
  deseq_table$diff.fc=deseq_table$'log2FoldChange.x'-deseq_table$'log2FoldChange.y'
  
  deseq_table=deseq_table %>% replace_na(list(signif=FALSE,signif.x=FALSE,signif.y=FALSE) )
  
  deseq_table$shape= "insignif"
  deseq_table$shape[deseq_table$signif.x ==TRUE & deseq_table$sign.x ==1]="up.x"
  deseq_table$shape[deseq_table$signif.x ==TRUE & deseq_table$sign.x ==(-1)]="down.x"
  
  deseq_table$shape[deseq_table$signif.y ==TRUE & deseq_table$sign.x ==1]="up.y"
  deseq_table$shape[deseq_table$signif.y ==TRUE & deseq_table$sign.x ==(-1)]="down.y"
  
  deseq_table$shape[deseq_table$signif ==TRUE]="both_diff"

  
  deseq_table$quad=(deseq_table$'log2FoldChange.x'+deseq_table$'log2FoldChange.y')/2
  deseq_table$quadrant=rep(0,nrow(deseq_table))
  
  deseq_table$quadrant[deseq_table$diff.fc >1 &  deseq_table$'sign.x'==1 & deseq_table$'sign.y'==1]=1
  deseq_table$quadrant[deseq_table$diff.fc >1 &  deseq_table$'sign.x'==-1 & deseq_table$'sign.y'==-1]=2
  deseq_table$quadrant[deseq_table$diff.fc <(-1) &  deseq_table$'sign.x'==1 & deseq_table$'sign.y'==1]=3
  deseq_table$quadrant[deseq_table$diff.fc <(-1) &  deseq_table$'sign.x'==-1 & deseq_table$'sign.y'==-1]=4
  
  
  deseq_table$quadrant[deseq_table$diff.fc >1 &  deseq_table$'sign.x' != deseq_table$'sign.y' ]=5
  deseq_table$quadrant[deseq_table$diff.fc <(-1) &  deseq_table$'sign.x' != deseq_table$'sign.y' ]=6
  
  return(deseq_table)
}



scatter=function(deseq_table,name1,name2,max_fc,rest_dimensions){
  
gg=ggplot(data=deseq_table, aes(log2FoldChange.x, log2FoldChange.y,color=as.factor(quadrant),shape=as.factor(shape))) + 
  geom_point(size=1)+
  geom_abline(intercept = 0, slope = 1,col="red",alpha=0.5,linetype="dashed")+
  geom_abline(intercept = c(1,-1), slope = 1,col="grey",alpha=0.5,linetype="dashed")+
  scale_color_manual(breaks = c( "0","1","2","3","4","5","6"),values=c( "grey", "orange", "seagreen", "blue", "red","cornflowerblue","gold1"))+
  scale_shape_manual(breaks = c( "insignif","up.x","down.x","up.y","down.y","both_diff"),values=c("\u25CB","\u25BA","\u25C4","\u25B2","\u25BC","\u25CF"))+
  xlab(name1)+ylab(name2)+xlim(-max_fc, max_fc)+ylim(-max_fc, max_fc)+
  labs(color="Assigned quadrant",shape="FC significance")+ coord_fixed()+
  theme(legend.position="bottom",legend.title = element_text(size = 5), 
        legend.text = element_text(size = 5),legend.background = element_rect(fill="lightblue",size=0.1, linetype="solid"))

  if(length(rest_dimensions) > 0){
    facet_formula <- as.formula(paste("~", paste(rest_dimensions, collapse = "+")))
    gg=gg+facet_grid(facet_formula)
  }
    

return(gg)
}
