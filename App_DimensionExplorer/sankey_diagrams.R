observeEvent(input$first_order_dim3, {
  update_sankey()
})

observeEvent(input$second_order_dim3, {
  update_sankey()
})

observeEvent(input$selected_pathway3, {
  req(input$selected_pathway3)
  update_countdata(input$selected_pathway3, 3)
  update_sankey()
})

update_sankey=function(){
  if(is.null(CONDMAP)){
    output$sankey <- renderUI({tags$p("Upload a condition mapping file to view Sankey diagrams.")})
    return()
  }
  dim_from=input$first_order_dim3
  dim_to=input$second_order_dim3
  if(is.null(dim_from) || is.null(dim_to) || dim_from=="" || dim_to==""){
    output$sankey <- renderUI({tags$p("Select both dimensions to generate a Sankey diagram.")})
    return()
  }
  if(dim_from==dim_to){
    output$sankey <- renderUI({tags$p("Select two different dimensions to generate a Sankey diagram.")})
    return()
  }
  if(is.null(DESEQ_RESULTS[[dim_from]])){
    output$sankey <- renderUI({tags$p("Run DESeq2 first to enable Sankey diagrams.")})
    return()
  }

  results=DESEQ_RESULTS[[dim_from]]
  deseq_results=results[[1]]

  base_ids <- NULL
  if(!is.null(COUNTDATA_USED) && nrow(COUNTDATA_USED) > 0){
    base_ids <- COUNTDATA_USED$ID
  }else if(!is.null(COUNTDATA) && nrow(COUNTDATA) > 0){
    base_ids <- COUNTDATA$ID
  }
  if(is.null(base_ids)){
    output$sankey <- renderUI({tags$p("No count data available for Sankey plots.")})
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

  dim2_col <- dim_to
  if(!(dim2_col %in% colnames(deseq_comparisons))){
    output$sankey <- renderUI({tags$p("Selected second dimension is not present in DESeq comparisons.")})
    return()
  }
  # Panel grouping across second dimension and remaining dimensions
  rest_dimensions=DIMENSIONS[!DIMENSIONS %in% dim_from & !DIMENSIONS %in% dim_to]
  panel_cols <- intersect(c(dim_to, rest_dimensions), colnames(deseq_comparisons))
  if(length(panel_cols) == 0){
    output$sankey <- renderUI({tags$p("No panel dimensions available for Sankey plot.")})
    return()
  }
  panels <- unique(deseq_comparisons[, panel_cols, drop = FALSE])

  # Determine cond1 order and reference
  elements1 <- unlist(unique(CONDMAP[[dim_from]]))
  if(is.null(REFERENCES)){
    ref1 <- elements1[1]
  }else{
    ref1 <- REFERENCES$V2[REFERENCES$V1==dim_from]
    if(length(ref1)==0) ref1 <- elements1[1]
  }
  cond1_order <- c(ref1, elements1[!elements1 %in% ref1])

  fc_cut <- 1
  padj_cut <- 0.05

  output$sankey <- renderUI({
    plot_output_list <- lapply(1:nrow(panels), function(i) {
      plotname <- paste("sankey_plot", i, sep = "_")
      plotlyOutput(plotname, height = "400px")
    })
    do.call(tagList, plot_output_list)
  })

  for(p in 1:nrow(panels)){
    panel_row <- panels[p, , drop = FALSE]
    panel_filter <- rep(TRUE, nrow(deseq_comparisons))
    for(col in panel_cols){
      panel_filter <- panel_filter & deseq_comparisons[[col]] == panel_row[[col]]
    }
    panel_comps <- deseq_comparisons[panel_filter, , drop = FALSE]
    if(nrow(panel_comps) == 0) next

    # Map cond1 level -> comparison name
    comp_names <- list()
    col_x <- paste0(dim_from, ".x")
    col_y <- paste0(dim_from, ".y")
    if(!(col_x %in% colnames(panel_comps)) || !(col_y %in% colnames(panel_comps))) next
    for(lvl in cond1_order[-1]){
      idx <- which(panel_comps[[col_x]] == ref1 & panel_comps[[col_y]] == lvl)
      if(length(idx) == 0){
        idx <- which(panel_comps[[col_y]] == ref1 & panel_comps[[col_x]] == lvl)
      }
      if(length(idx) > 0){
        comp_names[[lvl]] <- panel_comps$names[idx[1]]
      }
    }
    if(length(comp_names) == 0) next

    # Build DE status per level
    status_df <- data.frame(ID = base_ids, stringsAsFactors = FALSE)
    for(lvl in names(comp_names)){
      res <- deseq_results_filtered[[comp_names[[lvl]]]]
      if(is.null(res) || nrow(res) == 0) next
      res_sub <- res[, c("ID","log2FoldChange","padj"), drop = FALSE]
      res_sub <- res_sub[match(base_ids, res_sub$ID), , drop = FALSE]
      de <- !is.na(res_sub$padj) & abs(res_sub$log2FoldChange) >= fc_cut & res_sub$padj <= padj_cut
      status_df[[lvl]] <- ifelse(de, "DE", "Not DE")
    }
    if(ncol(status_df) < 2) next

    # Build links between consecutive levels
    links_acc <- data.frame(from=character(), to=character(), value=integer(), stringsAsFactors = FALSE)
    first_level <- names(comp_names)[1]
    if(!(first_level %in% colnames(status_df))) next
    counts_first <- table(status_df[[first_level]])
    links_acc <- rbind(
      links_acc,
      data.frame(from=paste0(ref1), to=paste0(first_level, " DE"), value=ifelse("DE" %in% names(counts_first), counts_first["DE"], 0), stringsAsFactors = FALSE),
      data.frame(from=paste0(ref1), to=paste0(first_level, " Not DE"), value=ifelse("Not DE" %in% names(counts_first), counts_first["Not DE"], 0), stringsAsFactors = FALSE)
    )
    level_names <- cond1_order[cond1_order %in% names(comp_names) & cond1_order != ref1]
    if(length(level_names) >= 2){
      for(i in 1:(length(level_names)-1)){
        a <- level_names[i]
        b <- level_names[i+1]
        if(!(a %in% colnames(status_df)) || !(b %in% colnames(status_df))) next
        tab <- table(status_df[[a]], status_df[[b]])
        links_acc <- rbind(
          links_acc,
          data.frame(from=paste0(a, " DE"), to=paste0(b, " DE"), value=ifelse("DE" %in% rownames(tab) && "DE" %in% colnames(tab), tab["DE","DE"], 0), stringsAsFactors = FALSE),
          data.frame(from=paste0(a, " DE"), to=paste0(b, " Not DE"), value=ifelse("DE" %in% rownames(tab) && "Not DE" %in% colnames(tab), tab["DE","Not DE"], 0), stringsAsFactors = FALSE),
          data.frame(from=paste0(a, " Not DE"), to=paste0(b, " DE"), value=ifelse("Not DE" %in% rownames(tab) && "DE" %in% colnames(tab), tab["Not DE","DE"], 0), stringsAsFactors = FALSE),
          data.frame(from=paste0(a, " Not DE"), to=paste0(b, " Not DE"), value=ifelse("Not DE" %in% rownames(tab) && "Not DE" %in% colnames(tab), tab["Not DE","Not DE"], 0), stringsAsFactors = FALSE)
        )
      }
    }

    links_acc <- links_acc[links_acc$value > 0, , drop = FALSE]
    if(nrow(links_acc) == 0) next

    nodes=data.frame(name=unique(c(links_acc$from, links_acc$to)), stringsAsFactors = FALSE)
    links=data.frame(
      source=match(links_acc$from, nodes$name) - 1,
      target=match(links_acc$to, nodes$name) - 1,
      value=links_acc$value
    )

    plotname <- paste("sankey_plot", p, sep = "_")
    output[[plotname]] <- renderPlotly({
      plot_ly(
        type = "sankey",
        arrangement = "snap",
        node = list(
          label = nodes$name,
          pad = 15,
          thickness = 20
        ),
        link = list(
          source = links$source,
          target = links$target,
          value = links$value
        )
      )
    })
  }
}
