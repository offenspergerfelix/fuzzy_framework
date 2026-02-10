observeEvent(input$countdata,{
  upload=as.data.frame(input$countdata)
  countdata=read.csv2(upload$datapath,sep="\t",header=TRUE,check.names=FALSE)
  countdata[,-1]= apply(countdata[,-1],2,as.numeric)
  COUNTDATA_USED<<-countdata
  COUNTDATA<<-countdata
  #COUNTDATA=read.csv2("example/input/count_normed.tsv",sep="\t",header=TRUE,check.names=FALSE)
  output$table_counts <- DT::renderDataTable(COUNTDATA, options = list(pageLength = 5))
  

 # output$overview=renderPlot(ggpairs(COUNTDATA[,-1]))
  
  })

observeEvent(input$condmap,{
  upload=as.data.frame(input$condmap)
  condmap=read.csv2(upload$datapath,sep="\t",header=TRUE)
  
  
  
  n_elements= apply(condmap[,-1],2,function(x)length(unique(x)))
  if(all(n_elements<2)) stop("None of the dimensions has more than two elements. Cannot run.")

  DIMENSIONS<<-names(condmap[c(-1)])[n_elements>1]
  CONDMAP<<-condmap
  #CONDMAP=read.csv2("example/input/count_mapping.tsv",sep="\t",header=TRUE,check.names=FALSE)
  
  update_dimension_sliders(DIMENSIONS)
  output$table_condmap <-  DT::renderDataTable(CONDMAP, options = list(pageLength = 5))
  
})

observeEvent(input$references,{
  upload=as.data.frame(input$references)
  REFERENCES<<-read.csv2(upload$datapath,sep="\t",header=FALSE)
  #REFERENCES=read.csv2("example/input/count_reference.tsv",sep="\t",header=FALSE)

  
})

#read_gmt=function(path){
#  pws=read.csv2(path,sep="\t",header=FALSE)
#  ids=pws$V1
#  names=pws$V2
#  pws=pws[,-c(1,2)]
#  genes=(apply(pws,1,function(x)list(unique(na.omit(x)))))
#  names(genes)=names
#  return(genes)
#  
#}

read_gmt=function(path){
  pws=read.csv2(path,sep="\t",header=FALSE,check.names=FALSE)
  ids=pws$V1
  names=pws$V2
  pws=pws[,-c(1,2)]
  genes=(apply(pws,1,function(x)list(unique(na.omit(x)))))
  names(genes)=names
  return(genes)
}

observeEvent(input$pathways,{
  
  upload=as.data.frame(input$pathways)
  
  ##Write
  PATHWAYS<<-read_gmt(upload$datapath)
  
  PATHWAYnames<<-names(PATHWAYS)
  
  updateSelectizeInput(inputId = "selected_pathway1",
                       choices = c("",PATHWAYnames),selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "selected_pathway2",
                       choices = c("",PATHWAYnames),selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "selected_pathway3",
                       choices = c("",PATHWAYnames),selected=NULL,server = TRUE)
  #PATHWAYS<<-read.GMT("./example/HUMAN_MSIGDB_REACTOME_ENSEMBL_221109.gmt")

})



update_dimension_sliders=function(dimensions){
  dimensions=c("",dimensions)
  message(paste0("[data_upload.R] Dimensions are updated to: ",paste0(dimensions,collapse = ",")))
 

  updateSelectizeInput(inputId = "first_order_dim1",
                 label = "Select first order dimension",
                 choices = dimensions,selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "first_order_dim2",
                       label = "Select first order dimension",
                       choices = dimensions,selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "first_order_dim3",
                       label = "Select first order dimension",
                       choices = dimensions,selected=NULL,server = TRUE)
  
  
  updateSelectizeInput(inputId = "second_order_dim2",
                       label = "Select second order dimension",
                       choices = dimensions,selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "second_order_dim3",
                       label = "Select second order dimension",
                       choices = dimensions,selected=NULL,server = TRUE)
  
  
  updateSelectizeInput(inputId = "dr_color",
                 label = "Select color dimension",
                 choices = dimensions,selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "dr_shape",
                 label = "Select shape dimension",
                 choices = dimensions,selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "dr_size",
                 label = "Select size dimension",
                 choices = dimensions,selected=NULL,server = TRUE)
  updateSelectizeInput(inputId = "dr_facet",
                       label = "Select facet dimension",
                       choices = dimensions,selected=NULL,server = TRUE)
  
}
