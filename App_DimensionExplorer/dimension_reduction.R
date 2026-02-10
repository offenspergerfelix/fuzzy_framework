## code for dimension reduction methods: https://rpubs.com/Saskia/520216
observeEvent(input$calc_dimred, {
  update_dimred()
})


observeEvent(input$selected_pathway1, {
  req(input$selected_pathway1)
  
  update_countdata(input$selected_pathway1,1)
  update_dimred()
  
})

update_countdata=function(selected,number){
  #isolate({
  # updateSelectizeInput(inputId = "selected_pathway1", choices = c("",PATHWAYnames),selected=selected,server = TRUE)
  # updateSelectizeInput(inputId = "selected_pathway2", choices = c("",PATHWAYnames),selected=selected,server = TRUE)
  # updateSelectizeInput(inputId = "selected_pathway3", choices = c("",PATHWAYnames),selected=selected,server = TRUE)
  #})   
index=match(selected,PATHWAYnames)
geneset=PATHWAYS[[index]]$genes
print(geneset)
COUNTDATA_USED<<-COUNTDATA[ sub("\\..*", "", COUNTDATA$ID) %in% geneset,]
if(nrow(COUNTDATA_USED)==0)message("No overlap of geneset and counts")
}

get_dimred_df=function(dimred_method,COUNTDATA,dim1,dim2){
      if( dimred_method=="PCA" ){
        reduced_dimensions <- prcomp(t(COUNTDATA[,-1]))
        dimred_df <- data.frame(
          DIM1 = reduced_dimensions$x[, dim1],
          DIM2 = reduced_dimensions$x[, dim2]
        )
      }else if( dimred_method=="MDS" ){
        dist <- dist(t(COUNTDATA[,-1]), method = "canberra")
        mds <- cmdscale(dist, eig = TRUE, k = 2)
        
        dimred_df <- data.frame(
          DIM1 = mds$points[, dim1],
          DIM2 = mds$points[, dim2]
        )
        
      }else if( dimred_method=="ICA" ){
        library(ica)
        ica <- icafast(t(COUNTDATA[,-1]), 2,
                       center = TRUE, maxit = 100,
                       tol = 1e-6
        )
        
        dimred_df <- data.frame(
          DIM1 = ica$Y[, dim1],
          DIM2 = ica$Y[, dim2]
        )
        
      }else if( dimred_method=="TSNE" ){
        tsne <- Rtsne(t(COUNTDATA[,-1]),
                      pca = FALSE, perplexity = 10,
                      theta = 0.0
        )
        
        dimred_df <- data.frame(
          DIM1 = tsne$Y[, dim1],
          DIM2 = tsne$Y[, dim2]
        )
        
      }else if( dimred_method=="UMAP" ){
        umap <- umap(t(COUNTDATA[,-1]),
                     n_neighbors = 15,
                     min_dist = 1, spread = 5
        )
        
        dimred_df <- data.frame(
          DIM1 = umap[, dim1],
          DIM2 = umap[, dim2]
        )
      }else if( dimred_method=="AUTOENCODER" ){
        if(!requireNamespace("ruta", quietly = TRUE)){
          stop("AUTOENCODER requires the optional package 'ruta'. Install it or choose another method.")
        }
        x <- as.matrix(t(COUNTDATA[,-1]))
        ruta <- ruta::autoencode(scale(x), 2, type = "robust", 
                           activation = "tanh")
        
        dimred_df <- data.frame(
          DIM1 = ruta[, dim1],
          DIM2 = ruta[, dim2]
        )
        
        
      }else if( dimred_method=="PHATE" ){
        if(!requireNamespace("phateR", quietly = TRUE)){
          stop("PHATE requires the optional package 'phateR'. Install it or choose another method.")
        }
        x <- as.matrix(t(COUNTDATA[,-1]))
        phate <- phateR::phate(scale(x))
        
        dimred_df <- data.frame(
          DIM1 = phate$embedding[, dim1],
          DIM2 = phate$embedding[, dim2]
        )
        
      }
      return(dimred_df)

}



update_dimred=function(){
  message("[dimension_reduction.R] Update Dimension Reduction")
  req(COUNTDATA_USED, CONDMAP)
  dimred_method=input$dr_method
  dim1=1
  dim2=2
  dimred_df=get_dimred_df(dimred_method,COUNTDATA_USED,dim1,dim2)

  dimred_df=cbind(dimred_df,CONDMAP)
  dimred_df_copy=dimred_df
  ##here that we have dimension element not as factor 
  dimred_df[DIMENSIONS]=lapply(dimred_df[DIMENSIONS],as.factor)
  plot_out=ggplot(dimred_df, aes(x = DIM1, y = DIM2)) +
    geom_point()+ scale_color_brewer(palette = input$dr_colorscheme)+
    ggtitle(paste("Dimension reduction method:",dimred_method))

  #####arrows
  if(!is.null(input$first_order_dim1)&&input$first_order_dim1!=""){
    dimred_df["dim_used"]=dimred_df_copy[input$first_order_dim1]
    
    elements=unlist(unique(CONDMAP[input$first_order_dim1]))
    if(is.null(REFERENCES)){
      dim_reference=elements[1]
    }else{
      dim_reference=REFERENCES$V2[REFERENCES$V1==input$first_order_dim1]
      if(length(dim_reference)==0) dim_reference=elements[1]
    }
    
    centroids <- as.data.frame(dimred_df %>%
                                 group_by_at(vars(one_of(c(DIMENSIONS,"dim_used")))) %>%
                                 summarize(DIM1=mean(DIM1),DIM2=mean(DIM2)) )
    plot_out=plot_out+geom_point(data=centroids,shape=8,color="red")
    element_order=c(dim_reference,elements[!elements %in% dim_reference])
    
    centroids$plot_order=match(unlist(centroids["dim_used"]),as.factor(element_order))-1

    for( i in 1:(length(element_order)-1)){

      c_from=centroids[centroids['plot_order']==(i-1),]
      c_to=centroids[centroids['plot_order']==i,]
      rest_dimensions=DIMENSIONS[!DIMENSIONS %in% input$first_order_dim1]
      joinable=c()
      
     
      for(x in rest_dimensions){
       
        if( any(unlist(c_from[x]) %in% unlist(c_to[x])) ){
          joinable=c(joinable,x)
        }
      }
      ## test what happens if joinable=0
      #message(paste0("joinable",joinable))
      
      c=merge(c_from,c_to,by = joinable)

      names(c)[!names(c)%in% c("DIM1.x","DIM2.x")]=gsub(".x","",names(c)[!names(c)%in% c("DIM1.x","DIM2.x")])
      plot_out=plot_out+ geom_segment(data=c,aes(x = DIM1.x, y = DIM2.x, xend = DIM1.y, yend = DIM2.y),
                                      arrow = arrow(length = unit(0.2, "cm")))
    }
  
  }
  ##### user choices
  if(!is.null(input$dr_color)&&input$dr_color!=""){
    message("[dimension_reduction.R] Update color")
    message(input$dr_color)
    
    
    plot_out=plot_out+(aes_string(color=input$dr_color))
  }

  if(!is.null(input$dr_shape)&&input$dr_shape!=""){
    print(dimred_df)
    plot_out=plot_out+(aes_string(shape=input$dr_shape))
  }
  if(!is.null(input$dr_size)&&input$dr_size!=""){
    
    vvalues=unique(unlist(dimred_df[input$dr_size]))
    vsize=seq(2,5,length.out=length(vvalues))
    names(vsize)=vvalues
    
    print(vsize)
    
    plot_out=plot_out+(aes_string(size=input$dr_size))+scale_size_manual(values =vsize)
  }
  if(!is.null(input$dr_facet)&&input$dr_facet!=""){
    ## still wrong
    plot_out=plot_out+facet_wrap(as.formula(paste("~", paste(input$dr_facet, collapse = "+"))))
  }
  
  

  output$dimred=renderPlot({print(plot_out)})
  
}
