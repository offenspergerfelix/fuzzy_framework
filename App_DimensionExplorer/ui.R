###########################################################################################################
## ATACapp
##
##@file: ui.R
##@Developer : Felix Offensperger (offensperger@bio.ifi.lmu.de)
##@Date : 5/18/2022
##@version 1.0
###########################################################################################################
options(spinner.color="#0275D8", spinner.color.background="#ffffff", spinner.size=2)


tagList(
        header=NULL,
        useShinyjs(),
        fluidPage(theme = shinytheme("cerulean"),
                  windowTitle = "DETK",

                  
                  tags$header(titlePanel(
                    fluidRow(
                      column(2, img(height =200 , src = "Gunnarseq.png")), 
                      column(8,  h2(strong("HiDifE High-Dimensional Dimension Explorer"), align = 'left'))
                    ),
                    windowTitle = "DETK" )),
                  
                  navbarPage(title ="", 
                             
                             ##########################################################################################################
                             ## Select Dataset
                             ##########################################################################################################
                            
                              fluidRow(
                                        column(12,
                                               tabsetPanel(id="Tables",
                                                           
                                                           tabPanel(title="Select data",
                                                                    
                                                                    sidebarPanel(
                                                                      
                                                                      fileInput(
                                                                        inputId = "countdata", 
                                                                        label = HTML("<h4>Choose file containing count</h4>(numeric | .tsv)"), 
                                                                        multiple = FALSE,
                                                                        accept = c(".tsv")
                                                                      ),
                                                                      fileInput(
                                                                        inputId = "condmap", 
                                                                        label = HTML("<h4>Choose one sample to condition mapping</h4>(.tsv)"), 
                                                                        multiple = TRUE,
                                                                        accept = c(".tsv")
                                                                      ),
                                                                      fileInput(
                                                                        inputId = "references", 
                                                                        label = HTML("<h4>Choose reference mapping file</h4>(optional | .tsv)"), 
                                                                        multiple = TRUE,
                                                                        accept = c(".tsv")
                                                                      ),
                                                                      fileInput(
                                                                        inputId = "pathways", 
                                                                        label = HTML("<h4>Choose pathwayfile</h4>(optional | .gmt) "), 
                                                                        multiple = TRUE,
                                                                        accept = c(".gmt")
                                                                      )
                                                                      
                                                                    ),
                                                                    mainPanel(
                                                                      DT::dataTableOutput(outputId = "table_condmap"),
                                                                      DT::dataTableOutput(outputId = "table_counts")
                                                                      
                                                                    )
                                                                    
                                                                    
                                                           
                                                           ),
                                                           
                                                           tabPanel(title="Dimension_reduction", 
                                                                    
                                                                    sidebarPanel(
                                                                      tags$h4("Global parameters"),
                                                                      actionButton("calc_dimred", "Make plot!"),
                                                                      selectizeInput(inputId = "first_order_dim1",
                                                                                     label = "Select first order dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "selected_pathway1",
                                                                                     label = "Select gene filter",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      hr(style = "border-top: 1px solid #000000;"),
                                                                      tags$h4("Adjust plot"),
                                                                      selectizeInput(inputId = "dr_method",
                                                                                     label = "Select dimension reduction method",
                                                                                     choices = c("PCA","MDS","ICA","TSNE","UMAP"),selected="PCA",multiple = FALSE),
                                                                      selectizeInput(inputId = "dr_colorscheme",
                                                                                     label = "Select color scheme",
                                                                                     choices = row.names(brewer.pal.info),selected="Set1",multiple = FALSE),
                                                                      selectizeInput(inputId = "dr_color",
                                                                                     label = "Select color dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "dr_shape",
                                                                                     label = "Select shape dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "dr_size",
                                                                                     label = "Select size dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "dr_facet",
                                                                                     label = "Select facet dimension",
                                                                                     choices = NULL,selected=NULL,multiple = TRUE)
                                                                      
                                                                    ),
                                                                    mainPanel(
                                                                    plotOutput("dimred")
                                                                    )
                                                           ),
                                                           
                                                           
                                                           tabPanel(title="Differential expression", 
                                                                    
                                                                    sidebarPanel(
                                                                      actionButton("calc_diffexp", "Run DESeq2!")
                                                                      
                                                                    ),
                                                                    mainPanel(
                                                                      textOutput("diffexp_progress"),
                                                                      
                                                                      uiOutput("diffexp")
                                                                    )
                                                           ),
                                                           
                                                           tabPanel(title="Scatterplots", 
                                                                    
                                                                    sidebarPanel(
                                                                      actionButton("calc_scatter", "Make plot!"),
                                                                      
                                                                      selectizeInput(inputId = "first_order_dim2",
                                                                                     label = "Select first order dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "second_order_dim2",
                                                                                     label = "Select second order dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "selected_pathway2",
                                                                                     label = "Select gene filter",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE)
                                                                    ),
                                                                    mainPanel(
                                                                    uiOutput("scatter")
                                                                    )
                                                           ),
                                                           
                                                           tabPanel(title="Sankey_diagrams", 
                                                                    
                                                                    sidebarPanel(
                                                                      selectizeInput(inputId = "first_order_dim3",
                                                                                     label = "Select first order dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "second_order_dim3",
                                                                                     label = "Select second order dimension",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE),
                                                                      selectizeInput(inputId = "selected_pathway3",
                                                                                     label = "Select gene filter",
                                                                                     choices = NULL,selected=NULL,multiple = FALSE)
                                                                    ),
                                                                    
                                                                    uiOutput("sankey")
                                                           )
                                                           
                                               )
                                        )
                                      
                             ),
                             
                             tags$footer(HTML(footer_text))

                             
                            
                  )
        )
) #for tagList                                                   
