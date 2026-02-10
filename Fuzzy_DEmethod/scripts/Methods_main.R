



setup_packages=function(){
  r = getOption("repos")
  r["CRAN"] = "http://cran.us.r-project.org"
  options(repos = r)
  list.of.packages <- c("RColorBrewer","gplots","dendextend","radiant","here","shiny", "reshape2","plyr","data.table","magrittr","dplyr","Rmisc","ggplot2","fields","ggpubr","DT","see","inline","questionr","ggbeeswarm")
  new.packages <- list.of.packages[!(list.of.packages %in% installed.packages()[,"Package"])] 
  if(length(new.packages)) install.packages(new.packages,quiet=TRUE)
  pckgs=lapply(list.of.packages, require, character.only = TRUE)
  options(datatable.fread.datatable=TRUE)
  #if (!require("BiocManager", quietly = TRUE))
  #  install.packages("BiocManager")
  #BiocManager::install("EnrichmentBrowser")
}

source_scripts=function(){
  
  source("Methods_plotting.R")
  source("Methods_fuzzy.R")
  source("Methods_background.R")
  source("Fuzzifier_ideas.R")
  source("Methods_results.R")
  
}
setup_class=function(){
  setClass("Dataset", representation(name = "character", raw_signals = "data.table",log_signals="data.table",
                                   fuzzyObject="FuzzyObject", sample_mapping="data.table",intraObjects="list", interObjects="list",metrices="list",result="list"),
         prototype=prototype(name=NULL, raw_signals=data.table(NULL), log_signals=data.table(NULL), fuzzyObject=new("FuzzyObject"), 
                             sample_mapping=data.table(NULL),intraObjects=list(),interObjects=list(),metrices=list(),result=list()),contains="FuzzyObject")

}
remove_idfield=function(object){
  if(any(class(object)=="data.table")&"ID" %in% names(object)){ object=object[,-"ID"]
  }else if( "ID" %in% names(object)){ object=object[,!names(object)%in%c("ID")] }

  if(any(class(object)=="data.table")&"id" %in% names(object)){ stop("Still wrong id fields")
  }else if( "id" %in% names(object)){ stop("Still wrong id fields") }

  return(object)
} 

rowMedians=function(df,na.rm=TRUE){
  apply(df, 1, median, na.rm=na.rm)
}
