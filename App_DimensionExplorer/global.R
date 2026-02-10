options(stringsAsFactors=F)
options(ggrepel.max.overlaps = Inf)
options(shiny.maxRequestSize=300*1024^2)

suppressPackageStartupMessages({
  
  library(shiny)
  library(shinyjs)
  library(shinythemes)
  
  library(data.table)
  library(DT)
  
  library(tidyverse)

  library(plotly)
  library(ggplot2)
  library(ggpubr)
  library(GGally)
  library(RColorBrewer)
  
  library(ica)
  library(Rtsne)
  library(uwot)
  
  library(DESeq2)
  
})


CONDMAP=NULL
COUNTDATA_USED=NULL
COUNTDATA=NULL
REFERENCES=NULL
PATHWAYS=NULL
PATHWAYnames=NULL

DIMENSIONS=NULL
DESEQ_RESULTS=list()
PROGRESS_TEXT="Ready."
footer_text = '
<div align="center" style="font-size:11px">Dimension explorer app ver1.0 Developed by:
Felix Offensperger<br><a href="https://www.bio.ifi.lmu.de">More information</a> | <a href="tutorial-link">Tutorial</a>
</div>
'
