###########################################################################################################
## ATACapp
##
##@file: server.R
##@Developer : Felix Offensperger (offensperger@bio.ifi.lmu.de)
##@Date : 5/18/2022
##@version 1.0
###########################################################################################################
function(input, output, session) {
  message("server running")
  source("data_upload.R",local = TRUE)
  source("dimension_reduction.R",local = TRUE)
  source("scatterplots.R",local = TRUE)
  source("differential_comparison.R",local = TRUE)
  source("sankey_diagrams.R",local = TRUE)
  
  
}
