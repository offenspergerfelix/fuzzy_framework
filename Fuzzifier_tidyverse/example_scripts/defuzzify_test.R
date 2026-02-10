suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

FUZZIFIER_PATH <- file.path("..", "Fuzzifier_tidyverse", "fuzzifier.R")
if (!file.exists(FUZZIFIER_PATH)) {
  stop("Missing fuzzifier: ", FUZZIFIER_PATH)
}
source("../Fuzzifier_tidyverse/fuzzifier.R")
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

fuzzify_data=function(data_in,params,type,open_sides=TRUE,names=NULL,col_value=2,col_features=1,col_sample=1,col_condition=7,scale=TRUE){
  
  
  fv=generate_fuzzy_concepts(params=params ,type=type,interval=data_in[[col_value]], names = names,open_sides=open_sides,scale=scale)
  names(fv)=c("signal","membership","set")
  fv=lapply(unique(fv$set),function(x){
    temp=fv[fv$set==x,]
    temp$features=data_in[[col_features]]
    if(!is.null(col_sample))temp$sample=data_in[[col_sample]]
    if(!is.null(col_condition))temp$condition=data_in[[col_condition]]
    temp
  })
  
  return(do.call(rbind,fv))
  
}


defuzzify <- function(memberships, type, params,interval,method="centroid",open_sides=TRUE) {

  #memberships=fuzzy_data
  FSnames=unique(memberships$set)
  FEATUREnames=unique(memberships$features)
  mainFuzzySets <-memberships%>%group_by(features)%>% summarize(mainSet = set[which.max(membership)],membership = max(membership))%>%ungroup()
    

  if (method == "centroid") {
    dummyMemberships <- generate_fuzzy_concepts(params=params,type=type,interval=interval,names=FSnames)
    dummyMemberships=dummyMemberships%>%group_by(set)%>%mutate(reference=x*y/sum(y))
    referenceV=dummyMemberships%>%group_by(set)%>%summarize(reference=sum(reference))
    referenceValue=unlist(referenceV["reference"])
    names(referenceValue)=unlist(referenceV["set"])
  } else if (method == "bisector") {
    referenceValue <- rep(NA, length(FSnames))
    if (type == "tri") {
      
      for (idx in seq_along(params)) {
        p <- params[[idx]]
        FS <- colnames(FSnames)[idx]
        subareas <- c(0.5 * (p[2] - p[1]), 0.5 * (p[3] - p[2]))
        halfArea <- 0.5 * sum(subareas)
        
        if (subareas[1] >= halfArea) {
          referenceValue[idx] <- p[1] + sqrt(2 * halfArea * (p[2] - p[1]))
        } else {
          referenceValue[idx] <- p[3] - sqrt(2 * halfArea * (p[3] - p[2]))
        }
      }
      names(referenceValue) <- FSnames
      
   } else if (type == "trap") {
      for (idx in seq_along(params)) {
        p <- params[[idx]]
        FS <- colnames(FSnames)[idx]
        subareas <- c(0.5 * (p[2] - p[1]), p[3] - p[2], 0.5 * (p[4] - p[3]))
        halfArea <- 0.5 * sum(subareas)
        
        if (subareas[1] >= halfArea & subareas[1] + subareas[2] < halfArea) {
          referenceValue[idx] <- p[1] + sqrt(2 * halfArea * (p[2] - p[1]))
        } else if (subareas[1] + subareas[2] >= halfArea ) {
          referenceValue[idx] <- p[2]+(halfArea -subareas[1])  
        } else {
          referenceValue[idx] <- p[4] - sqrt(2 * halfArea * (p[4] - p[3]))
        }
      }
      names(referenceValue) <- FSnames
    } else if (type == "crisp") {
      referenceValue <- sapply(params, mean)
      names(referenceValue) <- FSnames
    } else if (type == "gauss") {
      referenceValue <- sapply(params, function(x) x[1])
      names(referenceValue) <- FSnames
    } else {
      stop("Only trapezoidal (\"trapezoidal\"), crisp (\"crisp\"), Gaussian (\"gauss\") functions are allowed.")
    }
  }
  
  # Prepare dictionary for candidate defuzzified values.
  defuzzyDict <- lapply(FSnames, function(x) list() )
  names(defuzzyDict) <- FSnames
  
  # Trapezoidal membership functions
  if  (type == "tri"){
    
    for (idx in seq_along(params)) {
      name <- FSnames[idx]
      p <- params[[idx]]
      
      defuzzyDict[[name]]=lapply(FEATUREnames, function(x) list() )
      names(defuzzyDict[[name]])=FEATUREnames
      
      
      #implement opensides if membership==1
      fxValues0 <-(memberships%>%filter(set==name& membership==0))$features 
      fxValues1 <-(memberships%>%filter(set==name& membership==1))$features 
      
      fxValuesFloat<-(memberships%>%filter(set==name& (membership>0) & (membership<1)))$features 
      
      fxMemberships=(memberships%>%filter(set==name& (membership>0) & (membership<1)))$membership

    if(open_sides ==TRUE & name==FSnames[1]) {
      
    defuzzyDict[[name]][fxValues1]<- lapply(seq_along(fxValues1), function(x) interval[interval<=p[2]])
    }else if(open_sides ==TRUE & name==FSnames[length(FSnames)]){
      defuzzyDict[[name]][fxValues1]<- lapply(seq_along(fxValues1), function(x) interval[interval>=p[2]])
    }
    defuzzyDict[[name]][fxValues0]<- lapply(seq_along(fxValues0), function(x) interval[interval<=p[1]|interval>=p[3]])
    defuzzyDict[[name]][fxValuesFloat] <- lapply(seq_along(fxValuesFloat), function(x)c(   fxMemberships[x] * (p[2] - p[1]) + p[1], p[3] - fxMemberships[x] * (p[3] - p[2]))     ) 
        
        
    }
    
  }else if (type == "trap") {
      if (!all(sapply(params, length) == 4)) stop("There should be exactly 4 parameters for each trapezoidal membership function.")
      
      
      for (idx in seq_along(params)) {
        name <- FSnames[idx]
        p <- params[[idx]]
        
        defuzzyDict[[name]]=lapply(FEATUREnames, function(x) list() )
        names(defuzzyDict[[name]])=FEATUREnames
        
        fxValues0 <-(memberships%>%filter(set==name& membership==0))$features 
        fxValues1 <-(memberships%>%filter(set==name& membership==1))$features 
        fxValuesFloat<-(memberships%>%filter(set==name& (membership>0) & (membership<1)))$features 
  
        fxMemberships=(memberships%>%filter(set==name& (membership>0) & (membership<1)))$membership
        
        defuzzyDict[[name]][fxValues0]<- lapply(seq_along(fxValues0), function(x) interval[interval<p[1]|interval>p[4]])
       
         if(open_sides ==TRUE & name==FSnames[1]){
          defuzzyDict[[name]][fxValues1]<- lapply(seq_along(fxValues1), function(x) interval[interval<=p[3]])
        }else if(open_sides ==TRUE & name==FSnames[length(FSnames)]){
          defuzzyDict[[name]][fxValues1]<- lapply(seq_along(fxValues1), function(x) interval[interval>=p[2]])
        } else{
          defuzzyDict[[name]][fxValues1]<- lapply(seq_along(fxValues1), function(x) interval[interval>p[2]&interval<p[3]])
          
        }
        
        defuzzyDict[[name]][fxValuesFloat] <- lapply(seq_along(fxValuesFloat), function(x)c(    fxMemberships[x] * (p[2] - p[1]) + p[1],p[4] - fxMemberships[x] * (p[4] - p[3])) ) 
        
      }
    
  }else if (type=="crisp"){
      
    for (idx in seq_along(params)) {
      
    name <- FSnames[idx]
    p <- params[[idx]]
    
    defuzzyDict[[name]]=lapply(FEATUREnames, function(x) list() )
    names(defuzzyDict[[name]])=FEATUREnames
    
    fxValues0 <-(memberships%>%filter(set==name& membership==0))$features 
    fxValues1 <-(memberships%>%filter(set==name& membership==1))$features 


    defuzzyDict[[name]][fxValues0]<- lapply(seq_along(fxValues0), function(x) interval[interval<p[1]|interval>p[2]])
    defuzzyDict[[name]][fxValues1]<- lapply(seq_along(fxValues1), function(x) interval[interval>=p[1]&interval<=p[2]])
    }
  }else if (type=="gauss"){
    stop("WRITE gaussian funciton")
    
  }else{
    stop("Only triangular (\"tri\"),  trapezoidal (\"trap\"), crisp (\"crisp\"), Gaussian (\"gauss\") functions are allowed.")
    
  }
  
  # Handling Crisp and Gaussian cases follows the same idea.
  
  # Prepare output defuzzy values.
  defuzzyValues <- rep(NA, length(FEATUREnames))
  names(defuzzyValues) <- FEATUREnames
  
  for (sample in FEATUREnames) {
    defuzzyResult <-lapply(defuzzyDict,function(x) x[[sample]])
    
 
   candidates <- Reduce(intersect, lapply(defuzzyResult,function(x) unique(round(x,1))))
   #if(length( candidates)==0)stop(paste("NO common ids",sample))
    
    if (length(candidates) == 0) {
      print(sample)
      print(defuzzyResult)
      defuzzyValues[sample] <- NA
    } else if (method == "mean") {
      defuzzyValues[sample] <- mean(candidates)
    } else if (method == "min") {
      defuzzyValues[sample] <- min(candidates)
    } else if (method == "max") {
      defuzzyValues[sample] <- max(candidates)
    } else if (method %in% c("centroid", "bisector")) {
      print(method)
      print(referenceValue)
      if(length(candidates)==1){
        defuzzyValues[sample]=candidates[1]
      }
      defuzzyValues[sample] <- candidates[which.min(abs(candidates - referenceValue[mainFuzzySets$mainSet[mainFuzzySets$features==sample]]))]
    }
  }
  
  return(defuzzyValues)
}




signal=runif(1000,min=0,max=10)



params=list(c(0,3),c(3,6),c(6,10))
type="crisp"


params=list(c(0,1,2,3),c(2,3,5,6),c(5,6,9,10))
type="trap"
interval=seq(0,10,0.01)
FSnames=c("LOW","MEDIUM","HIGH")


your_data=data.frame(signal=(signal),feature=paste0("f",1:1000))
fuzzy_data <- fuzzify_data(your_data,params=params,type=type,open_sides=TRUE,col_value=1,col_features=2,col_sample=NULL,col_condition=NULL,scale=FALSE,names=FSnames)


library(ggplot2)
library(cowplot)
library(RColorBrewer)

# Collect defuzzified values for multiple methods
defuzzvalues <- data.frame()
for (m in c("min","max","mean","centroid","bisector")) {
  defuzzvalues <- rbind(
    defuzzvalues,
    data.frame(
      signal = signal,
      defuzz = defuzzify(fuzzy_data, type, params, interval, method = m),
      method = m
    )
  )
}

# Generate fuzzy concepts
fc <- generate_fuzzy_concepts(params = params, type = type, interval = interval, names = FSnames)

# Panel 1: defuzzified values
gg1 <- ggplot(defuzzvalues, aes(x = signal, y = defuzz, color = method, shape = method)) +
  geom_point(size = 2, alpha = 0.8) +
  scale_color_brewer(palette = "Set2") +
  labs(x = "Signal", y = "Defuzzified Value", color = "Method", shape = "Method") +
  theme_classic(base_size = 14) +
  theme(legend.position = "top")

# Panel 2: fuzzy sets
gg2 <- ggplot(fc, aes(x = x, y = y, color = set)) +
  geom_line(size = 1) +
  labs(x = "Signal", y = "Membership", color = "Fuzzy Set") +
  scale_color_brewer(palette = "Dark2") +
  theme_classic(base_size = 14) +
  theme(legend.position = "top")

# Panel 3: histogram of raw signals
gg3 <- ggplot(data.frame(signal = signal), aes(x = signal)) +
  geom_histogram(fill = "#377eb8", color = "white", bins = 30, alpha = 0.7) +
  labs(x = "Signal", y = "Count") +
  theme_classic(base_size = 14)

# Title
title <- ggdraw() + draw_label(
  "Loss of Information During Defuzzification with Trapezoid Data",
  fontface = "bold",
  size = 16,
  hjust = 0.5
)

# Combine panels
final_plot <- cowplot::plot_grid(
  title, gg1, gg2, gg3,
  rel_heights = c(0.15, 2, 1, 1),
  ncol = 1,
  align = "v"
)

print(final_plot)

ggsave("./Fuzzifier_tidyverse/defuzz_loss_trapezoid.pdf",width=8,height=10)
