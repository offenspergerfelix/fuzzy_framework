library(tidyverse)


samples=readr::read_tsv("/home/users/offensperger/Fuzzifier/input/complex_yeast_heatshock.tsv")
mapping=readr::read_tsv("/home/users/offensperger/Fuzzifier/input/condition.map",col_names=FALSE)
pairs=readr::read_tsv("/home/users/offensperger/Fuzzifier/input/condition.pairs",col_names=FALSE )

mapping_new=list()
samples_new=list()

for(i in 1:nrow(pairs)){
  
  comp=pairs[i,]
  s1=as.character(mapping[mapping[,1]==comp[[1]],-1])
  samples1=samples%>%select(all_of(s1))

  s2=as.character(mapping[mapping[,1]==comp[[2]],-1])
  samples2=samples%>%select(all_of(s2))

  
  foldchanges=do.call(cbind,apply(samples1,2,function(x) log2(x+1)-log2(samples2+1) ))
  samples_new[[i]]=foldchanges
  
  mapping_new[[i]]=c(paste0(comp,collapse = "_VS_"),names(foldchanges))
}
samples_new=cbind(data.frame(ID=samples$ID),do.call(cbind,samples_new))

mapping_new=do.call(rbind,mapping_new)


write.table(samples_new,"/home/users/offensperger/Fuzzifier/input_foldchanges/foldchanges.tsv",quote=FALSE,sep="\t",row.names=FALSE)
write.table(mapping_new,"/home/users/offensperger/Fuzzifier/input_foldchanges/condition.map",quote=FALSE,sep="\t",col.names = FALSE,row.names=FALSE)

pairs_new=list()
for(i in 0:2){
  
  pairs_new[[length(pairs_new)+1]]=data.frame(c1=mapping_new[(1:4+i*4),1] ,c2=mapping_new[(1:4+3*4),1])
}
pairs_new=do.call(rbind,pairs_new)

write.table(pairs_new,"/home/users/offensperger/Fuzzifier/input_foldchanges/condition.pairs",quote=FALSE,sep="\t",col.names = FALSE,row.names=FALSE)


