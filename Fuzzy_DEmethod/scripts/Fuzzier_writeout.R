
intra_memberships=data.frame()
for( i in dataset@intraObjects){
  temp=data.frame(dataset@raw_signals$id,get_mainmembership_dt(i@combined_signals))
  names(temp)=c("id",i@name)
  if(nrow(intra_memberships)==0){ intra_memberships=temp
  }else{ intra_memberships=merge(intra_memberships,temp,by="id",all=TRUE) }
}


write.table(intra_memberships,paste0(configs$output_folder,"/conditionwise_signal_mainmembership.tsv"),row.names = FALSE,col.names = TRUE,quote = FALSE,sep="\t")


foldchange_membership_inter=data.frame()
foldchange_membership_icross=data.frame()

for( ix in names(dataset@result)){
  i=dataset@result[[ix]]
  temp=data.frame(i$id,i$INTER_main_membership)
  names(temp)=c("id",ix)
  if(nrow(foldchange_membership_inter)==0){ foldchange_membership_inter=temp
  }else{ foldchange_membership_inter=merge(foldchange_membership_inter,temp,by="id",all=TRUE) }
  
  
  temp=data.frame(i$id,i$ICROSS_main_membership)
  names(temp)=c("id",ix)
  if(nrow(foldchange_membership_icross)==0){ foldchange_membership_icross=temp
  }else{ foldchange_membership_icross=merge(foldchange_membership_icross,temp,by="id",all=TRUE) }
  
}


plot_colHistogram(remove_idfield(foldchange_membership_inter))
plot_colHistogram(remove_idfield(foldchange_membership_icross))


write.table(foldchange_membership_inter,paste0(configs$output_folder,"/comparisonwise_fc_inter_mainmembership.tsv"),row.names = FALSE,col.names = TRUE,quote = FALSE,sep="\t")
write.table(foldchange_membership_icross,paste0(configs$output_folder,"/comparisonwise_fc_icross_mainmembership.tsv"),row.names = FALSE,col.names = TRUE,quote = FALSE,sep="\t")
