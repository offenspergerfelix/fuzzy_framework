setClass("Background_Metrices", representation(name = "character",foldchanges_c1 = "data.frame", sd_c1 = "data.table",foldchanges_c2 = "data.frame", sd_c2 = "data.table",foldchanges_ci = "data.frame", sd_ci = "data.table"),
         prototype=prototype(name=NULL, foldchanges_c1=data.frame(), sd_c1=data.table(), foldchanges_c2=data.frame(), sd_c2=data.table(),foldchanges_ci=data.frame(), sd_ci=data.table()))


plot_ggpairs=function(dataset,c1,c2,featurename,log=FALSE,title=TRUE){
  
  samples_c1=dataset@sample_mapping$sample[dataset@sample_mapping$condition==c1 ]
  samples_c2=dataset@sample_mapping$sample[dataset@sample_mapping$condition==c2]
  if(log ==FALSE){
    pairs=rbind(data.frame(name="c1",sample=samples_c1,signal=unlist(dataset@raw_signals[dataset@raw_signals$ID==featurename,..samples_c1])),data.frame(name="c2",sample=samples_c2,signal=unlist(dataset@raw_signals[dataset@raw_signals$ID==featurename,..samples_c2])))
  }else{
    pairs=rbind(data.frame(name="c1",sample=samples_c1,signal=unlist(dataset@log_signals[dataset@log_signals$ID==featurename,..samples_c1])),data.frame(name="c2",sample=samples_c2,signal=unlist(dataset@log_signals[dataset@log_signals$ID==featurename,..samples_c2])))
  }
  
  means=pairs %>% dplyr::group_by(name) %>% dplyr::summarise(mean=mean(signal))
  
  
  gg=ggplot(pairs, aes(x = name, y = signal,color = name))+ geom_quasirandom(dodge.width=.9,alpha=.9)+theme(legend.position = "none")+
    geom_hline(data=means,aes(yintercept=mean,color=name))
  
  if(title)gg+ggtitle(featurename)+ stat_compare_means(paired = TRUE)
  if(ALL_COMBINATIONS)  gg$layers <- gg$layers[-2]
  return(gg)
}

calc_plot_Feature_Background=function(featurename,foldchanges,background,caption=''){
  ## Show only single genes here!
  ####Write new here!!
  foldchanges_sub=foldchanges[foldchanges$ID==featurename,]

  
  matrices<-dplyr::select(foldchanges_sub,starts_with("FuzzySet_MEAN_"))
  background_feature=as.data.table(melt_WFC(na.omit(matrices),foldchanges_sub$FC))
  
  # background_feature=lapply(1:length(matrices),function(x)melt_WFC(matrices,x,foldchanges_sub$FC[x],foldchanges_sub$FDist[x]))
  background_weighted=get_vector_weightedBackground(background,background_feature)
  check_list=unlist(lapply(background_weighted,function(x)!all(is.na(x))))
  
  background_weighted=data.frame(FC=background_weighted,Category="Background")  
  
  background_weighted=rbind(background_weighted,data.frame(FC=foldchanges_sub$FC,Category="Observed"))
  
  background_weighted=as.data.table(background_weighted)
  
  background_weighted <- background_weighted[, FC:=as.numeric(FC)]
  
  background_weighted$Category=factor( background_weighted$Category,levels=c("Observed","Background"))
  background_weighted$Foldchange_class=rep(caption,nrow(background_weighted))
  return(background_weighted)
  
}




plot_all_background=function(dataset,c1,c2,featurename,caption=""){
  

  foldchanges_c1=slot(dataset@intraObjects[[c1]],"foldchanges")
  background_c1=slot(dataset@intraObjects[[c1]],"background")
  gb1=calc_plot_Feature_Background(featurename,foldchanges_c1,background_c1,caption='Intra 1')
  
  foldchanges_c2=slot(dataset@intraObjects[[c2]],"foldchanges")
  background_c2=slot(dataset@intraObjects[[c2]],"background")
  gb2=calc_plot_Feature_Background(featurename,foldchanges_c2,background_c2,caption='Intra 2')
  
  foldchanges_inter=slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"foldchanges")
  background_inter=slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"background")

  gb3=calc_plot_Feature_Background(featurename,foldchanges_inter,background_inter,caption='Inter')
  
  feature_background=dplyr::bind_rows(list(gb1,gb2,gb3))
  feature_background$Foldchange_class=factor(feature_background$Foldchange_class,levels=c("Intra 1","Intra 2","Inter"))
  gga=ggplot(feature_background[feature_background$Category %in% c("Background")],aes(y=FC,x=Category,fill=Foldchange_class)) + see::geom_violinhalf(bw=0.1)+
    geom_point(data = subset(feature_background, Category %in% c("Observed")),size=2) +
    ggtitle(caption)+facet_grid(~Foldchange_class)+
    theme(axis.title.x=element_blank(),
          axis.ticks.x=element_blank(),legend.position = "none")+
    ggtitle(paste0(featurename," / ",systematic2standard(featurename)))
  
  return(gga)
}
get_sd_curve=function(fuzzy_concept,background){
  matrices<-fuzzy_concept
  names(matrices)=paste0("FuzzySet_MEAN_",names(matrices))
  #heatmap.2(matrices[[10]],  trace = "none", dendrogram="none", Rowv=FALSE, Colv=FALSE, col =  brewer.pal(9, "YlGnBu"))
  background_list=list()
  for( i in 1:nrow(matrices)){
    background_list[[i]]=as.data.table(melt_WFC(na.omit(matrices[i,]),0))
  }
  background_weighted=lapply(background_list,function(x)get_vector_weightedBackground(background,x))
  
  return(unlist(lapply(background_weighted,sd)))
}
get_mean_curve=function(fuzzy_concept,background){
  matrices<-fuzzy_concept
  names(matrices)=paste0("FuzzySet_MEAN_",names(matrices))
  #heatmap.2(matrices[[10]],  trace = "none", dendrogram="none", Rowv=FALSE, Colv=FALSE, col =  brewer.pal(9, "YlGnBu"))
  background_list=list()
  for( i in 1:nrow(matrices)){
    background_list[[i]]=as.data.table(melt_WFC(na.omit(matrices[i,]),0))
  }
  background_weighted=lapply(background_list,function(x)get_vector_weightedBackground(background,x))
  
  return(unlist(lapply(background_weighted,mean)))
}
get_fc_defuzzifiedmean=function(foldchanges,pattern){
  foldchanges_sub=dplyr::select(foldchanges,starts_with(paste0("FuzzySet_",pattern)))
  names(foldchanges_sub)=gsub(paste0("FuzzySet_",pattern),"",names(foldchanges_sub))
  foldchanges$defuzzified=height_defuzzify(foldchanges_sub)
  return(foldchanges)
  
}

plot_overview_background=function(dataset,c1,c2,featurename=NA,detailed=TRUE){
  metrices=dataset@metrices[[paste0(c1,"_VS_",c2)]]


  sd_curve_1=metrices@sd_c1
  sd_curve_2=metrices@sd_c2
  sd_curve_icross=data.frame(interval=dataset@fuzzyObject@interval,sd=pmax(sd_curve_1$sd,sd_curve_2$sd),offset=pmax(sd_curve_1$offset,sd_curve_2$offset),class="I-cross")

  
  sd_curve_i=metrices@sd_ci
 # offset=get_mean_curve(dataset@fuzzyObject@fuzzy_concept,slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"background"))

  sd_curves=rbind(rbind(sd_curve_1,sd_curve_2),rbind(sd_curve_icross,sd_curve_i))
  
  
  sd_curves$class=factor(sd_curves$class,levels=c("Intra 1","Intra 2","I-cross","Inter"))
  if(detailed)print(
  ggplot(sd_curves,aes(x=interval))+ geom_line(aes(y=sd,color=class,linetype=class),linewidth=1)+ggtitle(paste("Standard deviations of the background distributions"))+
  expand_limits( y = 0)+scale_linetype_manual(values=c("solid","solid","dashed","solid"))
  )
  if(detailed)print(
    ggplot(sd_curves,aes(x=interval))+ geom_line(aes(y=offset,color=class,linetype=class),linewidth=1)+ggtitle(paste("Offset (weighted means) of the background distributions"))+
      scale_linetype_manual(values=c("solid","solid","dashed","solid"))
  )


  fc1=metrices@foldchanges_c1
  fc2=metrices@foldchanges_c2
  

  fci=metrices@foldchanges_ci
  fcic=fci
  fcic$class="I-cross"
  
  fc=rbind(rbind(fc1,fc2),rbind(fcic,fci))
  fc$class=factor(fc$class,levels=c("Intra 1","Intra 2","I-cross","Inter"))
  fc$highlight=fc$ID==featurename

  
  if(detailed){

      gg=ggplot(sd_curves,aes(x=interval))+
        geom_hex(data=fc,aes(x=log2_signal,y=FC,fill = log10(..count..)),bins = 100)+
        geom_point(data=subset(fc,highlight==TRUE),aes(x=log2_signal,y=FC,color=direction),size = .1)+
        geom_line(aes(y=offset,color=class),linewidth=.1,linetype = 'dashed',color="grey")+
        geom_line(aes(y=sd+offset,color=class),linewidth=.1)+geom_line(aes(y=-sd+offset,color=class),size=.1)+
        geom_line(aes(y=2*sd+offset,color=class),linewidth=.1,linetype = 'dashed')+geom_line(aes(y=-2*sd+offset,color=class),size=.1,linetype = 'dashed')+
        ggtitle(paste("Standard deviations of the background distributions ",featurename))+#facet_grid(sample~class)+
        scale_fill_gradientn(colours=c(brewer.pal(7,"YlGnBu")))+
        theme(strip.text.y = element_text(size = 4))
    
    ggsave(file=paste0(outputfolder,"/detailed_geneview.pdf"),plot = gg,width=20,height=15)
    
  }
 print(
   ggplot(sd_curves,aes(x=interval))+
     geom_hex(data=fc,aes(x=log2_signal,y=FC,fill = log10(..count..)),bins = 100)+
     geom_point(data=subset(fc,highlight==TRUE),aes(x=log2_signal,y=FC,color=direction),size = 1.5)+
     geom_line(aes(y=offset,color=class),linewidth=1,linetype = 'dashed',color="grey")+
     geom_line(aes(y=sd+offset,color=class),linewidth=1)+geom_line(aes(y=-sd+offset,color=class),size=1)+
     geom_line(aes(y=2*sd+offset,color=class),linewidth=1,linetype = 'dashed')+geom_line(aes(y=-2*sd+offset,color=class),size=1,linetype = 'dashed')+
     ggtitle(paste("Standard deviations of the background distributions ",featurename))+facet_grid(.~class)+
     scale_fill_gradientn(colours=c(brewer.pal(7,"YlGnBu")))
 )
 
 
 
}



plot_result_table=function(dataset,c1,c2,summary="",doplots=FALSE){
  if(summary=="")summary=dataset@result[[paste0(c1,"_VS_",c2)]]
  #summary[is.na(summary)]=0
  table_summary=as.data.frame(table(pmin(summary$C1_main_membership,summary$C2_main_membership),summary$ICROSS_main_membership))
  
  print(
    ggplot(table_summary,aes(x=Var1, y=Var2)) +
      geom_tile(aes(fill=Freq))+
      geom_text(aes(label = Freq))+
      xlab("min C1 or C2 membership (3 is most consistent)")+
      ylab("inter-cross main membership (3 is neutral)")
  )
  
  
  
  table_summary=as.data.frame(table(pmin(summary$C1_main_membership,summary$C2_main_membership),summary$INTER_main_membership))
  
  print(
    ggplot(table_summary,aes(x=Var1, y=Var2)) +
      geom_tile(aes(fill=Freq))+
      geom_text(aes(label = Freq))+
      xlab("min C1 or C2 membership (3 is most consistent)")+
      ylab("inter main membership (3 is neutral)")
  )
  
  
  
  if(doplots) print(
    table(round(rowMeans(dataset@fuzzyObject@main_membership)),summary$INTER_main_membership) %>%
      as.data.frame() %>%
      ggplot() +
      aes(x=Var1, y=Var2, fill=Freq) %>%
      geom_tile()+
      xlab("signal main membership (3 is neutral)")+
      ylab("inter main membership (3 is neutral)")
  )
}
plot_result_table_newcolor=function(summary){
  table_summary=as.data.frame(table(pmin(summary$C1_main_membership,summary$C2_main_membership),summary$ICROSS_main_membership))
  #table_summary=apply(table_summary,2,as.factor)
  #colors=colorRampPalette(c("darkgreen", "lightgreen", "grey", "orange","red"))(5)
  
  colormapping=c("darkgreen", "lightgreen", "grey", "orange","red")
  names(colormapping)=c("1","2","3","4","5")
  
  alphamapping=c(0.2, 0.4, 0.8)
  names(alphamapping)=c("1","2","3")
  
  gg1= ggplot(table_summary,aes(x=Var1, y=Var2)) +
    geom_tile(aes(fill=Var2,alpha=Var1))+
    geom_text(aes(label = Freq,size=Freq))+#,size=6)+
    theme(legend.position = "none")+
    xlab("Consistency")+ scale_x_discrete(limits=c("1","2","3"),labels=c("non-consistent","questionable","consistent"))+
    ylab("Effect")+ scale_y_discrete(limits=c("1","2","3","4","5"),labels=c("Strong down","Down","Neutral","Up","Strong up"))+
    scale_fill_manual(values=colormapping)+
    scale_alpha_manual(values=alphamapping)+
    scale_size_continuous(range = c(5,7))+
    theme_classic()+
    theme(legend.position="none",axis.text.x= element_text(size=12),axis.text.y= element_text(size=12))+
    ggtitle("FFC REP main membership")
  
  
  table_summary=as.data.frame(table(pmin(summary$C1_main_membership,summary$C2_main_membership),summary$INTER_main_membership))
  
  gg2= ggplot(table_summary,aes(x=Var1, y=Var2)) +
    geom_tile(aes(fill=Var2,alpha=Var1))+
    geom_text(aes(label = Freq,size=Freq))+#,size=6)+
    theme(legend.position = "none")+
    xlab("Consistency")+ scale_x_discrete(limits=c("1","2","3"),labels=c("non-consistent","questionable","consistent"))+
    ylab("Effect")+ scale_y_discrete(limits=c("1","2","3","4","5"),labels=c("Strong down","Down","Neutral","Up","Strong up"))+
    scale_fill_manual(values=colormapping)+
    scale_alpha_manual(guide=FALSE,values=alphamapping)+
    scale_size_continuous(range = c(5,7))+
    theme_classic()+
    theme(legend.position="none",axis.text.x= element_text(size=12),axis.text.y= element_text(size=12))+
    ggtitle("FFC COND main membership")
  print(ggarrange(gg1,gg2),)
  
}



get_signaldependent_fuzzy_values=function(sd_curve,fc_summary,doplots=FALSE){
  fObjects=list()  
  roundSignal=round(fc_summary$log2_signal,1)
  roundSignal[is.na(roundSignal) ]=0
  
  for( i in (dataset@fuzzyObject@interval)){
    #    print(paste("Foldchanges in",i,"->",sum(round(fc_summary$defuzzified,1)==i)))
    sd1=sd_curve$sd[sd_curve$interval==i]
    offset1=sd_curve$offset[sd_curve$interval==i]
    
    if(any(roundSignal==i,na.rm=TRUE)){
      subset=subset(fc_summary,roundSignal==i)
      #subset=subset(subset,!is.na(FC))
      if(nrow(subset)>0){
      fuzzy_subinterval=equally_fuzzify(signals = subset[,"FC",drop=FALSE ],IDs=subset$ID,n_fuzzysets = 5,use_rank = FALSE,centers =c(-2*sd1+offset1,-1*sd1+offset1,0+offset1,sd1+offset1,2*sd1+offset1),objectName = paste0("interval",i) ,doplots=FALSE)
      fObjects[[as.character(i)]]=fuzzy_subinterval
      }
    }
  }

  
  
  joined_fuzzy_values=do.call(rbind,lapply(fObjects,function(x)setnames(x@fuzzy_values$FC,c(paste0("Fuzzyset_",1:5),"ID"))))
  joined_fuzzy_values$IDx=with(joined_fuzzy_values, ave(seq_along(ID), ID, FUN=seq_along))
  
  split_joined_fuzzy_values=lapply(unique(joined_fuzzy_values$IDx),function(x)joined_fuzzy_values[joined_fuzzy_values$IDx==x,])
  split_joined_fuzzy_values=lapply(split_joined_fuzzy_values,function(x)x[order(x$ID),!names(x)%in%c("IDx")])
  names(split_joined_fuzzy_values)=paste(1:length(split_joined_fuzzy_values),"name")
  
  combined=combine_fuzzy_signals(split_joined_fuzzy_values,defuzzify=FALSE)
  combined_plt=combined$median[,!names(combined$median)%in%"ID"]
  combined_plt$membership_sum=rowSums(combined_plt)
  combined_melt=reshape2::melt(combined_plt,id.vars=NULL)
  if(doplots)print(ggplot(combined_melt,aes(value,color=value>0.5))+geom_histogram()+facet_grid(.~variable))
  see_cutoff=combined_plt[,!names(combined_plt)%in%c("membership_sum")]
  #lapply(seq(0,1,by=0.1),function(x) print(paste("cutoff",x,"->",paste(names(table(rowSums(see_cutoff>x))),table(rowSums(see_cutoff>x)),sep="=",collapse=";" ))))
  
  combined$mean$main_membership=get_mainmembership_dt(combined$mean[,!names(combined$mean)%in%"ID"])
  return(combined$mean)
}

get_all_signaldependent_fuzzy_values=function(dataset,c1,c2,objectName){
    foldchanges_c1=slot(dataset@intraObjects[[c1]],"foldchanges")
    background_c1=slot(dataset@intraObjects[[c1]],"background")
   
    foldchanges_c2=slot(dataset@intraObjects[[c2]],"foldchanges")
    background_c2=slot(dataset@intraObjects[[c2]],"background")
    
    foldchanges_inter=slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"foldchanges")
    background_inter=slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"background")

  
  
  sd_curve_1=data.table(interval=dataset@fuzzyObject@interval,sd=get_sd_curve(dataset@fuzzyObject@fuzzy_concept,slot(dataset@intraObjects[[c1]],"background")),class="Intra 1")
  sd_curve_1$offset=0
  
#  fc1=cbind(get_fc_defuzzifiedmean(slot(dataset@intraObjects[[c1]],"foldchanges"),"MEAN_"),direction="MEAN",class="Intra 1")
  fc1f=cbind(get_fc_defuzzifiedmean(foldchanges_c1,"FROM_"),direction="FROM",class="Intra 1")
  names(fc1f)[names(fc1f)=="FROM" ]="log2_signal"
  fc1f$TO=NULL
  fc1f$sample=fc1f$sample1
  fc1t=cbind(get_fc_defuzzifiedmean(foldchanges_c1,"TO_"),direction="TO",class="Intra 1")
  names(fc1t)[names(fc1t)=="TO" ]="log2_signal"
  fc1t$FROM=NULL
  fc1t$sample=fc1t$sample2
  
  fc1=rbind(fc1f,fc1t)
  fc1$direction="FROM"

  
  fvalues_c1=get_signaldependent_fuzzy_values(sd_curve=sd_curve_1,fc_summary=fc1)
  names(fvalues_c1)[names(fvalues_c1)!="ID"]=paste0("C1_",names(fvalues_c1)[names(fvalues_c1)!="ID"])
  sd_curve_2=data.table(interval=dataset@fuzzyObject@interval,sd=get_sd_curve(dataset@fuzzyObject@fuzzy_concept,slot(dataset@intraObjects[[c2]],"background")),class="Intra 2")
  sd_curve_2$offset=0
  
#  fc2=cbind(get_fc_defuzzifiedmean(slot(dataset@intraObjects[[c2]],"foldchanges"),"MEAN_"),direction="MEAN",class="Intra 2")
  fc2f=cbind(get_fc_defuzzifiedmean(foldchanges_c2,"FROM_"),direction="FROM",class="Intra 2")
  names(fc2f)[names(fc2f)=="FROM" ]="log2_signal"
  fc2f$TO=NULL
  fc2f$sample=fc2f$sample1
  
  fc2t=cbind(get_fc_defuzzifiedmean(foldchanges_c2,"TO_"),direction="TO",class="Intra 2")
  names(fc2t)[names(fc2t)=="TO" ]="log2_signal"
  fc2t$FROM=NULL
  fc2t$sample=fc2t$sample2
  
  fc2=rbind(fc2f,fc2t)
  fc2$direction="TO"
 
  
  
  fvalues_c2=get_signaldependent_fuzzy_values(sd_curve=sd_curve_2,fc_summary=fc2)
  names(fvalues_c2)[names(fvalues_c2)!="ID"]=paste0("C2_",names(fvalues_c2)[names(fvalues_c2)!="ID"])
  
  
  sd_curve_icross=data.table(interval=dataset@fuzzyObject@interval,sd=pmax(sd_curve_1$sd,sd_curve_2$sd),class="I-cross")
  sd_curve_icross$offset=0
  
  #fci=cbind(get_fc_defuzzifiedmean(slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"foldchanges"),"MEAN_"),direction="MEAN",class="I-cross")
  fcif=cbind(get_fc_defuzzifiedmean(foldchanges_inter,"FROM_"),direction="FROM",class="Inter")
  names(fcif)[names(fcif)=="FROM" ]="log2_signal"
  fcif$TO=NULL
  fcif$sample=fcif$sample1
  
  
  fcit=cbind(get_fc_defuzzifiedmean(foldchanges_inter,"TO_"),direction="TO",class="Inter")
  names(fcit)[names(fcit)=="TO" ]="log2_signal"
  fcit$FROM=NULL
  fcit$sample=fcit$sample2
  
  fci=rbind(fcif,fcit)
  fvalues_cicross= get_signaldependent_fuzzy_values(sd_curve=sd_curve_icross,fc_summary=fci)
  names(fvalues_cicross)[names(fvalues_cicross)!="ID"]=paste0("ICROSS_",names(fvalues_cicross)[names(fvalues_cicross)!="ID"])
  
  
  sd_curve_i=data.table(interval=dataset@fuzzyObject@interval,sd=get_sd_curve(dataset@fuzzyObject@fuzzy_concept,slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"background")),class="Inter")
  offset=get_mean_curve(dataset@fuzzyObject@fuzzy_concept,slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"background"))
  sd_curve_i$offset=offset
#  fci=cbind(get_fc_defuzzifiedmean(slot(dataset@interObjects[[paste0(c1,"_VS_",c2)]],"foldchanges"),"MEAN_"),direction="MEAN",class="Inter")
  fvalues_ci= get_signaldependent_fuzzy_values(sd_curve=sd_curve_i,fc_summary=fci)
  names(fvalues_ci)[names(fvalues_ci)!="ID"]=paste0("INTER_",names(fvalues_ci)[names(fvalues_ci)!="ID"])
  
  
  
  metricesObject=new("Background_Metrices", name = objectName,foldchanges_c1 = fc1, sd_c1 = sd_curve_1,foldchanges_c2 = fc2, sd_c2 = sd_curve_2,foldchanges_ci = fci, sd_ci =sd_curve_i)
           
  
  df_list= list(fvalues_c1, fvalues_c2, fvalues_cicross,fvalues_ci)
  summary=Reduce(function(x, y) base::merge(x, y,by="ID", all=TRUE), df_list, accumulate=FALSE)
  
  alpha <- 0.05
  CI_FC=fci %>% group_by(ID) %>%  dplyr::summarize(FC_mean = mean(FC), FC_lower = mean(FC) - qt(1- alpha/2, (n() - 1))*sd(FC)/sqrt(n()), FC_upper = mean(FC) + qt(1- alpha/2, (n() - 1))*sd(FC)/sqrt(n()))
  summary=merge(summary,CI_FC,by="ID")
  
  return(list(summary=summary,object=metricesObject))
}


