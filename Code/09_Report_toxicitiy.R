# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/Scott_Knott"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

######################### 8. Report extraction ####################


# Uses the "Dataset" object created by 08_Scott_Knott_script.R (same R session)
algs<-unique(Dataset$Algorithm)
sdgs<-unique(Dataset$SDG)


mcc_tab<-NULL
for(alg in algs){
  for(sdg in sdgs){
    val<-round(mean(Dataset$MCC[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    sd_j<-round(sd(Dataset$MCC[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    
    df_temp<-data.frame(Algorithm=alg,SDG=sdg,MCC=paste0(val,' (',sd_j,')'))
    mcc_tab<-rbind(mcc_tab,df_temp)
  }
}


bal_arr<-c()
auc_arr<-c()
spec_arr<-c()
for(alg in algs){
  for(sdg in sdgs){
    val<-round(mean(Dataset$Bal.Acc[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    sd_j<-round(sd(Dataset$Bal.Acc[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    
    bal_arr<-c(bal_arr,paste0(val,' (',sd_j,')'))
    
    
    val<-round(mean(Dataset$ROCAUC[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    sd_j<-round(sd(Dataset$ROCAUC[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    
    auc_arr<-c(auc_arr,paste0(val,' (',sd_j,')'))
    
    
    val<-round(mean(Dataset$Specificity[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    sd_j<-round(sd(Dataset$Specificity[Dataset$Algorithm==alg & Dataset$SDG==sdg]),3)
    
    spec_arr<-c(spec_arr,paste0(val,' (',sd_j,')'))
    
    

    
  }
}


mcc_tab$Balanced.Accuracy<-bal_arr
mcc_tab$AUC.ROC<-auc_arr
mcc_tab$Specificity<-spec_arr





alg_sens_tab<-NULL
for(alg in algs){
  val<-round(mean(Dataset$Sensitivity[Dataset$Algorithm==alg]),3)
  sd_j<-round(sd(Dataset$Sensitivity[Dataset$Algorithm==alg]),3)
  
  df_temp<-data.frame(Algorithm=alg,Sensitivity=paste0(val,' (',sd_j,')'))
  alg_sens_tab<-rbind(alg_sens_tab,df_temp)
}



sdg_sens_tab<-NULL
for(sdg in sdgs){
  val<-round(mean(Dataset$Sensitivity[Dataset$SDG==sdg]),3)
  sd_j<-round(sd(Dataset$Sensitivity[Dataset$SDG==sdg]),3)
  
  df_temp<-data.frame(SDG=sdg,Sensitivity=paste0(val,' (',sd_j,')'))
  sdg_sens_tab<-rbind(sdg_sens_tab,df_temp)
}



library(officer)
library(flextable)

doc <- read_docx()

doc <- body_add_par(doc, "Table 1. Interactions", style = "heading 1")
doc <- body_add_flextable(doc, autofit(flextable(mcc_tab)))

doc <- body_add_par(doc, "Table 2. Sensitivity - Algorithm", style = "heading 1")
doc <- body_add_flextable(doc, autofit(flextable(alg_sens_tab)))

doc <- body_add_par(doc, "Table 3. Sensitivity - Specificity", style = "heading 1")
doc <- body_add_flextable(doc, autofit(flextable(sdg_sens_tab)))

print(doc, target = file.path(OUT_DIR, "Report_SK_toxicity.docx"))
