# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")



############### Augment synthetic toxic cases to original train to evaluate performance of classifiers #################


# Generator name used in the file names -> folder in Data/Train
folders<-c(ctgan="CTGAN",tvae="TVAE",tabsyn="TabSYN",tabpfn="TabPFN")
options<-names(folders)

# Existing Train_augmented files are kept unless this is TRUE
overwrite_sets<-FALSE

for(fold in 1:5){
  data_train<-read.csv(paste0("Data/Train/Original/Train_set_",fold,'.csv'))
  for(option in options){
    folder<-paste0("Data/Train/",folders[[option]],"/")
    out_file<-paste0(folder,"Train_augmented_",option,"_",fold,".csv")
    if(file.exists(out_file) && !overwrite_sets){
      message("Kept existing ",out_file)
      next
    }
    data_synthetic<-read.csv(paste0(folder,option,"_cases_",fold,".csv"))
    data_augmented<-rbind(data_train,data_synthetic)
    write.csv(data_augmented,file=out_file,
              quote=FALSE,row.names=FALSE)
  }
  
}

