# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")

########### Scott-Knot results############
### Libraries ####
library(reshape2)
library(psych)
library(ggplot2)
#library(ggExtra)#
library(ggthemes)
library(lmerTest)
library(lsmeans)
library(emmeans)
library("multcompView")
library(dplyr)
library("ScottKnott")
library(rlang)

############################

### Function #####
StatisticalComparison <- function (Dataset, Metric = "Balanced.Accuracy"){
  ### Exploratory Analytics for AUC
  ExploratoryTable <- describeBy(Dataset[,paste0(Metric)], list(Dataset$Algorithm,
                                                                Dataset$SDG),
                                 mat=T)
  
  ExploratoryTable <- ExploratoryTable[,c("group1","group2","n","mean","sd","median","min","max")]
  
  ExploratoryTable <- ExploratoryTable[order(ExploratoryTable$group1,decreasing = F),]
  
  
  ExploratoryTable[,c("mean","sd","median","min","max")]<- lapply(ExploratoryTable[,c("mean","sd","median","min","max")],
                                                                  round, 4)
  
  Boxplots <- ggplot(data = Dataset ,aes(y = SDG , x = Dataset[,Metric])) +
    geom_boxplot()+
    facet_wrap(.~Algorithm)+
    #scale_fill_viridis_d( option = "D", direction = -1)+  
    theme_bw()+
    #removeGrid(x=TRUE, y=TRUE)+
    guides(fill = guide_legend(override.aes = list(alpha = 1,color="black")))+
    theme(legend.position="none",
          strip.text.x = element_text(size = 16, hjust = 0.5, vjust = 0.5, face = 'bold'),
          strip.text.y = element_text(size = 16, hjust = 0.5, vjust = 0.5, face = 'bold'),
          
          legend.title=element_blank(),
          legend.text = element_text(size=30),
          #axis.text.x = element_blank(),
          axis.text.x = element_text(face="bold", color="black", size=15),
          axis.text.y = element_text(face="bold", color="black", size=15),
          #axis.title.x=element_blank(),
          axis.title.x = element_text(face="bold", color="black", size=20),
          axis.title.y = element_text(face="bold", color="black", size=20),
          plot.title = element_text(face="bold", color = "black", size=20))+
    labs(x = "AUC-ROC", y = "SDG")
  
  
  
  # LME model with interaction
  # Formulas
  form_interaction <- as.formula(paste(Metric, "~ Algorithm * SDG + (1 | Fold)"))
  form_main <- as.formula(paste(Metric, "~ Algorithm + SDG + (1 | Fold)"))
  
  # Model comparison
  ModelInteraction <- lmerTest::lmer(form_interaction, data = Dataset, REML = FALSE)
  ModelMain <- lmerTest::lmer(form_main, data = Dataset, REML = FALSE)
  ModelComparison <- anova(ModelInteraction, ModelMain)
  
  p_interaction <- ModelComparison$`Pr(>Chisq)`[2]
  
  
  
 
  
  if (p_interaction>0.05){
    print("Insignificant interaction term")
    
    ModelFinal <- lmer(Dataset[,Metric] ~ Algorithm+SDG+
                         # Preprocess*Dataset+
                         (1 | Fold), 
                       data = Dataset[c("Algorithm","SDG","Fold",Metric)],
                       REML=TRUE)
    
    AnovaTable <- anova(ModelFinal,ddf="Kenward-Roger")
    
    AnovaTable <- AnovaTable [,c(3:6)]
    
    plot(ModelFinal)
    qqnorm(resid(ModelFinal))
    
    # #### Scott Knott
    formula.SK <- paste(Metric,"~","Algorithm+SDG+(1|Fold)")
    
    anv <- lmer(as.formula(formula.SK), data=Dataset[c("Algorithm","SDG","Fold",Metric)])
    
    ### SK results for Algorithm #### 
    SKResults.Algorithm <- ScottKnott::SK(x=anv,
                                          y=Metric,
                                          which='Algorithm')
    
    
    
    SKResultsStatistics.Algorithm <- data.frame(SKResults.Algorithm$info)
    
    Algorithm <- SKResultsStatistics.Algorithm [,1]
    Measure <- SKResultsStatistics.Algorithm [,2]
    Lower <- SKResultsStatistics.Algorithm[,4]
    Upper <- SKResultsStatistics.Algorithm[,5]
    
    ClusterMatrix <- SKResults.Algorithm$out$Result
    ClusterMatrix <- ClusterMatrix[-1]
    ClusterMatrix <- cbind(ClusterMatrix, Group = apply(ClusterMatrix, 1, 
                                                        function(x) paste0(na.omit(x), collapse = "")))
    
    Groups.SK.Algorithm <- data.frame(Algorithm,Measure,Lower,Upper,ClusterMatrix$Group)
    
    colnames(Groups.SK.Algorithm)[5] <- c("Cluster")
    
    ### SK results for SDG #### 
    SKResults.SDG <- ScottKnott::SK(x=anv,
                                          y=Metric,
                                          which='SDG')
    
    SKResultsStatistics.SDG <- data.frame(SKResults.SDG$info)
    
    SDG <- SKResultsStatistics.SDG [,1]
    Measure <- SKResultsStatistics.SDG [,2]
    Lower <- SKResultsStatistics.SDG[,4]
    Upper <- SKResultsStatistics.SDG[,5]
    
    ClusterMatrix <- SKResults.SDG$out$Result
    ClusterMatrix <- ClusterMatrix[-1]
    ClusterMatrix <- cbind(ClusterMatrix, Group = apply(ClusterMatrix, 1, 
                                                        function(x) paste0(na.omit(x), collapse = "")))
    
    Groups.SK.SDG <- data.frame(SDG,Measure,Lower,Upper,ClusterMatrix$Group)
    
    colnames(Groups.SK.SDG)[5] <- c("Cluster")
    
    list(
      ExploratoryTable = ExploratoryTable,
      Boxplots = Boxplots, 
      Groups.SK.Algorithm = Groups.SK.Algorithm,
      Groups.SK.SDG = Groups.SK.SDG)
    
    
  } else {
    print("Significant interaction term was identified")
    
    ModelFinal <- lmer(Dataset[,Metric] ~ Algorithm*SDG+
                         # Preprocess*Dataset+
                         (1 | Fold), 
                       data = Dataset[c("Algorithm","SDG","Fold",Metric)],
                       REML=TRUE)
    
    AnovaTable <- anova(ModelFinal,ddf="Kenward-Roger")
    
    AnovaTable <- AnovaTable [,c(3:6)]
    
    plot(ModelFinal)
    qqnorm(resid(ModelFinal))
    
    # #### Scott Knott
    formula.SK <- paste(Metric,"~","Algorithm*SDG+(1 | Fold)")
    
    anv <- lme4::lmer(as.formula(formula.SK), data=Dataset[c("Algorithm","SDG","Fold",Metric)])
    ### SK results for Algorithm #### 
    Groups.SK.Algorithm <- data.frame()
    
    
    
    #############################################
    for(i in 1:nlevels(Dataset$Algorithm)){
      lv<-levels(Dataset$Algorithm)[i]
      Dataset_i<-Dataset[Dataset$Algorithm==lv,]
      formula.SK <- paste(Metric,"~","SDG+(1 | Fold)")

      anv <- lmer(as.formula(formula.SK), data=Dataset_i[c("Algorithm","SDG","Fold",Metric)])

      SKResults.Algorithm <- ScottKnott::SK(x=anv,
                                            y=Metric,
                                            which='SDG')


      SKResultsStatistics.Algorithm <- data.frame(SKResults.Algorithm$info)

      Algorithm <- lv
      SDG <- SKResultsStatistics.Algorithm [,1]
      Measure <- SKResultsStatistics.Algorithm [,2]
      Lower <- SKResultsStatistics.Algorithm[,4]
      Upper <- SKResultsStatistics.Algorithm[,5]

      ClusterMatrix <- SKResults.Algorithm$out$Result
      ClusterMatrix <- ClusterMatrix[-1]
      ClusterMatrix <- cbind(ClusterMatrix, Group = apply(ClusterMatrix, 1,
                                                          function(x) paste0(na.omit(x), collapse = "")))

      Groups.SK.Algorithm0 <- data.frame(Algorithm,SDG,Measure,Lower,Upper,ClusterMatrix$Group)

      colnames(Groups.SK.Algorithm0)[6] <- c("Cluster")
      Groups.SK.Algorithm <- rbind(Groups.SK.Algorithm, Groups.SK.Algorithm0)
    }

    
    
    ########################################## Rest of the code ###############################
    
    
    Dataset$Interaction <- interaction(Dataset$Algorithm, 
                                       Dataset$SDG, 
                                       sep = "/",
                                       drop=T)
    
    ModelFinalInteraction <- lmer(Dataset[,Metric] ~ Interaction+
                                    # Preprocess*Dataset+
                                    (1 | Fold), 
                                  data = Dataset[c("Interaction","Fold",Metric)],
                                  REML=TRUE)
    
    AnovaTableInteraction <- anova(ModelFinalInteraction,ddf="Kenward-Roger")
    
    AnovaTableInteraction <- AnovaTableInteraction [,c(3:6)]
    
    # #### Scott Knott
    formula.SK.Interaction <- paste(Metric,"~","Interaction+(1 | Fold)")
    
    anvInteraction <- lmer(as.formula(formula.SK.Interaction), 
                           data=Dataset[c("Interaction","Fold",Metric)])
    
    ### SK results for Algorithm #### 
    SKResults.Interaction <- ScottKnott::SK(x=anvInteraction,
                                            y=Metric,
                                            which='Interaction')
    
    
    SKResultsStatistics.Interaction <- data.frame(SKResults.Interaction$info)
    
    AlgorithmxSDG.Interaction <- SKResultsStatistics.Interaction [,1]
    Measure.Interaction <- SKResultsStatistics.Interaction [,2]
    Lower.Interaction <- SKResultsStatistics.Interaction[,4]
    Upper.Interaction <- SKResultsStatistics.Interaction[,5]
    
    ClusterMatrix.Interaction <- SKResults.Interaction$out$Result
    ClusterMatrix.Interaction <- ClusterMatrix.Interaction[-1]
    ClusterMatrix.Interaction <- cbind(ClusterMatrix.Interaction, Group = apply(ClusterMatrix.Interaction, 1, 
                                                                                function(x) paste0(na.omit(x), collapse = "")))
    
    Groups.SK.Interaction <- data.frame(AlgorithmxSDG.Interaction,
                                        Measure.Interaction,
                                        Lower.Interaction,
                                        Upper.Interaction,
                                        ClusterMatrix.Interaction$Group)
    
    colnames(Groups.SK.Interaction)[5] <- c("Cluster")
    
    
    list(
      ExploratoryTable = ExploratoryTable,
      Boxplots = Boxplots,
      Groups.SK.Algorithm =Groups.SK.Algorithm,
      Groups.SK.Interaction = Groups.SK.Interaction) 
  }
  
}


##### Load results ######
load("Results/Combined_augmented.Rda")

Dataset<-data_all_f
Dataset<-Dataset[!Dataset$SDG %in% "gaussian_copula",]
Dataset$Fold<-factor(Dataset$Fold)
Dataset$Algorithm<-factor(Dataset$Algorithm)
Dataset$SDG<-factor(Dataset$SDG)
levels(Dataset$SDG)<-c("CTGAN","Original","SMOTE","TabPFN","TabSYN","TVAE")


res_mcc<-StatisticalComparison(Dataset,Metric="MCC")

res_ROCAUC<-StatisticalComparison(Dataset,Metric="ROCAUC")

res_balAcc<-StatisticalComparison(Dataset,Metric="Bal.Acc")

res_sens<-StatisticalComparison(Dataset,Metric="Sensitivity")

res_spec<-StatisticalComparison(Dataset,Metric="Specificity")


