# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/External_validation"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

library(mlr3); library(mlr3learners); library(mlr3extralearners)
library(mlr3tuning); library(paradox); library(lightgbm)

SEED <- 42; TARGET <- "toxicity"; POS <- "Toxic"; NEG <- "nonToxic"
set.seed(SEED)

# 1. Load the final augmented training set (980 rows, 490/490)
train <- read.csv("Data/Whole/Augmented_TabSYN_set.csv", stringsAsFactors = TRUE)
train[[TARGET]] <- factor(train[[TARGET]], levels = c(NEG, POS))  # Toxic = positive class

# 2. Task. The "stratum" role preserves the class ratio in every inner fold
task_train <- as_task_classif(train, target = TARGET, positive = POS, id = "train_TabSYN_final")
task_train$set_col_roles(TARGET, roles = c("target", "stratum"))

# 3. Same search space as the other LightGBM scripts
lgb_space <- ps(
  num_iterations   = p_int(lower = 1, upper = 5000),
  learning_rate    = p_dbl(lower = 1e-4, upper = 1, logscale = TRUE),
  max_depth        = p_int(lower = 1, upper = 20),
  feature_fraction = p_dbl(lower = 0.1, upper = 1),
  bagging_fraction = p_dbl(lower = 0.1, upper = 1),
  lambda_l1        = p_dbl(lower = 1e-3, upper = 1000, logscale = TRUE),
  lambda_l2        = p_dbl(lower = 1e-3, upper = 1000, logscale = TRUE)
)

# 4. AutoTuner: random search, 50 evaluations, inner 3-fold CV, MCC as the target
at <- AutoTuner$new(
  learner      = lrn("classif.lightgbm", predict_type = "prob", bagging_freq = 1),
  resampling   = rsmp("cv", folds = 3),
  measure      = msr("classif.mcc"),
  search_space = lgb_space,
  terminator   = trm("evals", n_evals = 50),
  tuner        = tnr("random_search")
)

# 5. Tuning, then automatic refit of the best configuration on the whole training set
set.seed(SEED)
at$train(task_train)

# 6. Save the model and the best hyperparameters
saveRDS(at, file.path(OUT_DIR, "LightGBM_TabSYN_final_model.rds"))
best <- at$tuning_result$x_domain[[1]]
print(best)
write.csv(as.data.frame(best), file.path(OUT_DIR, "LightGBM_TabSYN_final_hyperparameters.csv"), row.names = FALSE)
cat("Best inner-CV MCC:", round(at$tuning_result$classif.mcc, 3), "\n")




library(dplyr); library(readxl); library(mlr3); library(mlr3learners)
library(mlr3extralearners); library(mlr3tuning); library(pROC)

POS <- "Toxic"; NEG <- "nonToxic"; TARGET <- "toxicity"

# 1. Load the training set (for its factor levels) and the external set
train <- read.csv("Data/Whole/Augmented_TabSYN_set.csv", stringsAsFactors = TRUE)
ext   <- read_excel("Data/Raw/Για τελικό έλεγχο (νέο dataset από τον choi et al).xlsx", sheet = 1)
ext   <- as.data.frame(ext)

# 2. Map the names onto the training categories
ext$material <- sub("^(ZnO|TiO2|SiO2|Fe3O4).*", "\\1", ext$material)  # Fe3O4-COOH -> Fe3O4
ext$cell_line <- gsub("-", "_", ext$cell_line)                         # BEAS-2B -> BEAS_2B
ext$log.dose  <- log(ext$dose + 0.001)

# 3. Keep ONLY the training columns (drops cell_type, viability, NNET, dose)
feats <- setdiff(names(train), TARGET)
actual_label <- ext[[TARGET]]                 # keep the original label as well
ext <- ext[, c(feats, TARGET)]

# 4. Same levels as the training set. Unknown levels (CCK-8) become NA; no rows are dropped
for (col in feats[sapply(train[feats], is.factor)])
  ext[[col]] <- factor(ext[[col]], levels = levels(train[[col]]))
ext[[TARGET]] <- factor(ext[[TARGET]], levels = c(NEG, POS))
cat("NA per column:\n"); print(colSums(is.na(ext))[colSums(is.na(ext)) > 0])  # assay = 72 is expected

# 5. Predictions from the final model (threshold 0.5)
at   <- readRDS(file.path(OUT_DIR, "LightGBM_TabSYN_final_model.rds"))
task_ext <- as_task_classif(ext, target = TARGET, positive = POS)
pred <- at$predict(task_ext)

out <- data.frame(Actual = pred$truth, Predicted = pred$response,
                  Prob_Toxic = pred$prob[, POS], Prob_nonToxic = pred$prob[, NEG])
write.csv(out, file.path(OUT_DIR, "External_Predictions_LightGBM_TabSYN.csv"), row.names = FALSE)

# 6. Confusion matrix, metrics, ROC
cm <- table(Actual = out$Actual, Predicted = out$Predicted); print(cm)
sens <- cm[POS,POS]/sum(cm[POS,]); spec <- cm[NEG,NEG]/sum(cm[NEG,])
cat("Sens:", round(sens,3), "Spec:", round(spec,3), "BACC:", round((sens+spec)/2,3), "\n")
roc_obj <- roc(out$Actual, out$Prob_Toxic, levels = c(NEG, POS), direction = "<")
cat("AUC:", round(auc(roc_obj),3), "\n"); plot(roc_obj, legacy.axes = TRUE, print.auc = TRUE)
