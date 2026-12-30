# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")

# =====================================================================
# PART 2: LightGBM (Hyperparameter Tuning, Testing & Final Model) Augmented data - TabSYN
# =====================================================================
library(dplyr)
library(mlr3)
library(mlr3learners)
library(mlr3extralearners)
library(mlr3tuning)
library(mlr3pipelines)
library(paradox)
library(lightgbm)
library(readxl)

# 1. Basic Settings and Paths -----
base_dir <- "Results/Hyperparameter_tuning"
OUT_DIR  <- file.path(base_dir, "LightGBM_outputs_Augmented_Data_TabSYN")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 42
TARGET <- "toxicity"
POS <- "Toxic"
NEG <- "nonToxic"

# 2. Hyperparameter Search Space -----
# Define the ranges for Random Search (7 parameters aligned with mlr3tuningspaces)
lgb_space <- ps(
  num_iterations   = p_int(lower = 1, upper = 5000),
  learning_rate    = p_dbl(lower = 1e-4, upper = 1, logscale = TRUE),
  max_depth        = p_int(lower = 1, upper = 20),
  feature_fraction = p_dbl(lower = 0.1, upper = 1),
  bagging_fraction = p_dbl(lower = 0.1, upper = 1),
  lambda_l1        = p_dbl(lower = 1e-3, upper = 1000, logscale = TRUE),
  lambda_l2        = p_dbl(lower = 1e-3, upper = 1000, logscale = TRUE)
)

# Define evaluation metrics
measures <- list(msr("classif.mcc"), msr("classif.auc"), msr("classif.bacc"))
tuning_measure <- msr("classif.mcc") # Main metric for tuning

# Initialize lists to store results across folds
hp_rows <- list()
metric_rows <- list()
tuning_results <- list()
best_features_per_fold <- list()

# 3. Outer Loop for the 5 Folds -----
for (i in 1:5) {
  cat("\n######## FOLD", i, "########\n")
  model_name <- paste0("Model_OG_Augmented_TabSYN_", i)
  
  # 1. Define the exact subfolders
  train_path <- "Data/Train/TabSYN"
  test_path  <- "Data/Test"
  
  # 2. Read the files Train_augmented_tabsyn_i.csv and Test_set_i.csv
  train_data <- read.csv(file.path(train_path, paste0("Train_augmented_tabsyn_", i, ".csv")), stringsAsFactors = TRUE)
  test_data  <- read.csv(file.path(test_path,  paste0("Test_set_", i, ".csv")), stringsAsFactors = TRUE)
  
  # Define the target
  train_data[[TARGET]] <- factor(train_data[[TARGET]], levels = c(NEG, POS))
  test_data[[TARGET]]  <- factor(test_data[[TARGET]], levels = c(NEG, POS))
  
  # B. Handle Unseen Categories & Align Types (without changing test_data)
  for (col in setdiff(names(train_data), TARGET)) {
    if (is.factor(train_data[[col]])) {
      test_data[[col]] <- factor(test_data[[col]], levels = levels(train_data[[col]]))
    } else if (is.integer(test_data[[col]])) {
      train_data[[col]] <- as.integer(round(train_data[[col]]))
    }
  }
  
  # Remove rows with NA from test set
  n_bad <- sum(!complete.cases(test_data))
  if (n_bad > 0) {
    warning("Fold ", i, ": Removed ", n_bad, " rows from the test set due to unseen categories.")
    test_data <- test_data[complete.cases(test_data), ]
  }
  
  # Save the features selected by Boruta (everything except the target)
  best_features_per_fold[[i]] <- setdiff(names(train_data), TARGET)
  
  # Create mlr3 Tasks
  task_train <- as_task_classif(train_data, target = TARGET, positive = POS, id = paste0("train_augmented_TabSYN_", i))
  task_test  <- as_task_classif(test_data,  target = TARGET, positive = POS, id = paste0("test_original_", i))
  
  # Enable stratified sampling for inner CV based on the target variable
  task_train$set_col_roles(TARGET, roles = c("target", "stratum"))
  
  # Setup Inner 3-Fold CV & Random Search
  inner_cv <- rsmp("cv", folds = 3)
  
  # bagging_freq = 1 so that bagging_fraction takes effect
  lgb_learner <- lrn("classif.lightgbm", predict_type = "prob", bagging_freq = 1)
  
  at <- AutoTuner$new(
    learner      = lgb_learner,
    resampling   = inner_cv,
    measure      = tuning_measure,
    search_space = lgb_space,
    terminator   = trm("evals", n_evals = 50),
    tuner        = tnr("random_search")
  )
  
  # Train the AutoTuner (performs tuning, then fits best config on all train data)
  set.seed(SEED + i)
  at$train(task_train)
  tuning_results[[i]] <- at$tuning_result
  
  # Save the trained model object as .rds
  saveRDS(at, file.path(OUT_DIR, paste0(model_name, ".rds")))
  
  # Export the 50 Inner CV Combinations (Tuning Archive)
  raw_archive <- as.data.frame(at$archive$data)
  
  # Keep only the relevant parameters and the performance metric
  clean_archive <- raw_archive[, c("num_iterations", "learning_rate",
                                   "max_depth", "feature_fraction",
                                   "bagging_fraction", "lambda_l1",
                                   "lambda_l2", "classif.mcc")]
  
  # Sort from best to worst MCC and round values for readability
  clean_archive <- clean_archive[order(-clean_archive$classif.mcc), ]
  clean_archive$classif.mcc <- round(clean_archive$classif.mcc, 4)
  
  write.csv(clean_archive, 
            file.path(OUT_DIR, paste0("Inner_CV_Combinations_Augmented_Fold_TabSYN_", i, ".csv")), 
            row.names = FALSE)
  
  # Predict on the Test Set & Score
  pred <- at$predict(task_test)
  scores <- pred$score(measures)
  
  # Extract best hyperparameters and metrics
  params <- at$tuning_result$x_domain[[1]]
  hp_rows[[i]] <- data.frame(Model = model_name, Fold = i, t(sapply(params, as.character)), row.names = NULL)
  metric_rows[[i]] <- data.frame(Model = model_name, Fold = i, t(scores), check.names = FALSE)
  
  # Export the actual vs predicted labels for the test set
  pred_table <- data.frame(
    Fold = i,
    Actual = pred$truth,
    Predicted = pred$response,
    Prob_Toxic = pred$prob[, POS]
  )
  write.csv(pred_table, file.path(OUT_DIR, paste0("LightGBM_Predictions_Augmented_Fold_TabSYN_", i, ".csv")), row.names = FALSE)
}

# Combine lists into data frames and save overall results
hp_table <- bind_rows(hp_rows)
metrics_table <- bind_rows(metric_rows)

write.csv(hp_table, file.path(OUT_DIR, "LightGBM_models_Augmented_hyperparameters_TabSYN.csv"), row.names = FALSE)
write.csv(metrics_table, file.path(OUT_DIR, "LightGBM_test_metrics_Augmented_per_fold_TabSYN.csv"), row.names = FALSE)

cat("\n--- Test Set Metrics per Fold ---\n")
print(metrics_table)
