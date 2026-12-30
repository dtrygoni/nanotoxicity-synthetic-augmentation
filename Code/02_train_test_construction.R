# =============================================================================
#  Train/test construction and wrapper-based feature selection
#
#  Project : Machine learning prediction of nanomaterial cytotoxicity
#  Dataset : Choi et al. (2018), Scientific Reports
#            574 samples, 18 columns, seven metal oxide nanomaterials
#            (source file: 41598_2018_24483_MOESM2_ESM.xlsx)
#  Script  : 02_train_test_construction.R
#
#  SCOPE
#  ---------------------------------------------------------------------------
#  Builds the stratified 5-fold partition used throughout the study and applies
#  the Boruta wrapper algorithm to select informative predictors. Each numbered
#  section below maps to a specific item:
#
#    Section 2 -> data import, type coercion and dose transformation
#    Section 3 -> stratified 5-fold partition of the dataset
#    Section 4 -> Train_set_1..5.csv and Test_set_1..5.csv (per-fold selection)
#    Section 5 -> Table 3 (predictors confirmed by Boruta in each outer fold)
#
#  Feature selection is executed INSIDE each training fold only; the matching
#  test fold is never seen by the selection procedure, which prevents
#  information leakage into the performance estimates.
#
# =============================================================================


# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")

# 1. Setup --------------------------------------------------------------------
# A single seed is set at the top of the script. Both the fold assignment and
# the random forests grown inside Boruta draw from this stream, so the results
# are reproducible only when the script is executed from top to bottom in a
# fresh R session.
set.seed(123)

library(readxl)   # reading the .xlsx source file
library(caret)    # createFolds() for the stratified partition
library(Boruta)   # wrapper feature selection

# Paths are declared once here; nothing below contains a hard-coded path.
data_file <- "Data/Raw/41598_2018_24483_MOESM2_ESM.xlsx"
train_dir <- "Data/Train/Original"
test_dir  <- "Data/Test"
out_dir   <- "Results/Feature_selection"

for (d in c(train_dir, test_dir, out_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# The SMOTE and augmented sets in Data/Train were built from the existing splits.
# Existing Train_set_i / Test_set_i files are therefore kept unless this is TRUE.
overwrite_sets <- FALSE
if (!overwrite_sets && any(file.exists(
      file.path(train_dir, paste0("Train_set_", 1:5, ".csv")),
      file.path(test_dir,  paste0("Test_set_",  1:5, ".csv")))))
  message("Existing train/test sets are kept; set overwrite_sets <- TRUE to replace them.")


# 2. Data import and preparation ----------------------------------------------
data <- as.data.frame(read_excel(path = data_file))

# The numerical columns are read as text because the source file uses the comma
# as a decimal separator. They are converted explicitly: the comma is replaced
# by a point before coercion to numeric.
num_cols <- c("core_size", "hydro_size", "surf_charge", "surf_area",
              "Hsf", "Ec", "Ev", "MeO", "time", "dose", "viability")
data[num_cols] <- lapply(data[num_cols], function(x)
  as.numeric(gsub(",", ".", as.character(x))))

# Classification target.
data$toxicity <- as.factor(data$toxicity)

# Dose spans several orders of magnitude and is therefore log-transformed.
# NOTE: log() in R is the NATURAL logarithm, so the predictor is
# ln(dose + 0.001). The constant 0.001 is added so that zero doses do not
# yield log(0) = -Inf.
data$log.dose <- log(data$dose + 0.001)

# The raw dose is dropped in favour of its log-transform. Viability is dropped
# because it is the continuous endpoint from which the toxicity label was
# derived, and retaining it would leak the outcome into the classification
# task.
data <- data[!colnames(data) %in% c("viability", "dose")]

# Categorical predictors.
cat_cols <- c("cell_type", "material", "cell_line",
              "cell_origin", "cell_species", "assay")
data[cat_cols] <- lapply(data[cat_cols], as.factor)


# 3. Stratified 5-fold partition ----------------------------------------------
# createFolds() preserves the class distribution of the target within every
# fold, which matters here because the toxicity outcome is imbalanced
# (approximately 15 per cent Toxic).
inds <- caret::createFolds(data$toxicity, k = 5, list = TRUE)


# 4. Per-fold feature selection and export ------------------------------------
for (i in 1:5) {
  
  fold    <- paste0("Fold", i)
  inds_i  <- inds[[fold]]
  test_i  <- data[inds_i, ]    # held-out fold
  train_i <- data[-inds_i, ]   # remaining four folds
  
  # Boruta compares the importance of each real predictor with that of permuted
  # copies of itself (shadow features) and retains only predictors that are
  # significantly more important than the best shadow feature. mcAdj = TRUE
  # applies a Bonferroni correction for the repeated comparisons performed at
  # every iteration of the algorithm.
  feats <- Boruta(toxicity ~ ., data = train_i, pValue = 0.0001, mcAdj = TRUE)
  feats_selected <- names(feats$finalDecision[feats$finalDecision == "Confirmed"])
  
  keep    <- c(feats_selected, "toxicity")
  train_i <- train_i[, keep]
  test_i  <- test_i[, keep]
  
  # Factor levels in the test fold are re-aligned to those of the training
  # fold, so that the downstream learners receive a consistent encoding. A
  # category occurring only in the test fold becomes NA, which is the intended
  # behaviour: the model has no basis on which to predict for a level it has
  # never observed during training.
  for (col in setdiff(keep, "toxicity")) {
    if (is.factor(train_i[[col]]))
      test_i[[col]] <- factor(test_i[[col]], levels = levels(train_i[[col]]))
  }
  
  test_file  <- file.path(test_dir,  paste0("Test_set_",  i, ".csv"))
  train_file <- file.path(train_dir, paste0("Train_set_", i, ".csv"))
  if (overwrite_sets || !file.exists(test_file))
    write.csv(test_i,  file = test_file,  quote = FALSE, row.names = FALSE)
  if (overwrite_sets || !file.exists(train_file))
    write.csv(train_i, file = train_file, quote = FALSE, row.names = FALSE)
}


# 5. Table 3: predictors confirmed by Boruta in each outer fold ---------------
# Documents which of the candidate predictors survived selection in each fold,
# and therefore the stability of the feature selection step.

# The complete set of 16 predictors submitted to Boruta.
all_feats <- c("material", "core_size", "hydro_size", "surf_charge", "surf_area",
               "Hsf", "Ec", "Ev", "MeO", "assay", "cell_line", "cell_species",
               "cell_origin", "cell_type", "time", "log.dose")

# Only the first row of each training file is read: the column names are the
# information required here, not the data themselves.
selected <- lapply(1:5, function(i) {
  d <- read.csv(file.path(train_dir, paste0("Train_set_", i, ".csv")), nrows = 1)
  setdiff(names(d), "toxicity")   # drop the target column
})

# A tick marks a predictor retained in that fold, a cross one that was dropped.
tick_tbl <- data.frame(Predictor = all_feats)
for (i in 1:5) {
  tick_tbl[[paste0("Fold ", i)]] <- ifelse(all_feats %in% selected[[i]],
                                           "\u2713", "\u2717")
}

# Number of folds, out of five, in which each predictor was confirmed. The fold
# columns are addressed by name rather than by position, so the code stays
# correct if further columns are appended.
fold_cols <- paste0("Fold ", 1:5)
tick_tbl$Folds_confirmed <- rowSums(tick_tbl[, fold_cols] == "\u2713")

# UTF-8 encoding is required for the tick and cross glyphs to survive export.
write.csv(tick_tbl, file.path(out_dir, "Boruta_tick_table.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
print(tick_tbl)


# =============================================================================
#  Session information, recorded for reproducibility.
# =============================================================================
sessionInfo()