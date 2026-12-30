# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/Performance"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(purrr)
library(stringr)
library(tidyr)

root <- "Results/Hyperparameter_tuning"   # outputs of the Hyperparameter_tuning scripts

# 1. All prediction files, from every subfolder
# Note: if the SMOTE files use a different name pattern, change "_Predictions_"
files <- list.files(root, pattern = "_Predictions_.*\\.csv$",
                    recursive = TRUE, full.names = TRUE)
length(files)

# 2. Function: confusion matrix -> Sensitivity / Specificity
score_file <- function(f) {
  d  <- read.csv(f, stringsAsFactors = FALSE)
  nm <- basename(f)
  
  TP <- sum(d$Actual == "Toxic"    & d$Predicted == "Toxic")
  FN <- sum(d$Actual == "Toxic"    & d$Predicted == "nonToxic")
  TN <- sum(d$Actual == "nonToxic" & d$Predicted == "nonToxic")
  FP <- sum(d$Actual == "nonToxic" & d$Predicted == "Toxic")
  
  # Note: Data is determined first by the folder (SMOTE) and then by the file name
  data_type <- if (str_detect(f, regex("smote", ignore_case = TRUE))) "SMOTE" else
    str_extract(nm, "Original|Synthetic|Augmented")
  
  data.frame(
    Algorithm = str_extract(nm, "^[^_]+"),
    Data      = data_type,
    Generator = if (data_type %in% c("Synthetic", "Augmented"))
      str_match(nm, "Fold_([A-Za-z_]+?)_?\\d+\\.csv$")[, 2] else NA_character_,
    Fold      = as.integer(str_match(nm, "(\\d+)\\.csv$")[, 2]),
    TP, FN, TN, FP,
    Sensitivity = TP / (TP + FN),
    Specificity = TN / (TN + FP),
    File = f
  )
}

per_fold <- map_dfr(files, score_file) %>%
  mutate(Generator = recode(tolower(Generator),
                            "ctgan" = "CTGAN", "gaussiancopula" = "Gaussian Copula",
                            "gaussian_copula" = "Gaussian Copula", "tabpfn" = "TabPFN",
                            "tabsyn" = "TabSYN", "tvae" = "TVAE"))

# 3. Sanity checks
# Note: every combination must have exactly 5 folds. An n != 5 means duplicate or missing files
per_fold %>% count(Algorithm, Data, Generator) %>% filter(n != 5)
table(per_fold$Algorithm, per_fold$Data)
sum(is.na(per_fold$Data))   # must be 0, otherwise a file name was not recognised

# 4. Summary: mean +/- SD across the 5 outer folds
summary_tbl <- per_fold %>%
  group_by(Algorithm, Data, Generator) %>%
  summarise(across(c(Sensitivity, Specificity),
                   list(mean = mean, sd = sd)), .groups = "drop") %>%
  arrange(Algorithm, Data, Generator)

# 5. Comparison tables: Original / Augmented / SMOTE
# Note: for Augmented this is the average over the 4 generators
make_tbl <- function(col) {
  summary_tbl %>%
    group_by(Algorithm, Data) %>%
    summarise(val = mean(.data[[col]]), .groups = "drop") %>%
    pivot_wider(names_from = Data, values_from = val) %>%
    select(Algorithm, any_of(c("Original", "SMOTE", "Synthetic", "Augmented"))) %>%
    mutate(across(where(is.numeric), ~ round(.x, 2)))
}
sens_tbl <- make_tbl("Sensitivity_mean")
spec_tbl <- make_tbl("Specificity_mean")
print(sens_tbl); print(spec_tbl)

# 6. Saving
write.csv(per_fold %>% select(-File), file.path(OUT_DIR, "Sens_Spec_per_fold_ALL.csv"), row.names = FALSE)
write.csv(summary_tbl, file.path(OUT_DIR, "Sens_Spec_summary_ALL.csv"), row.names = FALSE)
write.csv(sens_tbl,    file.path(OUT_DIR, "Sensitivity_table_ALL.csv"), row.names = FALSE)
write.csv(spec_tbl,    file.path(OUT_DIR, "Specificity_table_ALL.csv"), row.names = FALSE)
