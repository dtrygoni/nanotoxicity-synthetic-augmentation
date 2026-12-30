# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/External_validation"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =====================================================================
#  Analysis of the misclassified Toxic cases in the external set
# =====================================================================
library(dplyr)
library(readxl)

POS <- "Toxic"; NEG <- "nonToxic"

# ---------------------------------------------------------------
# 1. Loading and joining
#    The prediction file carries no row identifier, so the join relies on
#    it preserving the row order of the external file. This is checked
#    explicitly: if the actual labels do not match row by row, the join
#    is invalid and everything below it would be wrong.
#
# ---------------------------------------------------------------
ext  <- as.data.frame(read_excel("Data/Raw/Για τελικό έλεγχο (νέο dataset από τον choi et al).xlsx"))
ours <- read.csv("Results/External_validation/External_Predictions_LightGBM_TabSYN.csv", stringsAsFactors = FALSE)

stopifnot(nrow(ext) == nrow(ours))
stopifnot(all(as.character(ext$toxicity) == as.character(ours$Actual)))

ext$Predicted  <- ours$Predicted
ext$Prob_Toxic <- ours$Prob_Toxic

# Classify every row as TP / FN / TN / FP
ext$outcome <- with(ext, ifelse(
  toxicity == POS & Predicted == POS, "TP",
  ifelse(toxicity == POS & Predicted == NEG, "FN",
         ifelse(toxicity == NEG & Predicted == NEG, "TN", "FP"))))

print(table(ext$outcome))   # expected: TP 10, FN 4, TN 124, FP 6

# ---------------------------------------------------------------
# 2. The four missed cases, one by one
#    With so few cases, inspecting the rows themselves is more
#    informative than any aggregate measure. Prob_Toxic shows whether
#    the failure was marginal or clear-cut.
# ---------------------------------------------------------------
cols <- c("material", "assay", "cell_line", "cell_species", "cell_origin",
          "core_size", "hydro_size", "surf_charge", "surf_area",
          "time", "dose", "viability", "Prob_Toxic")

cat("\n--- FALSE NEGATIVES ---\n")
print(ext[ext$outcome == "FN", cols], row.names = FALSE)

cat("\n--- TRUE POSITIVES ---\n")
print(ext[ext$outcome == "TP", cols], row.names = FALSE)

# ---------------------------------------------------------------
# 3. Categorical variables: FN versus TP
#    If the missed cases concentrate in one assay or one material, it
#    shows here. Of particular interest is CCK-8, which is absent from
#    the training data and became NA.
# ---------------------------------------------------------------
for (v in c("material", "assay", "cell_line", "cell_species", "cell_origin")) {
  cat("\n---", v, "---\n")
  print(table(ext[[v]], ext$outcome)[, c("FN", "TP"), drop = FALSE])
}

# ---------------------------------------------------------------
# 4. Numerical variables: FN versus TP
#    Medians, because with 4 and 10 observations the mean is vulnerable
#    to a single extreme value.
# ---------------------------------------------------------------
ext %>%
  filter(outcome %in% c("FN", "TP")) %>%
  group_by(outcome) %>%
  summarise(across(c(core_size, hydro_size, surf_charge, surf_area,
                     time, dose, viability),
                   ~ median(.x, na.rm = TRUE)), n = n()) %>%
  print(width = Inf)

# ---------------------------------------------------------------
# 5. Comparison with the Toxic cases of the training set
#    The question is whether the missed samples resemble the toxic ones
#    the model saw during training. If they fall outside their range,
#    the failure is one of coverage rather than of the model.
# ---------------------------------------------------------------
train574 <- as.data.frame(read_excel("Data/Raw/41598_2018_24483_MOESM2_ESM.xlsx"))
tox_train <- train574[train574$toxicity == POS, ]

cat("\n--- Toxic στο training (n =", nrow(tox_train), ") ---\n")
print(sapply(tox_train[c("core_size", "surf_area", "surf_charge", "time", "dose")],
             function(x) quantile(as.numeric(x), c(0, .5, 1), na.rm = TRUE)))

cat("\nΥλικά των Toxic στο training:\n");  print(table(tox_train$material))
cat("\nAssays των Toxic στο training:\n"); print(table(tox_train$assay))




# ---------------------------------------------------------------
# Supplementary table: the 14 externally toxic observations
# Sorted by dose, so that the threshold between FN and TP is visible
# at a glance and the reader does not have to look for it.
#
# ---------------------------------------------------------------
tox_ext <- ext %>%
  filter(toxicity == POS) %>%
  arrange(dose) %>%
  transmute(Material    = material,
            Assay       = assay,
            `Cell line` = cell_line,
            `Dose (μg/mL)` = dose,
            `Viability (%)` = round(viability, 1),
            `P(Toxic)`  = round(Prob_Toxic, 3),
            Outcome     = outcome)

print(tox_ext, row.names = FALSE)
write.csv(tox_ext, file.path(OUT_DIR, "TableSx_external_toxic_cases.csv"), row.names = FALSE)
