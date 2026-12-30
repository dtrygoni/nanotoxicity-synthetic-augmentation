# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/Figures"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =====================================================================
#  Figure 2 — Balanced accuracy boxplots (black & white)
# =====================================================================
library(dplyr)
library(ggplot2)

d <- read.csv("Results/Performance/Sens_Spec_per_fold_ALL.csv", stringsAsFactors = FALSE)

# ---------------------------------------------------------------
# 1. Filtering down to the six scenarios of the paper
#    Original, SMOTE and the four Augmented scenarios are kept, giving 30 combinations x 5 folds = 150.
# ---------------------------------------------------------------
gens <- c("CTGAN", "TVAE", "TabPFN", "TabSYN")

d <- d %>%
  filter(Data %in% c("Original", "SMOTE") |
           (Data == "Augmented" & Generator %in% gens))

# ---------------------------------------------------------------
# 2. Collapsing into a single strategy variable
#    Original and SMOTE have no generator, so the value of Data is the
#    strategy itself. For the Augmented scenarios the strategy
#    coincides with the generator.
# ---------------------------------------------------------------
d <- d %>%
  mutate(strategy = ifelse(Data == "Augmented", Generator, Data),
         BACC     = (Sensitivity + Specificity) / 2)

stopifnot(nrow(d) == 150)   # safety check: 30 combinations x 5 folds

# ---------------------------------------------------------------
# 3. Display order
#    Set explicitly, because ggplot would otherwise sort alphabetically
#    and the order would not match the text and the tables.
# ---------------------------------------------------------------
d$Algorithm <- factor(d$Algorithm,
                      levels = c("LightGBM", "RF", "SVM", "ElasticNet", "kNN"),
                      labels = c("LightGBM", "RF", "SVM", "Elastic Net", "k-NN"))

d$strategy  <- factor(d$strategy,
                      levels = c("Original", "SMOTE", "CTGAN",
                                 "TVAE", "TabPFN", "TabSYN"))

stopifnot(!any(is.na(d$Algorithm)), !any(is.na(d$strategy)))

# ---------------------------------------------------------------
# 4. The plot
#    - white boxes with black outlines: no legend needed
#    - geom_point without jitter: the five folds in a straight line
#    - outlier.shape = NA: otherwise the outliers are drawn twice
# ---------------------------------------------------------------
p <- ggplot(d, aes(x = strategy, y = BACC)) +
  geom_boxplot(fill = "white", colour = "black",
               width = 0.6, linewidth = 0.4, outlier.shape = NA) +
  geom_point(shape = 1, size = 1.4, colour = "grey30") +
  facet_wrap(~ Algorithm, nrow = 1) +
  labs(x = NULL, y = "Balanced accuracy") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10, colour = "black"),
    axis.text.y      = element_text(size = 10, colour = "black"),
    axis.title.y     = element_text(size = 12),
    strip.text       = element_text(size = 11, face = "bold"),
    strip.background = element_rect(fill = "grey90", colour = "black"),
    panel.grid.minor = element_blank(),
    legend.position  = "none"
  )

print(p)

ggsave(file.path(OUT_DIR, "Figure2_BACC_boxplots.png"), p,
       width = 11, height = 4.2, dpi = 300, bg = "white")




# =====================================================================
#  Figure 4 — ROC curve, external validation (LightGBM + TabSYN)
# =====================================================================
library(pROC)
library(ggplot2)

POS <- "Toxic"; NEG <- "nonToxic"

# ---------------------------------------------------------------
# 1. Loading the predictions
#    The file produced by the external validation script is read, so that
#    the curve comes from exactly the same predictions as the confusion
#    matrix of Figure 3 and the model is not run again.
# ---------------------------------------------------------------
ext <- read.csv("Results/External_validation/External_Predictions_LightGBM_TabSYN.csv",
                stringsAsFactors = FALSE)
stopifnot(nrow(ext) == 144)

actual <- factor(ext$Actual, levels = c(NEG, POS))

# ---------------------------------------------------------------
# 2. Computing the curve
#    direction = "<" states that a higher Prob_Toxic means a stronger
#    tendency towards the positive class. If omitted, pROC guesses it
#    and may invert the curve on borderline data.
# ---------------------------------------------------------------
roc_obj <- roc(actual, ext$Prob_Toxic,
               levels = c(NEG, POS), direction = "<")

auc_val <- as.numeric(auc(roc_obj))
cat(sprintf("AUC-ROC: %.3f\n", auc_val))

# Bootstrap confidence interval. With only 14 positive samples the
# estimate is uncertain, so the CI is useful information.
set.seed(42)
ci_val <- ci.auc(roc_obj, method = "bootstrap", boot.n = 2000)
cat(sprintf("95%% CI: %.3f - %.3f\n", ci_val[1], ci_val[3]))

# ---------------------------------------------------------------
# 3. The operating point at threshold 0.5
#    This is the point the confusion matrix corresponds to, so it is
#    marked on the curve to link the two figures.
# ---------------------------------------------------------------
op <- coords(roc_obj, x = 0.5, input = "threshold",
             ret = c("specificity", "sensitivity"))
print(op)

# ---------------------------------------------------------------
# 4. The plot
#    Black and white, like Figure 2. The x axis of ggroc is specificity
#    in reverse direction, which is why the chance line is defined as
#    slope = 1, intercept = 1 and not as the usual diagonal.
# ---------------------------------------------------------------
p <- ggroc(roc_obj, colour = "black", linewidth = 0.7, legacy.axes = FALSE) +
  geom_abline(slope = 1, intercept = 1,
              linetype = "dashed", colour = "grey50") +
  geom_point(data = op, aes(x = specificity, y = sensitivity),
             shape = 21, size = 3, fill = "white", colour = "black",
             inherit.aes = FALSE) +
  annotate("text", x = 0.55, y = 0.12,
           label = sprintf("AUC = %.3f (95%% CI %.3f-%.3f)",
                           auc_val, ci_val[1], ci_val[3]),
           size = 4, hjust = 0.5) +
  labs(x = "Specificity", y = "Sensitivity") +
  theme_bw(base_size = 12) +
  theme(
    axis.text        = element_text(size = 10, colour = "black"),
    panel.grid.minor = element_blank()
  )

print(p)

ggsave(file.path(OUT_DIR, "Figure4_ROC_external.png"), p,
       width = 5, height = 5, dpi = 300, bg = "white")
