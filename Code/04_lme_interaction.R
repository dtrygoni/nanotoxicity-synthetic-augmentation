# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")

library(lme4)
library(lmerTest)
library(emmeans)
library(dplyr)
library(tidyr)
library(ScottKnottESD)

set.seed(123)
OUT <- "Results/Performance"

## ---------------------------------------------------------------
## 1. Data
## ---------------------------------------------------------------
d_raw <- read.csv("Results/Performance/Sens_Spec_per_fold_ALL.csv", stringsAsFactors = FALSE)
keep_gen <- c("CTGAN", "TVAE", "TabPFN", "TabSYN")

d <- d_raw %>%
  filter(Data %in% c("Original", "SMOTE") |
           (Data == "Augmented" & Generator %in% keep_gen)) %>%
  mutate(
    scenario = ifelse(Data %in% c("Original", "SMOTE"),
                      Data, paste0("Augmented_", Generator)),
    BACC = (Sensitivity + Specificity) / 2,
    algorithm = factor(Algorithm),
    scenario = factor(scenario,
                      levels = c("Original", "SMOTE",
                                 paste0("Augmented_", keep_gen))),
    fold = factor(Fold),
    combo = paste(Algorithm, scenario, sep = "/")
  )

stopifnot(nrow(d) == 150)              # 5 algorithms x 6 scenarios x 5 folds
print(table(d$algorithm, d$scenario))

## ---------------------------------------------------------------
## 2. LME and likelihood ratio test
## ---------------------------------------------------------------
## REML = FALSE: an LRT on fixed effects requires maximum likelihood.
## (1 | fold): the 30 measurements of each fold come from the same
## slice of data, so they are not independent.

metrics <- c("BACC", "Sensitivity", "Specificity")

fit_pair <- function(metric) list(
  main = lmer(as.formula(paste(metric, "~ algorithm + scenario + (1|fold)")),
              data = d, REML = FALSE),
  full = lmer(as.formula(paste(metric, "~ algorithm * scenario + (1|fold)")),
              data = d, REML = FALSE))

models <- setNames(lapply(metrics, fit_pair), metrics)

lrt_tab <- do.call(rbind, lapply(metrics, function(m) {
  a <- anova(models[[m]]$main, models[[m]]$full)
  data.frame(Metric = m, Chi2 = round(a$Chisq[2], 2), df = a$Df[2],
             p = signif(a$`Pr(>Chisq)`[2], 4),
             Significant = a$`Pr(>Chisq)`[2] < 0.05)
}))
print(lrt_tab)
write.csv(lrt_tab, file.path(OUT, "LME_interaction_results.csv"), row.names = FALSE)

cat("\n--- Έτοιμο για το manuscript ---\n")
for (i in seq_len(nrow(lrt_tab))) with(lrt_tab[i, ],
                                       cat(sprintf("%s: chi2(%d) = %.2f, p = %s\n", Metric, df, Chi2,
                                                   format(p, scientific = FALSE))))
