# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/SHAP"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
#  TreeSHAP interpretation of the final LightGBM / TabSyn model
#
#  Identical in logic to the original script; the additions are publication
#  labels for the axes and fixed output sizes at 300 dpi.
#
#  Output  Figure4_SHAP_bar.png
#          Figure5_SHAP_beeswarm.png
#          FigureS7_SHAP_category_<feature>.png   (five supplementary panels)
#          Global_SHAP_TreeSHAP_external.csv
#          SHAP_by_category_external.csv
# =============================================================================

library(dplyr); library(readxl); library(ggplot2)
library(mlr3); library(mlr3learners); library(mlr3extralearners); library(mlr3tuning)
library(lightgbm); library(shapviz); library(jsonlite)

POS <- "Toxic"; NEG <- "nonToxic"; TARGET <- "toxicity"


# ---- 1. Data: same preparation as the external validation -------------------
train <- read.csv("Data/Whole/Augmented_TabSYN_set.csv", stringsAsFactors = TRUE)
feats <- setdiff(names(train), TARGET)

ext <- as.data.frame(read_excel("Data/Raw/Για τελικό έλεγχο (νέο dataset από τον choi et al).xlsx", sheet = 1))
ext$material  <- sub("^(ZnO|TiO2|SiO2|Fe3O4).*", "\\1", ext$material)
ext$cell_line <- gsub("-", "_", ext$cell_line)
ext$log.dose  <- log(ext$dose + 0.001)
ext <- ext[, c(feats, TARGET)]
for (col in feats[sapply(train[feats], is.factor)])
  ext[[col]] <- factor(ext[[col]], levels = levels(train[[col]]))
ext_X <- ext[, feats, drop = FALSE]


# ---- 2. Model: the lgb.Booster inside the AutoTuner -------------------------
at      <- readRDS("Results/External_validation/LightGBM_TabSYN_final_model.rds")
booster <- at$model$learner$model

# LightGBM expects the features in the order it was trained on (alphabetical).
model_feats <- jsonlite::fromJSON(booster$dump_model())$feature_names
ext_X2 <- ext_X[, model_feats, drop = FALSE]


# ---- 3. Reference probabilities, for the validity check ---------------------
p_ref <- at$predict_newdata(ext_X)$prob[, POS]


# ---- 4. Factors to integer codes --------------------------------------------
to_mat <- function(df, offset) {
  m <- sapply(df, function(x) if (is.factor(x)) as.integer(x) - offset else as.numeric(x))
  as.matrix(m)
}
get_contrib <- function(offset) predict(booster, to_mat(ext_X2, offset), type = "contrib")


# ---- 5. Validity check -------------------------------------------------------
# sigmoid(sum of contributions) must reproduce the learner's own probability.
best <- list(err = Inf)
for (off in c(1, 0)) {
  contrib <- get_contrib(off)
  err <- max(abs(plogis(rowSums(contrib)) - p_ref), na.rm = TRUE)
  cat("offset =", off, "| maximum deviation from the learner:", signif(err, 3), "\n")
  if (err < best$err) best <- list(err = err, off = off, contrib = contrib)
}
if (best$err > 1e-4) stop("Contributions do not reconstruct the learner's predictions.")


# ---- 6. SHAP values (log-odds) ----------------------------------------------
p           <- length(model_feats)
shap_values <- best$contrib[, 1:p, drop = FALSE]
colnames(shap_values) <- model_feats
baseline    <- best$contrib[1, p + 1]


# =============================================================================
#  Publication labels
# =============================================================================
# The raw column names stay in place for the CSV outputs and the category
# analysis below, which index by those names. Only the copies handed to
# shapviz are renamed, so bar plot and beeswarm agree with each other while
# nothing downstream breaks.
pretty <- c(
  log.dose     = "Log(Dose)",
  cell_origin  = "Cell origin",
  cell_species = "Cell species",
  cell_line    = "Cell line",
  cell_type    = "Cell type",
  surf_area    = "Surface area",
  surf_charge  = "Surface charge",
  core_size    = "Core size",
  hydro_size   = "Hydrodynamic size",
  assay        = "Assay",
  time         = "Time",
  material     = "Material"
)
# Hsf, Ec, Ev and MeO are kept as they are: they are established descriptor
# abbreviations and are defined in Table S3.

relabel <- function(x) {
  i <- match(x, names(pretty))
  ifelse(is.na(i), x, pretty[i])
}

S_pretty <- shap_values
X_pretty <- ext_X2
colnames(S_pretty) <- colnames(X_pretty) <- relabel(model_feats)

sv <- shapviz(S_pretty, X = X_pretty, baseline = baseline)


# =============================================================================
#  Figure 4 - global feature importance
# =============================================================================
p4 <- sv_importance(sv, kind = "bar", fill = "#2a7f62") +
  labs(x = "Mean |SHAP value| (log-odds)", y = NULL) +
  theme_bw(base_size = 15) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank())

ggsave(file.path(OUT_DIR, "Figure4_SHAP_bar.png"), p4, width = 16, height = 12, units = "cm", dpi = 300)


# =============================================================================
#  Figure 5 - beeswarm
# =============================================================================
p5 <- sv_importance(sv, kind = "beeswarm") +
  labs(x = "SHAP value (log-odds)", y = NULL) +
  theme_bw(base_size = 15) +
  theme(panel.grid.minor   = element_blank(),
        panel.grid.major.y = element_blank())

ggsave(file.path(OUT_DIR, "Figure5_SHAP_beeswarm.png"), p5, width = 18, height = 13, units = "cm", dpi = 300)


# =============================================================================
#  Supplementary - SHAP by category, for the categorical predictors
# =============================================================================
# For a categorical predictor the beeswarm colour encodes the factor level
# index, which carries no order, so the direction of the effect cannot be read
# from Figure 5. These panels show it explicitly, one level at a time.
cat_feats <- c("cell_origin", "assay", "cell_species", "cell_line", "material")

shap_long <- bind_rows(lapply(cat_feats, function(f) {
  data.frame(Feature  = f,
             Category = as.character(ext_X2[[f]]),
             SHAP     = shap_values[, f])
})) |>
  # Levels absent from the training data (the CCK-8 assay) were kept as missing
  # rather than discarded, so they need a category of their own to stay visible.
  mutate(Category = ifelse(is.na(Category), "NA (unseen level)", Category))

cat_table <- shap_long |>
  group_by(Feature, Category) |>
  summarise(n = n(), Mean_SHAP = round(mean(SHAP), 3), SD_SHAP = round(sd(SHAP), 3),
            .groups = "drop") |>
  arrange(Feature, desc(Mean_SHAP))
print(cat_table, n = Inf)
write.csv(cat_table, file.path(OUT_DIR, "SHAP_by_category_external.csv"), row.names = FALSE)

plot_cat <- function(f) {
  d <- filter(shap_long, Feature == f)
  ggplot(d, aes(x = reorder(Category, SHAP, FUN = median), y = SHAP)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_boxplot(fill = "#e8a33d", alpha = 0.75, outlier.size = 0.8, linewidth = 0.35) +
    coord_flip() +
    labs(x = NULL, y = "SHAP value (log-odds)", title = relabel(f)) +
    theme_bw(base_size = 15) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = 11))
}

for (f in cat_feats) {
  ggsave(file.path(OUT_DIR, paste0("FigureS7_SHAP_category_", f, ".png")), plot_cat(f),
         width = 15, height = 10, units = "cm", dpi = 300)
}


# =============================================================================
#  Global importance table
# =============================================================================
global_shap <- data.frame(
  Feature     = model_feats,
  Label       = relabel(model_feats),       # name as printed in the manuscript
  MeanAbsSHAP = colMeans(abs(shap_values))
) |>
  arrange(desc(MeanAbsSHAP)) |>
  mutate(Relative_pct = round(100 * MeanAbsSHAP / sum(MeanAbsSHAP), 1))

print(global_shap)
write.csv(global_shap, file.path(OUT_DIR, "Global_SHAP_TreeSHAP_external.csv"), row.names = FALSE)

cat(sprintf("\nTop five predictors account for %.1f%% of the attributed importance.\n",
            sum(head(global_shap$Relative_pct, 5))))




# Dependence plot: how the contribution of core size varies with its own
# value. shapviz colours automatically by the predictor it interacts with
# most strongly - here surface area is expected, which is also the
# collinearity argument.
p_dep <- sv_dependence(sv, v = "Core size") +
  labs(x = "Core size (nm)", y = "SHAP value (log-odds)") +
  theme_bw(base_size = 15) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(OUT_DIR, "FigureS12_SHAP_dependence_core_size.png"), p_dep,
       width = 15, height = 11, units = "cm", dpi = 300)
