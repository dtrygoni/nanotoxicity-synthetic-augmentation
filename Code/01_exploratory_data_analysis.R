# =============================================================================
#  Exploratory Data Analysis (EDA)
#
#  Project : Machine learning prediction of nanomaterial cytotoxicity
#  Dataset : Choi et al. (2018), Scientific Reports
#            574 samples, 18 columns, seven metal oxide nanomaterials
#            (source file: 41598_2018_24483_MOESM2_ESM.xlsx)
#  Script  : 01_exploratory_data_analysis.R
#
#  SCOPE
#  ---------------------------------------------------------------------------
#  This script reproduces every descriptive result reported in the manuscript
#  and nothing else. Each numbered section below maps to a specific item:
#
#    Section 3  -> summary figures quoted in the Results text
#    Section 4  -> Supplementary table describing the dataset variables
#    Section 5  -> Supplementary Figure S1  (categorical frequencies)
#    Section 6  -> Supplementary Figure S2  (boxplots, outlier inspection)
#    Section 7  -> Supplementary Figure S3  (density plots)
#    Section 8  -> Table 1 (skewness) and Supplementary Table S1 (normality)
#    Section 9  -> Supplementary Figure S4  (Spearman correlation heatmap)
#    Section 10 -> Supplementary Table S2   (descriptive stats by toxicity)
#    Section 11 -> Supplementary Figure S5  (toxicity proportions by category)
#
# 
#  All statistics are computed before any plotting device is opened, so the
#  reported values are independent of figure rendering settings.
# =============================================================================


# Run with the working directory set to the project folder (the one that
# contains "Data"). Inputs are read from Data/, outputs are written to Results/.
if (!dir.exists("Data"))
  stop("Working directory must be the project folder that contains 'Data'.")
OUT_DIR <- "Results/EDA"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# 1. Libraries ----------------------------------------------------------------
library(readxl)      # reading the .xlsx source file
library(janitor)     # clean_names()
library(dplyr)       # data wrangling
library(tidyr)       # pivot_longer()
library(nortest)     # lillie.test() - Lilliefors test for normality
library(e1071)       # skewness()
library(arsenal)     # tableby() for the descriptive table stratified by class
library(ggplot2)     # plotting
library(ggpubr)      # theme_pubclean()
library(scales)      # percent axis labels, colour helpers
library(corrplot)    # correlation heatmap
library(gt)          # variable description table
library(flextable)   # export of tables to Word
library(officer)     # fp_border() for flextable borders


# 2. Figure settings ----------------------------------------------------------
# Journals typeset supplementary figures at roughly 17-18 cm width. Saving a
# 30 cm canvas and letting the typesetter shrink it to 17 cm scales every
# glyph by about 0.57, which is why default label sizes become hard to read in
# the final PDF. The figures below are therefore produced at their final print
# width, so that no downscaling occurs, and the type sizes are set explicitly.

FIG_WIDTH_CM <- 18    # final print width; figures are saved 1:1
FIG_DPI      <- 600   # raster resolution (journal minimum is 300 dpi)

# A single theme object is defined once and added to every ggplot, which keeps
# typography consistent across the whole supplementary figure set.
theme_paper <- theme_pubclean(base_size = 13) +
  theme(
    plot.title      = element_text(size = 15, face = "bold"),
    plot.subtitle   = element_text(size = 11),
    axis.title      = element_text(size = 12),
    axis.text       = element_text(size = 10),
    legend.text     = element_text(size = 11),
    legend.title    = element_text(size = 12),
    strip.background = element_rect(fill = "#f0f0f0", color = NA),
    strip.text      = element_text(face = "bold", size = 12)
  )


# 3. Data import and preparation ----------------------------------------------
df <- read_excel("Data/Raw/41598_2018_24483_MOESM2_ESM.xlsx") %>%
  clean_names(case = "upper_camel")

# Dose spans several orders of magnitude and is therefore log-transformed
# before being used as a predictor. NOTE: the transformation is the
# logarithm (log). The constant 0.001 is added so that zero doses do not
# yield log(0) = -Inf.
df <- df %>%
  mutate(LogDose = log(Dose + 0.001))

# Character columns are converted to factors, as required by tableby() and by
# the categorical plots below.
df <- df %>%
  mutate(across(where(is.character), as.factor))

# Toxicity is the classification target and is explicitly set as a factor.
df$Toxicity <- as.factor(df$Toxicity)

# Completeness check: the dataset is reported as complete in the manuscript.
cat("Total missing values:", sum(is.na(df)), "\n")
str(df)

# The ten original numerical features reported in Table 1. LogDose is excluded
# because it is a derived predictor, and Viability because it is the continuous
# endpoint of the regression branch rather than a classification predictor.
table1_features <- c("Dose", "CoreSize", "SurfArea", "Ev", "MeO",
                     "Ec", "HydroSize", "Time", "SurfCharge", "Hsf")


# 4. Summary statistics quoted in the Results text ----------------------------
# These values are computed rather than transcribed by hand, so that every
# number in the manuscript can be verified against the code.

cat("\n-- Dataset dimensions (samples x columns):", nrow(df), "x", ncol(df) - 1, "\n")

cat("\n-- Nanomaterial distribution (Supplementary Figure S1):\n")
print(df %>% count(Material, sort = TRUE))

cat("\n-- Toxicity class balance:\n")
print(df %>% count(Toxicity) %>% mutate(pct = round(100 * n / sum(n), 1)))

cat("\n-- Assay frequency:\n")
print(df %>% count(Assay, sort = TRUE))

cat("\n-- Dose range (ug/mL):\n")
print(summary(df$Dose))

# Composition of the Toxic class: the share of all Toxic samples contributed by
# each material and by each assay.
cat("\n-- Composition of the Toxic class, by material and assay:\n")
print(df %>% filter(Toxicity == "Toxic") %>%
        count(Material, sort = TRUE) %>%
        mutate(pct_of_toxic = round(100 * n / sum(n), 1)))
print(df %>% filter(Toxicity == "Toxic") %>%
        count(Assay, sort = TRUE) %>%
        mutate(pct_of_toxic = round(100 * n / sum(n), 1)))

# Within-material toxicity rate: the percentage of Toxic outcomes observed for
# each individual nanomaterial.
cat("\n-- Toxicity rate within each material:\n")
print(df %>%
        group_by(Material) %>%
        summarise(n = n(),
                  toxic_pct = round(100 * mean(Toxicity == "Toxic"), 1)) %>%
        arrange(desc(toxic_pct)))


# 5. Supplementary table: description of the dataset variables ----------------
# Units follow the original data source: exposure dose is expressed in ug/mL.
variables_df <- data.frame(
  Acronym = c(
    "Material", "CoreSize", "HydroSize", "SurfCharge", "SurfArea",
    "Hsf", "Ec", "Ev", "MeO", "Assay", "CellLine", "CellSpecies",
    "CellOrigin", "CellType", "Time", "Dose", "LogDose", "Viability", "Toxicity"
  ),
  Description = c(
    "Type of nanomaterial (e.g., ZnO, Al2O3)",
    "Core size of the nanoparticle (nm)",
    "Hydrodynamic size of the nanoparticle (nm)",
    "Surface charge (mV)",
    "Surface area of the nanoparticle (m2/g)",
    "Enthalpy of formation (eV)",
    "Conduction band energy (eV)",
    "Valence band energy (eV)",
    "Metal electronegativity (eV)",
    "Toxicity assay method (e.g., MTT)",
    "Cell line used in the experiment (e.g., Caco2)",
    "Species of the cell line (e.g., Human)",
    "Tissue origin of the cells (e.g., Colon, Blood)",
    "Cell type classification (Normal/Cancer)",
    "Exposure time (hours)",
    "Exposure dose (ug/mL)",
    "Log-transformed dose, log(Dose + 0.001)",
    "Cell viability percentage (%)",
    "Final toxicity classification (Toxic/nonToxic)"
  ),
  Type = c(
    "Qualitative", "Quantitative", "Quantitative", "Quantitative", "Quantitative",
    "Quantitative", "Quantitative", "Quantitative", "Quantitative", "Qualitative",
    "Qualitative", "Qualitative", "Qualitative", "Qualitative", "Quantitative",
    "Quantitative", "Quantitative", "Quantitative", "Qualitative"
  )
)

Description_table <- variables_df %>%
  gt() %>%
  tab_header(
    title    = md("**Description of Variables**"),
    subtitle = "Dataset Features"
  ) %>%
  cols_label(
    Acronym     = md("**Acronym**"),
    Description = md("**Description**"),
    Type        = md("**Type**")
  ) %>%
  cols_align(align = "left", columns = everything()) %>%
  opt_row_striping() %>%
  tab_options(
    row.striping.background_color = "#f4f4f4",
    table.border.top.color    = "black",
    table.border.top.width    = px(2),
    table.border.bottom.color = "black",
    table.border.bottom.width = px(2),
    heading.align = "left",
    table.font.size = px(14)
  ) %>%
  # Variable type is colour-coded to separate qualitative from quantitative
  # features at a glance.
  data_color(
    columns = Type,
    colors = scales::col_factor(
      palette = c("#e1f5fe", "#fff3e0"),
      domain  = c("Qualitative", "Quantitative")
    )
  )

Description_table
gtsave(Description_table, file.path(OUT_DIR, "Table_S_Variables_Description.docx"))


# 6. Supplementary Figure S1: frequency of categorical variables --------------
# Supports the statement that the dataset comprises seven metal oxides and is
# dominated by ZnO and TiO2. Factor levels are kept in their original order so
# that the figure matches the version already included in the manuscript.
df_factors_long <- df %>%
  select(where(is.factor)) %>%
  pivot_longer(cols = everything(), names_to = "Feature", values_to = "Category")

p_bar_factors <- ggplot(df_factors_long, aes(y = Category, fill = Feature)) +
  geom_bar(alpha = 0.8) +
  # One panel per variable; scales = "free" because the categories differ
  # between features.
  facet_wrap(~Feature, scales = "free", ncol = 2) +
  theme_paper +
  theme(legend.position = "none") +
  labs(
    title    = "Frequency Distribution of Categorical Variables",
    subtitle = "Checking for rare categories and class imbalance",
    x = "Count (Number of Observations)",
    y = "Categories"
  )

print(p_bar_factors)
ggsave(file.path(OUT_DIR, "FigureS1_categorical_barplots.png"), p_bar_factors,
       width = FIG_WIDTH_CM, height = 24, units = "cm", dpi = FIG_DPI)


# 7. Supplementary Figure S2: boxplots of numerical variables -----------------
# Supports the statement that the numerical features follow heavy-tailed
# distributions with outliers.
df_num_long <- df %>%
  select(where(is.numeric)) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

p_box_numeric <- ggplot(df_num_long, aes(x = "", y = Value, fill = Variable)) +
  geom_boxplot(outlier.colour = "red", alpha = 0.7, outlier.size = 1.2) +
  # scales = "free" because the variables are measured on different units.
  facet_wrap(~Variable, scales = "free", ncol = 3) +
  theme_paper +
  theme(legend.position = "none") +
  labs(
    title    = "Outlier Detection Across All Numeric Variables",
    subtitle = "Red points represent potential outliers (1.5 * IQR rule)",
    x = NULL, y = "Value"
  )

print(p_box_numeric)
ggsave(file.path(OUT_DIR, "FigureS2_numeric_boxplots.png"), p_box_numeric,
       width = FIG_WIDTH_CM, height = 20, units = "cm", dpi = FIG_DPI)


# 8. Supplementary Figure S3: density plots -----------------------------------
# The raw Dose is excluded here: LogDose is the predictor that enters the
# models, and the extreme skewness of the raw Dose makes its density
# essentially unreadable on a common axis.
df_density <- df %>%
  select(where(is.numeric), -Dose) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value")

p_density <- ggplot(df_density, aes(x = Value)) +
  geom_density(fill = "#3498DB", color = "#2980B9", alpha = 0.6) +
  facet_wrap(~Variable, scales = "free", ncol = 3) +
  theme_paper +
  labs(
    title    = "Overall Feature Distributions",
    subtitle = "Density of independent variables across the entire dataset",
    x = "Value", y = "Density"
  )

print(p_density)
ggsave(file.path(OUT_DIR, "FigureS3_density_overall.png"), p_density,
       width = FIG_WIDTH_CM, height = 20, units = "cm", dpi = FIG_DPI)


# 9. Table 1 (skewness) and Supplementary Table S1 (normality) ----------------
# The Lilliefors test (Kolmogorov-Smirnov with estimated parameters) is
# preferred over Shapiro-Wilk, which in large samples rejects normality even
# for negligible departures from it.
numeric_vars <- df %>% select(where(is.numeric))

normality_results <- lapply(numeric_vars, function(x) {
  test <- lillie.test(x)
  data.frame(Statistic = test$statistic, p_value = test$p.value)
})

normality_table <- bind_rows(normality_results, .id = "Feature") %>%
  mutate(
    Normality_Decision = ifelse(p_value < 0.05,
                                "Reject Normality (Non-Parametric)",
                                "Keep Normality (Parametric)"),
    p_value = format.pval(p_value, eps = 0.001)
  )

print(normality_table)

# ---- Supplementary Table S1: normality of the numerical variables -----------
normality_word <- flextable(normality_table) %>%
  theme_vanilla() %>%
  autofit() %>%
  bold(part = "header") %>%
  bg(bg = "#4472C4", part = "header") %>%
  color(color = "white", part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  colformat_double(j = "Statistic", digits = 3) %>%
  set_header_labels(
    Feature            = "Feature",
    Statistic          = "Lilliefors D",
    p_value            = "p-value",
    Normality_Decision = "Decision"
  ) %>%
  border_outer(border = fp_border(color = "black", width = 1.5)) %>%
  set_caption(caption = "Table S1. Lilliefors test of normality for the numerical features") %>%
  fontsize(size = 10, part = "all")

save_as_docx(normality_word, path = file.path(OUT_DIR, "TableS1_Normality_Lilliefors.docx"))

# ---- Table 1: skewness of the ten original numerical features ---------------
# type = 2 corresponds to the bias-corrected estimator (the SPSS/Minitab
# convention), so that the computed values are comparable with the literature
# from which the interpretation thresholds are taken. Thresholds: |g1| < 0.5
# approximately symmetric, 0.5-1 moderately skewed, > 1 highly skewed.
skew_table <- data.frame(
  Feature  = table1_features,
  Skewness = sapply(df[table1_features], skewness, type = 2, na.rm = TRUE)
) %>%
  mutate(
    Interpretation = case_when(
      Skewness >  1   ~ "Highly Positive (Right Skewed)",
      Skewness >  0.5 ~ "Moderately Positive (Right Skewed)",
      Skewness < -1   ~ "Highly Negative (Left Skewed)",
      Skewness < -0.5 ~ "Moderately Negative (Left Skewed)",
      TRUE            ~ "Approximately Symmetric"
    )
  ) %>%
  arrange(desc(abs(Skewness)))

print(skew_table)

skew_word <- flextable(skew_table) %>%
  theme_vanilla() %>%
  autofit() %>%
  # Header formatting
  bold(part = "header") %>%
  bg(bg = "#4472C4", part = "header") %>%
  color(color = "white", part = "header") %>%
  # Body alignment
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  
  colformat_double(j = "Skewness", digits = 3) %>%
  set_header_labels(
    Feature        = "Feature",
    Skewness       = "Skewness",
    Interpretation = "Interpretation"
  ) %>%
  border_outer(border = fp_border(color = "black", width = 1.5)) %>%
  set_caption(caption = "Table 1. Skewness of dataset's numerical features") %>%
  add_footer_lines(paste(
    "Skewness computed with the e1071 package (type = 2, bias-corrected).",
    "Thresholds: |skewness| < 0.5 approximately symmetric; 0.5-1 moderately",
    "skewed; > 1 highly skewed."
  )) %>%
  color(part = "footer", color = "#555555") %>%
  fontsize(part = "footer", size = 9) %>%
  italic(part = "footer")

save_as_docx(skew_word, path = file.path(OUT_DIR, "Table1_Skewness.docx"))


# 10. Supplementary Figure S4: Spearman rank correlation heatmap --------------
# Spearman's rho is used because none of the numerical features is normally
# distributed (Section 9); it captures monotonic rather than strictly linear
# associations. The raw Dose is excluded to avoid duplicating the information
# already carried by LogDose.
cor_data <- df %>%
  select(where(is.numeric), -Dose)

cor_matrix <- cor(cor_data, method = "spearman", use = "complete.obs")

# The canvas is sized in inches at 600 dpi; the cex arguments enlarge the
# variable labels, the correlation coefficients and the colour legend, which
# are not governed by the ggplot theme defined above.
png(file.path(OUT_DIR, "FigureS4_correlation_spearman_heatmap.png"),
    width = 18 / 2.54, height = 18 / 2.54, units = "in", res = FIG_DPI)
corrplot(
  cor_matrix,
  method      = "color",
  type        = "upper",
  order       = "hclust",   # groups mutually correlated variables visually
  addCoef.col = "black",
  number.cex  = 0.80,       # size of the printed rho coefficients
  tl.col      = "black",
  tl.cex      = 1.05,       # size of the variable labels
  tl.srt      = 45,
  cl.cex      = 0.95,       # size of the colour-legend labels
  diag        = FALSE,
  title       = "\n\n Spearman Rank Correlation Matrix",
  mar         = c(0, 0, 3, 0)
)
dev.off()

# Correlation coefficients quoted in the Results text, printed for
# verification against the manuscript.
cat("\n-- Spearman rho values reported in the manuscript:\n")
print(round(cor_matrix[c("SurfArea", "Ec", "Hsf"),
                       c("CoreSize", "Hsf", "MeO", "Ev")], 2))


# 11. Supplementary Table S2: descriptive statistics by toxicity class --------
# Numerical variables are compared with the Mann-Whitney U (Wilcoxon rank-sum)
# test, chosen because of the documented non-normality; categorical variables
# are compared with the chi-square test.
my_controls <- tableby.control(
  test         = TRUE,
  numeric.test = "wt",
  cat.test     = "chisq",
  digits       = 2,
  digits.p     = 3,
  numeric.stats = c("meansd", "medianq1q3"),
  cat.stats     = c("countpct"),
  stats.labels  = list(
    meansd     = "Mean (SD)",
    medianq1q3 = "Median [Q1, Q3]"
  )
)

tab_manual <- tableby(
  Toxicity ~ CoreSize + SurfArea + Hsf + Ec + Ev + Time +
    CellOrigin + MeO + LogDose + HydroSize +
    SurfCharge + Material + CellSpecies +
    CellLine + CellType + Assay,
  data    = df,
  control = my_controls
)

tab_df <- as.data.frame(summary(tab_manual, text = TRUE))
colnames(tab_df)[1] <- "Characteristic"

# Rows that do not start with "-" are the variable headings; they determine
# where the horizontal rules and the bold formatting are applied.
header_rows <- which(!grepl("^-", tab_df$Characteristic))

descriptive_table <- flextable(tab_df) %>%
  theme_vanilla() %>%
  autofit() %>%
  bold(i = header_rows, j = 1, bold = TRUE) %>%
  hline(i = header_rows[-1] - 1, border = fp_border(color = "black", width = 1)) %>%
  # Header formatting
  bold(part = "header") %>%
  bg(bg = "#1f497d", part = "header") %>%
  color(color = "white", part = "header") %>%
  # Alignment and spacing
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  padding(padding = 3, part = "all") %>%
  border_outer(border = fp_border(width = 1.5)) %>%
  set_caption(caption = "Table S2. Descriptive statistics of the dataset stratified by toxicity class")

save_as_docx(descriptive_table, path = file.path(OUT_DIR, "TableS2_Descriptive_by_Toxicity.docx"))


# 12. Supplementary Figure S5: toxicity proportions by category ---------------
# Supports the statements on the composition of the Toxic class and on the
# toxicity rate of individual materials and assays. Toxicity is kept as the
# identifier column and therefore does not appear as a panel of its own.
p_class_factors <- df %>%
  select(Toxicity, where(is.factor)) %>%
  pivot_longer(cols = -Toxicity, names_to = "Feature", values_to = "Category") %>%
  ggplot(aes(x = Category, fill = Toxicity)) +
  # position = "fill" displays proportions from 0 to 100 per cent.
  geom_bar(position = "fill", alpha = 0.85) +
  facet_wrap(~Feature, scales = "free_x", ncol = 2) +
  scale_fill_manual(values = c("nonToxic" = "#27AE60", "Toxic" = "#C0392B")) +
  scale_y_continuous(labels = scales::percent) +
  theme_paper +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 9),
    legend.position = "top"
  ) +
  labs(
    title    = "Toxicity Proportion Across All Categorical Features",
    subtitle = "Relative frequency of Toxic (red) versus nonToxic (green) outcomes",
    x = "Category", y = "Proportion (%)", fill = "Toxicity Status"
  )

print(p_class_factors)
ggsave(file.path(OUT_DIR, "FigureS5_toxicity_proportions.png"), p_class_factors,
       width = FIG_WIDTH_CM, height = 24, units = "cm", dpi = FIG_DPI)


# =============================================================================
#  Session information, recorded for reproducibility.
# =============================================================================
sessionInfo()