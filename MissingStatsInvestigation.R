################################################################################
#                 Missing Data and Attrition Bias Investigation
#
# 1. Tests whether data are missing completely at random (Little's MCAR test).
# 2. Compares participants included in the complete case sample (listwise
#    deletion, N = 30,149) with those excluded, unweighted and survey weighted:
#    continuous variables:  t-test and Cohen's d
#    categorical variables: chi-squared test and odds ratio
#    All differences are Included minus Excluded, and all odds ratios compare
#    Included with Excluded, in both the unweighted and weighted results.
# 3. Summarises the missing data patterns: how much data are missing and in
#    which combinations of variables.
#
# Input
#   data/DATA_management3_DATA2.Rda                      all participants (N = 34,481)
#   data/DATA_management3_main_harshness_2024-06-06.Rda  complete case sample
#
# Output (results/missing_data)
#   Test results for each comparison, combined comparison tables and the
#   missing data pattern table.
################################################################################

library(here)
source(here("NetworkModelSetup.R"))   # packages and file paths
library(effsize)
library(broom)
library(gtsummary)

out_dir_missing <- file.path(results_dir, "missing_data")
dir.create(out_dir_missing, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Data
# ------------------------------------------------------------------------------

DATA_ALL <- readRDS(ALL_DATA)         # all participants
DATA_CC  <- readRDS(list_wise_data)   # complete case sample

# Label each participant as included in, or excluded from, the complete case sample
DATA_ALL$status <- ifelse(DATA_ALL$Idnum %in% DATA_CC$Idnum, "Included", "Excluded")
print(table(DATA_ALL$status))

# ------------------------------------------------------------------------------
# Variables tested
# ------------------------------------------------------------------------------

# Continuous: demographics and life history indicators
cont_vars <- c("Age", "FirstSexualIntercourseAge", "NumberChildren",
               "NumberMarriages", "BMI", "PhysicalHealthFunctioningSF12V2R")

# Categorical: demographics, BPD, health diagnoses and adversity items
cat_vars <- c("Sexe", "Ethni_White", "BPD", bpd_nodes,
              "VenerealDiag", "HypertensionDiag", "DiabetesDiag", "CholesDiag",
              ela_nodes)

test_vars <- c(cont_vars, cat_vars)

################################################################################
#                          Little's MCAR test
################################################################################

mcar_result <- naniar::mcar_test(DATA_ALL[, test_vars])
print(mcar_result)
write.csv(mcar_result, file.path(out_dir_missing, "mcar_test.csv"), row.names = FALSE)

################################################################################
#              Included vs excluded participants: unweighted
################################################################################

included <- DATA_ALL$status == "Included"

# t-tests (continuous), Included minus Excluded
ttest_results <- do.call(rbind, lapply(cont_vars, function(x) {
  res <- t.test(DATA_ALL[[x]][included], DATA_ALL[[x]][!included])
  transform(tidy(res), variable = x)
}))

# Chi-squared tests (categorical)
chisq_results <- do.call(rbind, lapply(cat_vars, function(x) {
  res <- chisq.test(table(DATA_ALL[[x]], DATA_ALL$status))
  transform(tidy(res), variable = x)
}))

# Cohen's d (continuous), Included minus Excluded
cohend_results <- do.call(rbind, lapply(cont_vars, function(x) {
  res <- cohen.d(DATA_ALL[[x]][included], DATA_ALL[[x]][!included], na.rm = TRUE)
  data.frame(variable = x, estimate = res$estimate,
             conf.low = res$conf.int[1], conf.high = res$conf.int[2],
             magnitude = res$magnitude)
}))

# Odds ratios, Included vs Excluded, Fisher's exact test (binary variables only)
or_results <- do.call(rbind, lapply(cat_vars, function(x) {
  tab <- table(DATA_ALL[[x]], DATA_ALL$status)
  if (nrow(tab) == 2 && ncol(tab) == 2) transform(tidy(fisher.test(tab)), variable = x)
}))

write.csv(ttest_results,  file.path(out_dir_missing, "ttest_results.csv"),  row.names = FALSE)
write.csv(chisq_results,  file.path(out_dir_missing, "chisq_results.csv"),  row.names = FALSE)
write.csv(cohend_results, file.path(out_dir_missing, "cohend_results.csv"), row.names = FALSE)
write.csv(or_results,     file.path(out_dir_missing, "or_results.csv"),     row.names = FALSE)

################################################################################
#              Included vs excluded participants: survey weighted
################################################################################

options(survey.lonely.psu = "adjust")   # stratum 105 has a single sampling unit
attrition_design <- svydesign(ids = ~Psu, strata = ~Stratum, weights = ~Weight,
                              data = DATA_ALL, nest = TRUE)

# Weighted descriptive tables by inclusion status
cont_table <- tbl_svysummary(attrition_design, include = all_of(cont_vars), by = "status",
                             statistic = all_continuous() ~ "{mean} ({sd})") %>% add_p()
cat_table  <- tbl_svysummary(attrition_design, include = all_of(cat_vars), by = "status",
                             statistic = all_categorical() ~ "{p}% ({p.std.error})") %>%
  add_overall(last = FALSE) %>% add_p()
write.csv(as_tibble(cont_table), file.path(out_dir_missing, "weighted_summary_continuous.csv"), row.names = FALSE)
write.csv(as_tibble(cat_table),  file.path(out_dir_missing, "weighted_summary_categorical.csv"), row.names = FALSE)

# Weighted t-tests (continuous), Included minus Excluded
weighted_ttest_results <- do.call(rbind, lapply(cont_vars, function(x) {
  res <- svyttest(reformulate("status", response = x), design = attrition_design)
  transform(tidy(res), variable = x)
}))

# Weighted chi-squared tests (categorical)
weighted_chisq_results <- do.call(rbind, lapply(cat_vars, function(x) {
  res <- svychisq(as.formula(paste("~", x, "+ status")), design = attrition_design)
  transform(tidy(res), variable = x)
}))

# Weighted Cohen's d (continuous), Included minus Excluded: difference in weighted
# means divided by the pooled weighted SD
weighted_cohend_results <- do.call(rbind, lapply(cont_vars, function(x) {
  means <- svyby(as.formula(paste("~", x)), ~status, attrition_design, svymean, na.rm = TRUE)
  vars  <- svyby(as.formula(paste("~", x)), ~status, attrition_design, svyvar,  na.rm = TRUE)
  m1 <- means[means$status == "Included", x]
  m2 <- means[means$status == "Excluded", x]
  pooled_sd <- sqrt((vars[vars$status == "Included", x] + vars[vars$status == "Excluded", x]) / 2)
  data.frame(variable = x, weighted_d = (m1 - m2) / pooled_sd)
}))

# Weighted odds ratios, Included vs Excluded (binary 0/1 variables only),
# survey weighted logistic regression
binary_vars_missing <- cat_vars[sapply(cat_vars, function(x) all(na.omit(DATA_ALL[[x]]) %in% c(0, 1)))]
skipped <- setdiff(cat_vars, binary_vars_missing)
if (length(skipped) > 0) cat("Not coded 0/1, no weighted odds ratio:", skipped, "\n")

weighted_or_results <- do.call(rbind, lapply(binary_vars_missing, function(x) {
  res <- svyglm(as.formula(paste(x, "~ status")), design = attrition_design,
                family = quasibinomial())
  ci <- exp(confint(res))
  data.frame(variable = x,
             OR       = exp(coef(res))[["statusIncluded"]],
             CI_low   = ci["statusIncluded", 1],
             CI_high  = ci["statusIncluded", 2],
             p.value  = summary(res)$coefficients["statusIncluded", "Pr(>|t|)"])
}))

write.csv(weighted_ttest_results,  file.path(out_dir_missing, "weighted_ttest_results.csv"),  row.names = FALSE)
write.csv(weighted_chisq_results,  file.path(out_dir_missing, "weighted_chisq_results.csv"),  row.names = FALSE)
write.csv(weighted_cohend_results, file.path(out_dir_missing, "weighted_cohend_results.csv"), row.names = FALSE)
write.csv(weighted_or_results,     file.path(out_dir_missing, "weighted_or_results.csv"),     row.names = FALSE)

################################################################################
#                Comparison tables: unweighted vs weighted
################################################################################

# Continuous
cont_comparison <- Reduce(function(a, b) merge(a, b, by = "variable"), list(
  ttest_results[, c("variable", "statistic", "p.value")],
  cohend_results[, c("variable", "estimate", "magnitude")],
  weighted_ttest_results[, c("variable", "statistic", "p.value")],
  weighted_cohend_results[, c("variable", "weighted_d")]
))
names(cont_comparison) <- c("variable", "t_statistic", "p_unweighted",
                            "cohens_d", "magnitude",
                            "t_statistic_weighted", "p_weighted", "cohens_d_weighted")

# Categorical
cat_comparison <- Reduce(function(a, b) merge(a, b, by = "variable"), list(
  chisq_results[, c("variable", "statistic", "p.value")],
  or_results[, c("variable", "estimate", "p.value")],
  weighted_chisq_results[, c("variable", "statistic", "p.value")],
  weighted_or_results[, c("variable", "OR", "p.value")]
))
names(cat_comparison) <- c("variable", "chisq_statistic", "p_unweighted", "OR_unweighted",
                           "p_OR_unweighted", "chisq_statistic_weighted",
                           "p_weighted", "OR_weighted", "p_OR_weighted")

write.csv(cont_comparison, file.path(out_dir_missing, "comparison_continuous.csv"),  row.names = FALSE)
write.csv(cat_comparison,  file.path(out_dir_missing, "comparison_categorical.csv"), row.names = FALSE)

################################################################################
#                         Missing data patterns
# Each row is one pattern of observed (1) and missing (0) values across the
# tested variables, with the number and percentage of participants showing it.
################################################################################

pattern_mat <- mice::md.pattern(DATA_ALL[, test_vars], plot = FALSE)
pattern_rows <- pattern_mat[-nrow(pattern_mat), , drop = FALSE]   # last row holds column totals
pattern_counts <- as.numeric(rownames(pattern_rows))

pattern_df <- data.frame(n_participants = pattern_counts,
                         percent        = 100 * pattern_counts / sum(pattern_counts),
                         n_missing      = pattern_rows[, ncol(pattern_rows)],
                         pattern_rows[, -ncol(pattern_rows), drop = FALSE],
                         check.names = FALSE)
pattern_df <- pattern_df[order(-pattern_df$n_participants), ]

write.csv(pattern_df, file.path(out_dir_missing, "missing_patterns.csv"), row.names = FALSE)
head(pattern_df[, c("n_participants", "percent", "n_missing")], 10)