########################### DESCRIPTIVE STATISTICS ###########################
# This script compares the prevalence of variables for LHT, demographics and
# BPD in all participants, the complete case sample DATA_INC (30149) and the
# 20 MICE imputed datasets
# ACCOUNTING FOR SURVEY WEIGHTS
##############################################################################

library(here)
source(here("NetworkModelSetup.R"))

library(survey)
library(gtsummary)

# all outputs from this script are saved here
out_dir_desc <- here("results", "descriptive_statistics")
dir.create(out_dir_desc, recursive = TRUE, showWarnings = FALSE)

# Load data
DATA_INC <- DATA_LW
DATA_ALL <- readRDS(ALL_DATA)

# Get IDs that are still in DATA_INC
remaining_ids <- DATA_INC$Idnum
# Filter DATA_ALL to only those IDs (used for the unweighted N and min/max)
DATA_DES <- DATA_ALL[DATA_ALL$Idnum %in% remaining_ids, ]

# Define variables
binary_vars <- c("Ethni_White", "BPD", "EffortsAbandonment", "UnstableRelation",
                 "IdentityDistur", "Impulsivity", "Suicidal", "AffectInst",
                 "Emptiness", "Anger", "ParanoidStress", "VenerealDiag")
binary_labels <- c("White %(SE)", "BPD %(SE)",
                   "Frantic efforts to avoid real/imagined abandonment %(SE)",
                   "Unstable/intense interpersonal relationships %(SE)",
                   "Identity disturbance %(SE)", "Impulsivity %(SE)",
                   "Suicidal/self-mutilation behaviour %(SE)",
                   "Affective instability %(SE)", "Chronic feelings of emptiness %(SE)",
                   "Inappropriate/intense anger %(SE)",
                   "Stress-related paranoid ideation %(SE)",
                   "History of sexually transmitted disease %(SE)")

continuous_vars <- c("Age", "FirstSexualIntercourseAge", "NumberChildren", "NumberMarriages",
                     "PhysicalHealthFunctioningSF12V2R", "BMI", "MetabolicDis")
continuous_labels <- c("Age", "Age at 1st sexual intercourse", "Number of children",
                       "Number of marriages", "Perceived physical health",
                       "Body mass index", "Metabolic risk factors")


#################################################################################
# CREATE SURVEY DESIGN OBJECTS
# The design is built on all participants. The complete case sample is a
# subset of that design, so its standard errors keep the full design
# information (Lumley, survey package: estimates in subpopulations).
#################################################################################
options(survey.lonely.psu = "adjust")
nesarc_all_design <- svydesign(
  ids = ~Psu,
  strata = ~Stratum,
  weights = ~Weight,
  data = DATA_ALL,
  nest = TRUE
)

nesarc_design <- subset(nesarc_all_design, Idnum %in% remaining_ids)

#################################################################################
# COMPLETE CASE SAMPLE (LIST WISE)
#################################################################################

# BINARY VARIABLES - Weighted proportions
binary_mean_se <- c()
for (v in binary_vars) {
  # Weighted mean (proportion)
  weighted_prop <- svymean(as.formula(paste0("~", v)), design = nesarc_design, na.rm = TRUE)

  pct <- coef(weighted_prop) * 100
  se <- SE(weighted_prop) * 100

  binary_mean_se <- c(binary_mean_se, paste0(round(pct, 2), " (", round(se, 4), ")"))
}

# CONTINUOUS VARIABLES - Weighted statistics
cont_mean_se <- c()
cont_median_iqr <- c()
cont_minmax <- c()

for (v in continuous_vars) {
  # Weighted mean and SE
  weighted_mean <- svymean(as.formula(paste0("~", v)), design = nesarc_design, na.rm = TRUE)
  m <- coef(weighted_mean)
  se <- SE(weighted_mean)

  # Weighted median (using svyquantile)
  weighted_quantiles <- svyquantile(as.formula(paste0("~", v)),
                                    design = nesarc_design,
                                    quantiles = c(0.25, 0.5, 0.75),
                                    na.rm = TRUE)
  med <- weighted_quantiles[[1]][2]  # 50th percentile
  q25 <- weighted_quantiles[[1]][1]  # 25th percentile
  q75 <- weighted_quantiles[[1]][3]  # 75th percentile
  iqr <- q75 - q25

  # Min and Max - unweighted
  min_val <- min(DATA_DES[[v]], na.rm = TRUE)
  max_val <- max(DATA_DES[[v]], na.rm = TRUE)

  cont_mean_se <- c(cont_mean_se, paste0(round(m, 2), " (", round(se, 4), ")"))
  cont_median_iqr <- c(cont_median_iqr, paste0(round(med, 2), " (", round(iqr, 2), ")"))
  cont_minmax <- c(cont_minmax, paste0("'", round(min_val, 2), " - ", round(max_val, 2)))
}

# CREATE TABLE
des_table <- data.frame(
  Variables = c(continuous_labels, binary_labels),
  `Mean/Frequency in %(SE)` = c(cont_mean_se, binary_mean_se),
  `Median (IQR)` = c(cont_median_iqr, rep(NA, length(binary_vars))),
  `Min - Max` = c(cont_minmax, rep(NA, length(binary_vars))),
  check.names = FALSE
)

# Add sample size note
cat("\n=== List Wise CASES ===\n")
cat("Unweighted N:", nrow(DATA_DES), "\n")
cat("Represents population:", round(sum(DATA_DES$Weight, na.rm = TRUE)), "\n")

# Get design effect from a key variable (e.g., Age)
deff_result <- svymean(~Age, nesarc_design, deff = TRUE, na.rm = TRUE)

# Extract DEFF
design_effect <- attr(deff_result, "deff")

# Calculate effective n
actual_n <- nrow(DATA_DES)
effective_n <- actual_n / design_effect

cat("\nSample Size Summary:\n")
cat("Actual n:", actual_n, "\n")
cat("Design Effect:", round(design_effect, 2), "\n")
cat("Effective n:", round(effective_n), "\n")

# Save results
write.csv(des_table, file = file.path(out_dir_desc, "DescriptiveStatistics_Weighted.csv"), row.names = FALSE)
saveRDS(des_table, file = file.path(out_dir_desc, "DescriptiveStatistics_Weighted.Rda"))

################################################################################
# ALL PARTICIPANTS
################################################################################

# BINARY VARIABLES - Weighted proportions
all_binary_mean_se <- c()
for (v in binary_vars) {
  # Weighted mean (proportion)
  weighted_prop <- svymean(as.formula(paste0("~", v)), design = nesarc_all_design, na.rm = TRUE)

  pct <- coef(weighted_prop) * 100
  se <- SE(weighted_prop) * 100

  all_binary_mean_se <- c(all_binary_mean_se, paste0(round(pct, 2), " (", round(se, 4), ")"))
}

# CONTINUOUS VARIABLES - Weighted statistics
all_cont_mean_se <- c()
all_cont_median_iqr <- c()
all_cont_minmax <- c()

for (v in continuous_vars) {
  # Weighted mean and SE
  weighted_mean <- svymean(as.formula(paste0("~", v)), design = nesarc_all_design, na.rm = TRUE)
  m <- coef(weighted_mean)
  se <- SE(weighted_mean)

  # Weighted median (using svyquantile)
  all_weighted_quantiles <- svyquantile(as.formula(paste0("~", v)),
                                        design = nesarc_all_design,
                                        quantiles = c(0.25, 0.5, 0.75),
                                        na.rm = TRUE)
  med <- all_weighted_quantiles[[1]][2]  # 50th percentile
  q25 <- all_weighted_quantiles[[1]][1]  # 25th percentile
  q75 <- all_weighted_quantiles[[1]][3]  # 75th percentile
  iqr <- q75 - q25

  # Min and Max - unweighted
  min_val <- min(DATA_ALL[[v]], na.rm = TRUE)
  max_val <- max(DATA_ALL[[v]], na.rm = TRUE)

  all_cont_mean_se <- c(all_cont_mean_se, paste0(round(m, 2), " (", round(se, 4), ")"))
  all_cont_median_iqr <- c(all_cont_median_iqr, paste0(round(med, 2), " (", round(iqr, 2), ")"))
  all_cont_minmax <- c(all_cont_minmax, paste0("'", round(min_val, 2), " - ", round(max_val, 2)))
}

# CREATE TABLE
all_des_table <- data.frame(
  Variables = c(continuous_labels, binary_labels),
  `Mean/Frequency in %(SE)` = c(all_cont_mean_se, all_binary_mean_se),
  `Median (IQR)` = c(all_cont_median_iqr, rep(NA, length(binary_vars))),
  `Min - Max` = c(all_cont_minmax, rep(NA, length(binary_vars))),
  check.names = FALSE
)

cat("\n=== ALL CASES ===\n")
cat("Unweighted N:", nrow(DATA_ALL), "\n")
cat("Represents population:", round(sum(DATA_ALL$Weight, na.rm = TRUE)), "\n")

# Save results
write.csv(all_des_table, file = file.path(out_dir_desc, "DescriptiveStatisticsAll_Weighted.csv"), row.names = FALSE)
saveRDS(all_des_table, file = file.path(out_dir_desc, "DescriptiveStatisticsAll_Weighted.Rda"))

#################################################################################
# Missing Descriptive Statistics Weighted & by sex
# Uses a copy of DATA_ALL, so the binary variables stay numeric in DATA_ALL
# and the sections above can be rerun in any order.
#################################################################################

# Early life adversity items
cat_vars <- c("DangerousChores", "AloneUnsupervised","WithoutThings", "Hungry",
              "IgnoreTreatment","InsultHurtful","ThreathenToHit","FearHurt",
              "PushGrabShoveSlapHit", "HitHardInjured", "SexualFondle",
              "SexualForcing", "SexualAttempt", "ForcedSexualIntercourse",
              "WantedMeSuccess","HelpedFeelImportant","FamilySupport",
              "CloseKnitFamily","FamilyBelievedinMe",
              "FatherPushGrabShoveSlapMother","FatherHitMotherFist",
              "FatherHitMotherMin", "FatherHitMotherKnife", "ParentDrinker",
              "ParentDrug", "ParentPrison", "ParentMentalIll", "ParentSuicideAttempt",
              "ParentSuicideCommit", "cActiveMilitaryCombat","cPeacekeeper",
              "cCivilianWarZone", "cRefugee","cSeriousAccident","cNaturalDisaster",
              "cSexuallyAssaulted",
              "cBeatenByPartner","cBeatenBySomeone","cKidnapped",
              "cStalked", "cMugged",
              "cTerroristAttackCloseDie","cTerroristAttackCloseInjured",
              "cTerroristAttackInjured", "cTerroristAttack","cIndirectTerroristAttack",
              "cSawDeadInjured", "cCloseDieUnexpect","cCloseInjured","cCloseTrauma",
              "cOtherTrauma", "FamilyFinancialHelp")

DATA_MISS <- DATA_ALL
DATA_MISS[binary_vars] <- lapply(DATA_MISS[binary_vars], as.factor)

# A design is built from DATA_MISS after the conversions.
nesarc_miss_design <- svydesign(
  ids = ~Psu,
  strata = ~Stratum,
  weights = ~Weight,
  data = DATA_MISS,
  nest = TRUE
)

cont_miss_tbl <- nesarc_miss_design %>% gtsummary::tbl_svysummary(include = continuous_vars,
                                                                  by = "Sexe",
                                                                  type = MetabolicDis ~ "continuous",
                                                                  statistic = all_continuous() ~ c("{mean} ({sd}) [{min}, {max}]"),
                                                                  digits = all_continuous() ~ c(2),
                                                                  missing = "always",
                                                                  missing_text = "Missing") %>% add_overall()

cat_miss_tbl <- nesarc_miss_design %>% gtsummary::tbl_svysummary(include = cat_vars,
                                                                 by = "Sexe",
                                                                 statistic = all_categorical() ~ c("{p}% ({p.std.error})"),
                                                                 missing = "always",
                                                                 missing_text = "Missing") %>% add_overall()

cont_miss_df <- cont_miss_tbl %>% as_tibble()
cat_miss_df  <- cat_miss_tbl %>% as_tibble()

all_miss_df <- bind_rows(
  cont_miss_df,
  cat_miss_df
)

write.csv(all_miss_df, file.path(out_dir_desc, "all_miss_table.csv"))


################################################################################
# MICE POOLED DESCRIPTIVE STATISTICS
# Adds a third column to the descriptive statistics table, pooled across the
# 20 MICE weighted imputed datasets, so the reported statistics reflect the
# actual dataset the primary network analysis is estimated from.
#
# Note: mice::pool() cannot be used here as it requires a tidy() method,
# which svymean() does not have. mice::pool.scalar() is used instead, this
# is the correct tool for pooling a single number (a mean or a proportion)
# across imputations using Rubin's Rules, rather than a full model.
################################################################################

library(mice)

# Load the 20 processed imputed datasets
DATA_LIST <- readRDS(file.path(MICE_dir, "DATA_LIST_processed.rds"))
cat("\nParticipants in each imputed dataset:", nrow(DATA_LIST[[1]]), "\n")

# CREATE SURVEY DESIGN OBJECT - one per imputed dataset
options(survey.lonely.psu = "adjust")
design_list <- lapply(DATA_LIST, function(d) {
  svydesign(ids = ~Psu, strata = ~Stratum, weights = ~Weight, data = d, nest = TRUE)
})

#################################################################################

# BINARY VARIABLES - Weighted proportions, pooled across imputations
mice_binary_mean_se <- c()
for (v in binary_vars) {

  # Get the estimate and variance from each of the 20 imputed datasets
  ests <- sapply(design_list, function(des) {
    coef(svymean(as.formula(paste0("~", v)), design = des, na.rm = TRUE))
  })
  variances <- sapply(design_list, function(des) {
    SE(svymean(as.formula(paste0("~", v)), design = des, na.rm = TRUE))^2
  })

  # Pool the 20 estimates into one, following Rubin's Rules
  pooled <- pool.scalar(Q = ests, U = variances)

  pct <- pooled$qbar * 100
  se <- sqrt(pooled$t) * 100

  mice_binary_mean_se <- c(mice_binary_mean_se, paste0(round(pct, 2), " (", round(se, 4), ")"))
}

# CONTINUOUS VARIABLES - Weighted statistics, pooled across imputations
mice_cont_mean_se <- c()
mice_median_iqr <- c()
mice_minmax <- c()

for (v in continuous_vars) {

  # Get the estimate and variance from each of the 20 imputed datasets
  ests <- sapply(design_list, function(des) {
    coef(svymean(as.formula(paste0("~", v)), design = des, na.rm = TRUE))
  })
  variances <- sapply(design_list, function(des) {
    SE(svymean(as.formula(paste0("~", v)), design = des, na.rm = TRUE))^2
  })

  # Pool the 20 estimates into one, following Rubin's Rules
  pooled <- pool.scalar(Q = ests, U = variances)
  m <- pooled$qbar
  se <- sqrt(pooled$t)

  # Weighted median and IQR - averaged across the 20 imputations
  # (quantiles cannot be pooled the same way as means, so the mean of the
  # 20 imputation specific medians/IQRs is reported instead)
  meds <- c()
  iqrs <- c()
  for (des in design_list) {
    q <- svyquantile(as.formula(paste0("~", v)), design = des,
                     quantiles = c(0.25, 0.5, 0.75), na.rm = TRUE)
    meds <- c(meds, q[[1]][2])
    iqrs <- c(iqrs, q[[1]][3] - q[[1]][1])
  }
  med <- mean(meds)
  iqr <- mean(iqrs)

  # Min and Max - unweighted, widest range seen across the 20 imputations
  min_val <- min(sapply(DATA_LIST, function(d) min(d[[v]], na.rm = TRUE)))
  max_val <- max(sapply(DATA_LIST, function(d) max(d[[v]], na.rm = TRUE)))

  mice_cont_mean_se <- c(mice_cont_mean_se, paste0(round(m, 2), " (", round(se, 4), ")"))
  mice_median_iqr <- c(mice_median_iqr, paste0(round(med, 2), " (", round(iqr, 2), ")"))
  mice_minmax <- c(mice_minmax, paste0("'", round(min_val, 2), " - ", round(max_val, 2)))
}

# CREATE TABLE
mice_des_table <- data.frame(
  Variables = c(continuous_labels, binary_labels),
  `Mean/Frequency in %(SE)` = c(mice_cont_mean_se, mice_binary_mean_se),
  `Median (IQR)` = c(mice_median_iqr, rep(NA, length(binary_vars))),
  `Min - Max` = c(mice_minmax, rep(NA, length(binary_vars))),
  check.names = FALSE
)

cat("\n=== MICE WEIGHTED (POOLED ACROSS 20 IMPUTATIONS) ===\n")
cat("Unweighted N:", nrow(DATA_LIST[[1]]), "\n")
cat("Represents population:", round(sum(DATA_LIST[[1]]$Weight, na.rm = TRUE)), "\n")

# Save results
write.csv(mice_des_table, file = file.path(out_dir_desc, "DescriptiveStatisticsMICE_Weighted.csv"), row.names = FALSE)
saveRDS(mice_des_table, file = file.path(out_dir_desc, "DescriptiveStatisticsMICE_Weighted.Rda"))

################################################################################
#                   COMPARISON TABLE - ALL THREE VERSIONS
################################################################################

comp_des_table <- data.frame(
  Variables = c(continuous_labels, binary_labels),
  `All Mean/Freq %(SE)` = c(all_cont_mean_se, all_binary_mean_se),
  `All Median (IQR)` = c(all_cont_median_iqr, rep(NA, length(binary_vars))),
  `All Min-Max` = c(all_cont_minmax, rep(NA, length(binary_vars))),
  `Listwise Mean/Freq %(SE)` = c(cont_mean_se, binary_mean_se),
  `Listwise Median (IQR)` = c(cont_median_iqr, rep(NA, length(binary_vars))),
  `Listwise Min-Max` = c(cont_minmax, rep(NA, length(binary_vars))),
  `MICE Mean/Freq %(SE)` = c(mice_cont_mean_se, mice_binary_mean_se),
  `MICE Median (IQR)` = c(mice_median_iqr, rep(NA, length(binary_vars))),
  `MICE Min-Max` = c(mice_minmax, rep(NA, length(binary_vars))),
  check.names = FALSE
)

write.csv(comp_des_table, file = file.path(out_dir_desc, "DescriptiveStatisticsComparison_AllThree.csv"), row.names = FALSE)
saveRDS(comp_des_table, file = file.path(out_dir_desc, "DescriptiveStatisticsComparison_AllThree.Rda"))
