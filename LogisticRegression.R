################################################################################
#                   Logistic Regression on Missing Data
#
# For each network variable with missing values, this script fits a logistic
# regression predicting whether that variable is missing from all the other
# network variables and the demographic covariates.
#
# If missingness is predicted by observed variables, the data are not Missing
# Completely At Random (MCAR). This is consistent with Missing At Random (MAR),
# which cannot be tested directly, and supports multiple imputation as the
# primary analysis over listwise deletion.
#
# Input:  data/DATA_management3_DATA2.Rda   (output of dataManagement3)
# Output: results/missing_data/LogRegResults_All.csv
#         results/missing_data/LogRegResults_Significant.csv
#         results/missing_data/LogRegConvergence.csv
################################################################################

library(tidyverse)
library(here)

# ------------------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------------------
data_file   <- here("data", "DATA_management3_DATA2.Rda")
out_dir_logreg <- here("results", "missing_data")
dir.create(out_dir_logreg, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Load data (all participants, including missing values)
# ------------------------------------------------------------------------------
DATA_LR <- readRDS(data_file)

# ------------------------------------------------------------------------------
# Define network variables
# ------------------------------------------------------------------------------

# Demographic covariates
demographic_nodes <- c("Sexe", "Age", "Ethni_White")

# BPD: 9 criteria nodes, plus the diagnosis (coded 0 = no, 1 = yes)
bpd_nodes <- c("UnstableRelation", "IdentityDistur", "Impulsivity",
               "Suicidal", "AffectInst", "EffortsAbandonment",
               "Emptiness", "Anger", "ParanoidStress")
bpd_outcome <- c("BPD")

# Life History Theory: 7 nodes
lht_nodes <- c("FirstSexualIntercourseAge", "NumberChildren", "NumberMarriages",
               "VenerealDiag", "BMI", "MetabolicDis",
               "PhysicalHealthFunctioningSF12V2R")

# Early Life Adversity items, grouped by subconstruct
physical_neglect <- c("DangerousChores", "AloneUnsupervised", "WithoutThings",
                      "Hungry", "IgnoreTreatment")
verbal_abuse     <- c("InsultHurtful", "ThreathenToHit", "FearHurt")
physical_abuse   <- c("PushGrabShoveSlapHit", "HitHardInjured")
sexual_abuse     <- c("SexualFondle", "SexualForcing", "SexualAttempt",
                      "ForcedSexualIntercourse")
emotional_neglect <- c("WantedMeSuccess", "HelpedFeelImportant", "FamilySupport",
                       "CloseKnitFamily", "FamilyBelievedinMe")

# Previously called ExtrinsicMortality
indirect_physical_violence <- c("FatherPushGrabShoveSlapMother", "FatherHitMotherFist",
                                "FatherHitMotherMin", "FatherHitMotherKnife",
                                "ParentDrinker", "ParentDrug", "ParentPrison",
                                "ParentMentalIll", "ParentSuicideAttempt",
                                "ParentSuicideCommit")

# Previously called IntrinsicMorbidity. cSexuallyAssaulted, cBeatenByPartner and
# cBeatenBySomeone removed, matching NetworkModelSetup.R
direct_survival_threats <- c("cActiveMilitaryCombat", "cPeacekeeper", "cCivilianWarZone",
                             "cRefugee", "cSeriousAccident", "cNaturalDisaster",
                             "cKidnapped", "cStalked", "cMugged",
                             "cTerroristAttackCloseDie", "cTerroristAttackCloseInjured",
                             "cTerroristAttackInjured", "cTerroristAttack",
                             "cIndirectTerroristAttack", "cSawDeadInjured",
                             "cCloseDieUnexpect", "cCloseInjured", "cCloseTrauma",
                             "cOtherTrauma")

childhood_financial <- c("FamilyFinancialHelp")

# ------------------------------------------------------------------------------
# Build the ELA subconstruct scores (mean of items)
# A subconstruct is missing if any of its items is missing.
# ------------------------------------------------------------------------------
DATA_LR$PhysicalNeglect          <- rowMeans(DATA_LR[, physical_neglect])
DATA_LR$VerbalAbuse              <- rowMeans(DATA_LR[, verbal_abuse])
DATA_LR$PhysicalAbuse            <- rowMeans(DATA_LR[, physical_abuse])
DATA_LR$SexualAbuse              <- rowMeans(DATA_LR[, sexual_abuse])
DATA_LR$EmotionalNeglect         <- rowMeans(DATA_LR[, emotional_neglect])
DATA_LR$IndirectPhysicalViolence <- rowMeans(DATA_LR[, indirect_physical_violence])
DATA_LR$DirectSurvivalThreats    <- rowMeans(DATA_LR[, direct_survival_threats])
DATA_LR$ChildhoodFinance         <- DATA_LR[[childhood_financial]]

ela_nodes_subcon <- c("PhysicalNeglect", "VerbalAbuse", "PhysicalAbuse",
                      "SexualAbuse", "EmotionalNeglect", "IndirectPhysicalViolence",
                      "DirectSurvivalThreats", "ChildhoodFinance")

# Variables whose missingness we model (9 + 7 + 8 = 24)
missing_variables <- c(bpd_nodes, lht_nodes, ela_nodes_subcon)

# Variables used as predictors
predict_variables <- c(bpd_nodes, bpd_outcome, lht_nodes,
                       ela_nodes_subcon, demographic_nodes)

# ------------------------------------------------------------------------------
# Amount of missing data per variable
# ------------------------------------------------------------------------------
miss_summary <- DATA_LR %>%
  select(all_of(predict_variables)) %>%
  summarise(across(everything(), ~ sum(is.na(.)))) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "n_missing") %>%
  filter(n_missing > 0) %>%
  mutate(pct_missing = n_missing / nrow(DATA_LR) * 100)

print(miss_summary, n = Inf)

################################################################################
#                      Create missing data indicators
#               (1 = value is missing, 0 = value is observed)
################################################################################

for (v in missing_variables) {
  DATA_LR[[paste0("missing_", v)]] <- as.numeric(is.na(DATA_LR[[v]]))
}

# Check the number of missing values in each indicator
print(colSums(DATA_LR[, paste0("missing_", missing_variables)]))

################################################################################
#                    Fit one logistic model per variable
################################################################################

# glm() uses only participants with every predictor observed
glm_list <- list()

for (v in missing_variables) {
  
  # Predictors: every network variable and covariate except the one modelled
  predictors  <- setdiff(predict_variables, v)
  formula_str <- paste0("missing_", v, " ~ ", paste(predictors, collapse = " + "))
  
  glm_list[[v]] <- glm(as.formula(formula_str),
                       data   = DATA_LR,
                       family = binomial)
  
  message("Completed model for: ", v)
}

# ------------------------------------------------------------------------------
# Check convergence
# Models that did not converge give unreliable estimates, so they are
# excluded from the results table.
# ------------------------------------------------------------------------------
convergence <- tibble(
  Variable  = names(glm_list),
  Converged = sapply(glm_list, function(m) m$converged)
)

print(convergence, n = Inf)
cat("\nTotal models:", nrow(convergence),
    "\nConverged:", sum(convergence$Converged),
    "\nDid not converge:", sum(!convergence$Converged), "\n")

model_converged <- glm_list[convergence$Converged]

# ------------------------------------------------------------------------------
# Extract coefficients from the converged models
# ------------------------------------------------------------------------------
converge_results <- list()

for (v in names(model_converged)) {
  
  coef_table <- summary(model_converged[[v]])$coefficients
  
  converge_results[[v]] <- data.frame(
    Outcome     = paste0("missing_", v),
    Predictor   = rownames(coef_table),
    Estimate    = coef_table[, "Estimate"],
    OddsRatio   = exp(coef_table[, "Estimate"]),
    Std_Error   = coef_table[, "Std. Error"],
    Z_value     = coef_table[, "z value"],
    P_value     = coef_table[, "Pr(>|z|)"],
    Significant = coef_table[, "Pr(>|z|)"] < 0.05,
    row.names   = NULL
  )
}

# Stack all models into one table
results <- bind_rows(converge_results)

# Significant predictors only (intercepts removed)
sig_results <- results %>%
  filter(Significant, Predictor != "(Intercept)")

# Number of variables whose missingness is predicted by at least one
# observed variable (evidence against MCAR, consistent with MAR)
n_vars_predicted <- n_distinct(sig_results$Outcome)
cat("Variables with significant predictors of missingness:", n_vars_predicted, "\n")

# ------------------------------------------------------------------------------
# Save results
# ------------------------------------------------------------------------------
write_csv(results,     file.path(out_dir_logreg, "LogRegResults_All.csv"))
write_csv(sig_results, file.path(out_dir_logreg, "LogRegResults_Significant.csv"))
write_csv(convergence, file.path(out_dir_logreg, "LogRegConvergence.csv"))
