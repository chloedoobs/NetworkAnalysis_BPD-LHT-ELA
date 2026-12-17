################################################################################
#                Multiple Imputation by Chained Equations (MICE)
#
# Purpose
#   Creates 20 imputed versions of the full sample (N = 34,481) and adds the
#   early life adversity (ELA) scores used by the three network models.
#
# Imputation model
#   Data:     all variables from data management: network variables,
#             demographics and auxiliary variables (e.g. other lifetime
#             diagnoses), which help predict missing values.
#   Method:   predictive mean matching (pmm), 20 imputations, 20 iterations.
#
#   Survey design (Reiter, Raghunathan & Kinney, 2006; He & Zhang, 2023)
#     - The final survey weight is included as a predictor.
#     - NESARC has 370 sampling strata, most containing a single PSU; including
#       them all is impractical, so strata are collapsed to the state level
#       (strata were formed within states) and included as a categorical
#       predictor. PSUs are not included.
#     - Design variables are not themselves imputed (weight, stratum or PSU)
#
#   Predictors: for each incomplete variable, predictors are selected with
#     quickpred() (correlation of at least 0.1 with the variable or with its
#     missingness; van Buuren & Groothuis-Oudshoorn, 2011). Weight, state,
#     sex and age are always included.
#
#   Derived variables: Obesity (BMI > 30) and metabolic disorder (obesity +
#     hypercholesterolaemia + hypertension + diabetes) are imputed passively
#     from their imputed components, and are not used to predict them.
#
#   Computation: imputations run in parallel with futuremice() (mice >= 3.15),
#     with a fixed parallel seed for reproducibility.
#
# Input
#   data/DATA_management3_DATA2.Rda
#
# Output (participant level data, data/MultipleImputation, never shared)
#   DataMICE_mids.rds          full mice object
#   DATA_LIST_processed.rds    the 20 imputed datasets with ELA scores added
# Output (results/MultipleImputation)
#   Convergence plots and the predictor matrix used
################################################################################

library(here)
source(here("NetworkModelSetup.R"))   # packages, file paths, ELA variable lists
library(mice)

# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

# TRUE: short timing run (3 imputations, 2 iterations), nothing is saved.
# FALSE: full run (20 imputations, 20 iterations).
test_run <- FALSE

n_cores <- 3   # cores used in parallel (one left free)

stopifnot(packageVersion("mice") >= "3.15.0")
cat("R:", R.version.string, "| mice:", as.character(packageVersion("mice")), "\n")

################################################################################
#                                 Data
################################################################################

ALLDATA <- readRDS(ALL_DATA)   # 34,481 participants

# State, taken from the stratum code (code = state number x 100 + stratum number).
# The check stops the script if the codes do not follow this pattern.
ALLDATA$State <- factor(floor(ALLDATA$Stratum / 100))
cat("Strata:", length(unique(ALLDATA$Stratum)),
    "| States:", nlevels(ALLDATA$State), "\n")
stopifnot(nlevels(ALLDATA$State) >= 45, nlevels(ALLDATA$State) <= 56,
          all(as.numeric(levels(ALLDATA$State)) %in% 1:56))

################################################################################
#                          Imputation methods
################################################################################

imp_method <- make.method(ALLDATA)
imp_method[imp_method != ""] <- "pmm"

# Passive imputation: derived variables are recalculated from their components
imp_method["Obesity"]      <- "~I(as.numeric(BMI > 30))"
imp_method["MetabolicDis"] <- "~I(Obesity + CholesDiag + HypertensionDiag + DiabetesDiag)"
if (anyNA(ALLDATA$Ethni_White)) imp_method["Ethni_White"] <- "~I(as.numeric(Ethni == 1))"

################################################################################
#                           Predictor matrix
################################################################################

design_vars <- c("Idnum", "Psu", "Stratum", "Weight", "State")
always_in   <- c("Weight", "State", "Sexe", "Age")

pred_matrix <- quickpred(ALLDATA,
                         mincor  = 0.1,
                         include = always_in,
                         exclude = c("Idnum", "Psu", "Stratum"))

# Design variables are complete and are never imputed
pred_matrix[design_vars, ] <- 0

# Avoid circularity: components are not predicted from variables derived from them
components <- c("BMI", "CholesDiag", "HypertensionDiag", "DiabetesDiag")
pred_matrix[components, c("Obesity", "MetabolicDis")] <- 0

# Checks: every incomplete variable uses weight and state; Idnum, PSU and the
# full stratum code are never used
incomplete <- names(imp_method)[imp_method == "pmm"]
stopifnot(all(pred_matrix[incomplete, c("Weight", "State")] == 1),
          all(pred_matrix[, c("Idnum", "Psu", "Stratum")] == 0))

cat("Predictors per incomplete variable: median",
    median(rowSums(pred_matrix[incomplete, ])), "| range",
    paste(range(rowSums(pred_matrix[incomplete, ])), collapse = " to "), "\n")

################################################################################
#                               Imputation
################################################################################

m_imp <- if (test_run) 3 else 20
maxit <- if (test_run) 2 else 20

start_time <- Sys.time()

DATA_MICE <- futuremice(
  ALLDATA,
  m               = m_imp,
  n.core          = n_cores,
  parallelseed    = 42,
  method          = imp_method,
  predictorMatrix = pred_matrix,
  maxit           = maxit
)

run_time <- difftime(Sys.time(), start_time, units = "mins")
cat("Run time:", round(run_time, 1), "minutes\n")

if (test_run) {
  # Rough estimate for the full run: time scales with the number of imputations
  # each core runs, times the number of iterations
  per_core_test <- ceiling(m_imp / n_cores) * maxit
  per_core_full <- ceiling(20 / n_cores) * 20
  estimate_hours <- as.numeric(run_time) * per_core_full / per_core_test / 60
  cat("Estimated full run time: about", round(estimate_hours, 1), "hours\n")
  cat("Test run finished. Set test_run <- FALSE for the full imputation.\n")
  stop("Test run only: nothing saved.", call. = FALSE)
}

# Variables mice set aside (e.g. constant columns)
print(DATA_MICE$loggedEvents)

# Check the passive variables are consistent with their components
for (i in 1:DATA_MICE$m) {
  d <- complete(DATA_MICE, i)
  stopifnot(all(d$Obesity == as.numeric(d$BMI > 30)),
            all(d$MetabolicDis == d$Obesity + d$CholesDiag + d$HypertensionDiag + d$DiabetesDiag))
}

# Save the predictor matrix and convergence plots
mi_results_dir <- file.path(results_dir, "MultipleImputation")
dir.create(mi_results_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(DATA_MICE$predictorMatrix, file.path(mi_results_dir, "mice_predictor_matrix.csv"))
pdf(file.path(mi_results_dir, "mice_convergence.pdf"), width = 10, height = 8)
print(plot(DATA_MICE))
dev.off()

################################################################################
#                    Add ELA scores to each imputed dataset
# Computed separately in each imputed dataset:
#   Cumulative model:   sum of the z-scores of all ELA items
#   Subconstruct model: sum of the items in each subconstruct, after rescaling
#                       each item's z-score to the range 0 to 1
#   Dep-Threat model:   sum of the deprivation and of the threat subconstructs
################################################################################

DATA_LIST <- lapply(complete(DATA_MICE, "all"), function(DATA_i) {
  
  ela_stand  <- scale(DATA_i[, ela_nodes])
  ela_scaled <- apply(ela_stand, 2, function(x) (x - min(x)) / (max(x) - min(x)))
  
  # Cumulative model
  DATA_i$ELACumulative <- rowSums(ela_stand)
  
  # Subconstruct model
  DATA_i$PhysicalNeglect <- rowSums(ela_scaled[, physical_neglect])
  DATA_i$VerbalAbuse <- rowSums(ela_scaled[, verbal_abuse])
  DATA_i$PhysicalAbuse <- rowSums(ela_scaled[, physical_abuse])
  DATA_i$SexualAbuse <- rowSums(ela_scaled[, sexual_abuse])
  DATA_i$IndirectPhysicalViolence <- rowSums(ela_scaled[, indirect_physical_violence])
  DATA_i$DirectSurvivalThreats <- rowSums(ela_scaled[, direct_survival_threats])
  DATA_i$ChildhoodFinance <- as.numeric(ela_scaled[, childhood_financial])
  DATA_i$EmotionalNeglect <- rowSums(ela_scaled[, emotional_neglect])
  
  # Deprivation-Threat model
  DATA_i$Deprivation <- rowSums(DATA_i[, deprivation])
  DATA_i$Threat <- rowSums(DATA_i[, threat])
  
  DATA_i
})

################################################################################
#                                   Save
################################################################################

saveRDS(DATA_MICE, file.path(MICE_dir, "DataMICE_mids.rds"))
saveRDS(DATA_LIST, file.path(MICE_dir, "DATA_LIST_processed.rds"))
cat("Saved", length(DATA_LIST), "imputed datasets to", MICE_dir, "\n")