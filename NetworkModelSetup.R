################################################################################

# SOURCE SCRIPT

################################################################################

################################################################################
# Libraries
################################################################################
# Descriptive and visualization
library(dplyr)                  # Data manipulation
library(tidyr)                  # Data tidying
library(naniar)
library(psych)                  # Descriptive statistics - psychonetrics
library(corrplot)               # Correlation visualization
library(ggplot2)                # Advanced plotting
library(qgraph)                 # Primary package for psychological networks (Borsboom, Epskamp et al., 2012)
library(bootnet)                # Stability and accuracy analysis (Epskamp et al., 2018)
library(NetworkComparisonTest)  # Compare networks across groups
library(corpcor)                # More powerful than Matrix for correlations
# Survey Weighting 
library(survey)                 # required for creating weighted matricies for network 
library(jtools)                 # correlation matrix         
# Network estimation methods
library(glasso)                 # Graphical LASSO for sparse networks
library(mgm)                    # Mixed graphical models
# Network metrics
library(igraph)                 # Network analysis and metrics
library(networktools)           # Additional network utilities
library(gridExtra)
library(grid)
library(ggplot2)
library(mice)
library(here)                   

################################################################################
#  Read Directories
################################################################################

data_dir    <- here("data")
results_dir <- here("results")

ALL_DATA <- file.path(data_dir, "DATA_management3_DATA2.Rda")

################################################################################
# Defining Network Variables
################################################################################

demographic_nodes <- c("Sexe", "Age", "Ethni_White")

# BPD - 9 nodes 
bpd_nodes <- c("UnstableRelation","IdentityDistur","Impulsivity", 
               "Suicidal","AffectInst","EffortsAbandonment",
               "Emptiness","Anger","ParanoidStress")

# Life History Theory - 7 nodes
lht_nodes <- c("FirstSexualIntercourseAge","NumberChildren", "NumberMarriages",
               "VenerealDiag","BMI", "MetabolicDis","PhysicalHealthFunctioningSF12V2R")

ela_nodes <- c("DangerousChores","AloneUnsupervised","WithoutThings","Hungry",
               "IgnoreTreatment","InsultHurtful","ThreathenToHit","FearHurt",
               "PushGrabShoveSlapHit","HitHardInjured","SexualFondle","SexualForcing",
               "SexualAttempt","ForcedSexualIntercourse","WantedMeSuccess","HelpedFeelImportant",
               "FamilySupport","CloseKnitFamily","FamilyBelievedinMe",
               "FatherPushGrabShoveSlapMother","FatherHitMotherFist",
               "FatherHitMotherMin","FatherHitMotherKnife","ParentDrinker","ParentDrug","ParentPrison",
               "ParentMentalIll","ParentSuicideAttempt","ParentSuicideCommit",
               "cActiveMilitaryCombat","cPeacekeeper", "cCivilianWarZone", "cRefugee","cSeriousAccident",
               "cNaturalDisaster","cSexuallyAssaulted","cBeatenByPartner","cBeatenBySomeone",
               "cKidnapped", "cStalked", "cMugged", "cTerroristAttackCloseDie",
               "cTerroristAttackCloseInjured", "cTerroristAttackInjured", 
               "cTerroristAttack","cIndirectTerroristAttack","cSawDeadInjured", "cCloseDieUnexpect",
               "cCloseInjured","cCloseTrauma", "cOtherTrauma","FamilyFinancialHelp")

physical_neglect <- c("DangerousChores","AloneUnsupervised","WithoutThings","Hungry","IgnoreTreatment") # Dep
verbal_abuse <- c("InsultHurtful","ThreathenToHit","FearHurt") # Threat
physical_abuse <- c("PushGrabShoveSlapHit","HitHardInjured") # Threat (direct) - physical_violence
sexual_abuse <- c("SexualFondle","SexualForcing","SexualAttempt","ForcedSexualIntercourse") # Threat
emotional_neglect <- c("WantedMeSuccess","HelpedFeelImportant","FamilySupport",
                       "CloseKnitFamily", "FamilyBelievedinMe") # Dep 
indirect_physical_violence <- c("FatherPushGrabShoveSlapMother","FatherHitMotherFist",
                                "FatherHitMotherMin","FatherHitMotherKnife","ParentDrinker","ParentDrug",
                                "ParentPrison","ParentMentalIll","ParentSuicideAttempt","ParentSuicideCommit") # extrinsic_mortality
direct_survival_threats<- c("cActiveMilitaryCombat","cPeacekeeper","cCivilianWarZone", 
                            "cRefugee","cSeriousAccident","cNaturalDisaster","cKidnapped","cStalked", 
                            "cMugged","cTerroristAttackCloseDie","cTerroristAttackCloseInjured",
                            "cTerroristAttackInjured", "cTerroristAttack","cIndirectTerroristAttack",
                            "cSawDeadInjured", "cCloseDieUnexpect","cCloseInjured","cCloseTrauma",
                            "cOtherTrauma") # intrinsic_morbidity  - removed "cSexuallyAssaulted","cBeatenByPartner","cBeatenBySomeone"
childhood_financial <- c("FamilyFinancialHelp") # Dep

ela_simple_node <- c("ELACumulative")
# Simple Model Network nodes, cumulative ELA score - 18 nodes 
network_nodes_simple <- c(bpd_nodes, lht_nodes, ela_simple_node)

# Subconstruct model - 8 nodes 
ela_nodes_subcon <- c("PhysicalNeglect","VerbalAbuse", "PhysicalAbuse", 
                      "SexualAbuse", "EmotionalNeglect", "IndirectPhysicalViolence","DirectSurvivalThreats",
                      "ChildhoodFinance")
network_nodes_subcon <- c(bpd_nodes, lht_nodes, ela_nodes_subcon)

# Deprivation Threat
deprivation <- c("PhysicalNeglect", "EmotionalNeglect", "ChildhoodFinance")
threat <- c("VerbalAbuse", "PhysicalAbuse", "SexualAbuse",
            "IndirectPhysicalViolence","DirectSurvivalThreats")
ela_depthreat_nodes <- c("Deprivation", "Threat")
network_nodes_dt <- c(bpd_nodes, lht_nodes, ela_depthreat_nodes) # "Deprivation", "Threat")


model_list <- list(simple = network_nodes_simple, subcon = network_nodes_subcon,
                   depthreat = network_nodes_dt)
# Display names for plots/titles, separate from internal keys used for data lookups
display_names <- c(simple = "Cumulative", subcon = "Subconstruct", depthreat = "Deprivation-Threat")

# Short Codes as per cpAlgorithm 
bpd_labels <- c("B_U", "B_ID", "B_I", "B_S", "B_AI", "B_EA", "B_E", "B_A", "B_P")
lht_labels <- c("L_A", "L_NC", "L_NM", "L_V", "L_B", "L_M", "L_S")
ela_labels_list <- list(
  simple    = c("ELA"),
  subcon    = c("E_PN", "E_V", "E_PA", "E_S", "E_EN", "E_IV", "E_ST", "E_C"),
  depthreat = c("E_D", "E_T")
)

ela_names_list <- list(
  simple    = c("Cumulative ELA"),
  subcon    = c("Physical Neglect", "Verbal Abuse", "Physical Abuse",
                "Sexual Abuse", "Emotional Neglect", "Indirect Physical Violence",
                "Direct Survival Threats", "Childhood Finance"),
  depthreat = c("Deprivation", "Threat")
)


all_vars <- names(ALL_DATA)
network_nodes <- c(demographic_nodes, bpd_nodes, lht_nodes, ela_nodes)
survey_design_vars <- c("Idnum", "Weight", "Stratum","Psu")
################################################################################
# Plotting 
################################################################################ 
pal <- c("#8ace00","#06d6a0", "#ce00ac","#ceb600" ,"#b300ce" ,"#fff200","#1cf4ff" )

# Fixed domain colours, applied consistently across every model and every plot "#80EF80"
domain_colours <- c(BPD = "#2DB3C4", LHT = "#0F766E"  , ELA =  "#db0066")  #"#ff292c" "#09eb58"
#  "#A21CAF"  "#A21CAF" "#334155" "#D97706" "#EA580C"
make_layout <- function(mat, labels) {
  qgraph(mat,
         labels = labels,
         layout = "spring",
         DoNotPlot = TRUE)$layout
}

get_node_info <- function(model_name) {
  labels <- c(bpd_labels, lht_labels, ela_labels_list[[model_name]])
  legend <- data.frame(
    Code = labels,
    Full_Name = c(bpd_nodes, lht_nodes, ela_names_list[[model_name]])
  )
  
  # Build a colour vector matching labels 1:1, based on which domain each node belongs to
  colours <- c(
    rep(domain_colours[["BPD"]], length(bpd_labels)),
    rep(domain_colours[["LHT"]], length(lht_labels)),
    rep(domain_colours[["ELA"]], length(ela_labels_list[[model_name]]))
  )
  
  return(list(labels = labels, legend = legend, colors = colours))
}

rotate_layout <- function(layout_matrix, degrees) {
  radians <- degrees * (pi / 180)
  rot_matrix <- matrix(c(cos(radians), -sin(radians),
                         sin(radians),  cos(radians)), nrow = 2, ncol = 2)
  return(layout_matrix %*% rot_matrix)
}

# Edge weight colour bar, scaled to the largest absolute edge (diagonal excluded)
draw_colour_bar <- function(mat) {
  legend_cols  <- colorRampPalette(c("#ff0dae", "white", "blue"))(100)
  legend_image <- as.raster(matrix(legend_cols, nrow = 1))

  max_weight <- max(abs(mat[upper.tri(mat)]))   # sets the colour scale range
  mid_weight <- round(max_weight / 2, 2)        # middle tick mark

  # Empty plot spanning the full edge weight range, filled with the pink, white, blue gradient
  plot(NULL, xlim = c(-max_weight, max_weight), ylim = c(0, 1), xlab = "", ylab = "", axes = FALSE)
  rasterImage(legend_image, -max_weight, 0, max_weight, 1)

  # Ticks at the min, midpoints, zero and max, labelled with rounded values
  axis(1, at = c(-max_weight, -mid_weight, 0, mid_weight, max_weight),
       labels = c(-round(max_weight, 2), -mid_weight, "0", mid_weight, round(max_weight, 2)),
       cex.axis = 0.7, tick = TRUE)
  title(main = "Edge Weight", cex.main = 0.8, line = 0.5)
}

# Network plot: colour key (left), node key (right panel) and edge weight colour bar.
# Settings that differ between plots are arguments; margins are the same for all plots.
draw_network <- function(mat, info, L, node_colours, title_text,
                         key_labels, key_fills, key_title = NULL,
                         vsize = 8, label_cex = 1.2, label_colour = "white",
                         neg_col = "#ff0dae", file) {
  pdf(file, width = 14, height = 8)
  layout(matrix(c(1, 2), nrow = 1), widths = c(0.75, 0.25))
  par(mar = c(2, 2, 4, 2))

  qgraph(mat,
         layout = L,
         labels = info$labels,
         vsize = vsize,
         color = node_colours,
         border.color = node_colours,
         label.cex = label_cex,
         label.color = label_colour,
         posCol = "blue",
         negCol = neg_col,
         edge.width = 1.5,
         legend = FALSE,
         mar = c(2, 4, 3, 2))

  title(main = title_text, adj = 0.75, font.main = 2, cex.main = 1.2, line = 2)   # font.main = 2 is bold

  # Colour key
  legend("topleft",
         inset = c(0.04, 0.12),
         legend = key_labels,
         fill = key_fills,
         title = key_title,
         title.font = 2, bty = "n",
         cex = 0.9,
         x.intersp = 2,
         xpd = TRUE)

  # Node key panel
  par(mar = c(1, 0, 4, 1))
  plot.new()
  legend("topleft", legend = paste(info$legend$Code, "=", info$legend$Full_Name),
         title = "Node Key", title.font = 2, bty = "n", cex = 0.95, y.intersp = 1.2)

  # Colour bar, bottom right
  par(fig = c(0.76, 0.96, 0.02, 0.11), new = TRUE, mar = c(2, 1, 1, 1))
  draw_colour_bar(mat)
  dev.off()
}

################################################################################
# Correlations and covariate adjustment
################################################################################

# Survey weighted Pearson correlation matrix (phi for pairs of binary items).
# Uses the final weights only: strata and PSUs affect standard errors, not the
# correlations, so this gives the same values as jtools::svycor().
weighted_cor <- function(data, vars) {
  stopifnot(!anyNA(data[, vars]))
  cov.wt(as.matrix(data[, vars]), wt = data$Weight, cor = TRUE)$cor
}

# Remove the covariates (c) from a correlation matrix of the network variables (x):
# R_adj = R_xx - R_xc %*% solve(R_cc) %*% R_cx, rescaled to correlations.
# Gives the same result as correlating the residuals of each variable after a
# (weighted) linear regression on the covariates.
partial_out_covariates <- function(R, covariates) {
  x <- setdiff(colnames(R), covariates)
  R_adj <- R[x, x] - R[x, covariates, drop = FALSE] %*%
    solve(R[covariates, covariates, drop = FALSE]) %*% R[covariates, x, drop = FALSE]
  cov2cor(R_adj)
}

# Residuals of each network variable after a linear regression on the covariates
residualise <- function(data, vars, covariates) {
  stopifnot(!anyNA(data[, c(vars, covariates)]))
  Y <- as.matrix(data[, vars])
  res <- resid(lm(Y ~ ., data = data[, covariates, drop = FALSE]))
  as.data.frame(res)[, vars]
}

################################################################################
# Rubins Rules - Pooling 
################################################################################ 
# Helper functions to extract edge vectors

extract_edge_vector <- function(mat) {
  idx <- upper.tri(mat, diag = FALSE)
  mat[idx]
}

# Helper function to reconstruct the adjacency matrix from the edge vector
reconstruct_adj_from_vector <- function(qbar_vec, network_vars_vec, model_name) {
  p <- length(network_vars_vec) # number of nodes in the model 
  
  #Ensure edges are numeric in a simple vector 
  qbar_vec <- as.numeric(qbar_vec)
  qbar_vec <- as.vector(qbar_vec)
  # Create a matrix of zeros of the correct size
  mat <- matrix(0, nrow = p, ncol = p)
  rownames(mat) <- network_vars_vec
  colnames(mat) <- network_vars_vec
  
  # Put all edge weights into the top‑right half of the matrix, then mirror them to the bottom‑left.
  # Fill upper triangle
  idx_upper <- upper.tri(mat, diag = FALSE)
  mat[idx_upper] <- qbar_vec
  
  # Make symmetric
  mat <- mat + t(mat)
  
  # Diagonal = 1 (where the nodes connects to itself)
  diag(mat) <- 1
  
  # Ensure numeric
  mat <- as.matrix(mat)
  cat("Created", p, "x", p, "matrix for", model_name, "\n")
  return(mat)
}

# Edge labels in the same order as extract_edge_vector (upper triangle, column by column)
edge_labels_for <- function(vars) {
  pairs <- which(upper.tri(diag(length(vars))), arr.ind = TRUE)
  paste(vars[pairs[, "row"]], vars[pairs[, "col"]], sep = "__")
}

# Pool edge vectors across imputations
#   qbar: pooled edge weight, the mean across imputations (Rubin's rules point estimate)
#   B:    between imputation variance of each edge
rubin_pool_vector <- function(Q_list) {
  Q <- do.call(cbind, Q_list)   # each column is one imputation, each row is one edge
  list(qbar = rowMeans(Q),
       B    = apply(Q, 1, stats::var))
}

################################################################################
# Save and Read Directories
################################################################################

############################## List-Wise Deleted ##############################

list_wise_data <- file.path(data_dir, "DATA_management3_main_harshness_2024-06-06.Rda")

lw_weighted_dir <- file.path(results_dir, "Network_List-wise", "Weighted")
lw_unweighted_dir <- file.path(results_dir, "Network_List-wise", "Unweighted")
# create the output folders if they do not exist yet
dir.create(lw_weighted_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(lw_unweighted_dir, recursive = TRUE, showWarnings = FALSE)

# Load data - data_management_3_main_harshness
DATA_LW <- readRDS(list_wise_data)

# Standardise all 52 ELA variables - z =(Participant full score - full sample mean)/full sample SD
ela_stand_lw <- scale(DATA_LW[, ela_nodes])

# scaled 0.0-1.0:  (x - min(x)) / (max(x) - min(x)):
ela_scaled_lw <- apply(ela_stand_lw, 2, function(x){(x - min(x)) / (max(x) - min(x))})

############################  Simple Model #####################################

# simple model creates a new variable that is the cumulative z-score sum

# Sum across rows (each person's total)
DATA_LW$ELACumulative <- rowSums(ela_stand_lw)

############################ Subconstruct Model ################################
# 8 subconstructs of early life adversity

DATA_LW$PhysicalNeglect <- rowSums(ela_scaled_lw[, physical_neglect])
DATA_LW$VerbalAbuse <- rowSums(ela_scaled_lw[, verbal_abuse])
DATA_LW$PhysicalAbuse <- rowSums(ela_scaled_lw[, physical_abuse])
DATA_LW$SexualAbuse <- rowSums(ela_scaled_lw[, sexual_abuse])
DATA_LW$IndirectPhysicalViolence <- rowSums(ela_scaled_lw[, indirect_physical_violence])    # extrinsic mortality
DATA_LW$DirectSurvivalThreats <- rowSums(ela_scaled_lw[, direct_survival_threats])          # intrinsic morbidity 
# DATA_LW$IndirectPhysicalViolence <- rowSums(ela_scaled_lw[, extrinsic_mortality])
# DATA_LW$IntrinsicMorbidity <- rowSums(ela_scaled_lw[, intrinsic_morbidity])
DATA_LW$ChildhoodFinance <- as.numeric(ela_scaled_lw[, childhood_financial])
DATA_LW$EmotionalNeglect <- rowSums(ela_scaled_lw[, emotional_neglect]) # already reverse coded



######################### Threat Deprivation Model #############################

# Threat, deprivation model as no sources of unpredictability in the ELA indices

DATA_LW$Deprivation <- rowSums(DATA_LW[, deprivation])
DATA_LW$Threat <- rowSums(DATA_LW[, threat])

################################################################################
# MICE  
################################################################################ 
# MICE_dir holds the imputed datasets (participant data), so it
# sits inside data/. The weighted and unweighted folders hold network results.
MICE_dir <- file.path(data_dir, "MultipleImputation")
MICE_weighted_dir <- file.path(results_dir, "MultipleImputation", "Weighted")
MICE_unweighted_dir <- file.path(results_dir, "MultipleImputation", "Unweighted")
# create the folders if they do not exist yet
dir.create(MICE_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(MICE_weighted_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(MICE_unweighted_dir, recursive = TRUE, showWarnings = FALSE)