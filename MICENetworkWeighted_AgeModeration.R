################################################################################
#        MICE Imputed Data: Age as a Moderator of Reproductive and Somatic Links
#
# Tests whether the links between reproductive and somatic (maintenance) life
# history indicators change with age, separately for men and women, using a
# moderated network model (Haslbeck, Borsboom & Waldorp, 2021; mgm package).
#
# Model (for each sex, Deprivation-Threat model)
#   - Nodes: the 18 network nodes of the main analysis plus age, so every
#     link is adjusted for age.
#   - Age moderates only the 12 links between the reproductive nodes
#     (age at first intercourse, number of children, number of marriages,
#     venereal diagnosis) and the somatic nodes (BMI, metabolic disorder,
#     physical health).
#   - All variables are treated as continuous, as in the main networks.
#   - Lasso regularisation with the EBIC (gamma = 0.5) and the AND rule.
#   - Survey weights are used as observation weights. mgm rescales the weights
#     so that the largest is 1, which lowers the sample size used by the EBIC
#     (printed below) and makes the model more conservative.
#   - Estimated in each of the 20 imputed datasets, then pooled: the mean
#     estimate, and the number of imputations in which it is nonzero.
#   - mgm edges are averaged regression weights on standardised variables, so
#     they are on a different scale from the partial correlations of the main
#     networks: compare their direction and change with age, not their size.
#
# Input
#   data/MultipleImputation/DATA_LIST_processed.rds (from MultipleImputation-V2.R)
#
# Output
#   results/MultipleImputation/Weighted_BySex_AgeModeration
#   moderation effects, each link at a range of ages, and a plot of the links
#   across age.
#
# Run the Setup section first. Every later section loads what it needs from
# the output folder, so each one can then be run on its own.
################################################################################

################################################################################
#                                   Setup
################################################################################

library(here)
source(here("NetworkModelSetup.R"))   # packages, folders, variable lists, helper functions

out_dir_mod <- file.path(results_dir, "MultipleImputation", "Weighted_BySex_AgeModeration")
dir.create(out_dir_mod, recursive = TRUE, showWarnings = FALSE)

DATA_LIST <- readRDS(file.path(MICE_dir, "DATA_LIST_processed.rds"))   # 20 imputed datasets

# Sexe is coded 0 = male, 1 = female
sexes <- c(Men = 0, Women = 1)
stopifnot(all(DATA_LIST[[1]]$Sexe %in% sexes))

# Nodes: Deprivation-Threat network plus age (age is the last node)
mod_vars <- c(model_list[["depthreat"]], "Age")
age_col  <- length(mod_vars)

# Reproductive and somatic nodes whose links are moderated by age
repro_vars <- c("FirstSexualIntercourseAge", "NumberChildren", "NumberMarriages", "VenerealDiag")
soma_vars  <- c("BMI", "MetabolicDis", "PhysicalHealthFunctioningSF12V2R")

# One row per moderated link: reproductive node, somatic node, age
links <- expand.grid(repro = repro_vars, soma = soma_vars, stringsAsFactors = FALSE)
mod_matrix <- cbind(match(links$repro, mod_vars), match(links$soma, mod_vars), age_col)
links$link <- paste(lht_labels[match(links$repro, lht_nodes)],
                    lht_labels[match(links$soma,  lht_nodes)], sep = " - ")

# Ages at which each link is reported and plotted
age_grid <- seq(25, 85, by = 5)
stopifnot(min(age_grid) >= min(DATA_LIST[[1]]$Age), max(age_grid) <= max(DATA_LIST[[1]]$Age))

# Moderation effect of each link in one mgm model (0 if not selected)
get_moderation <- function(fit, mod_matrix) {
  out <- rep(0, nrow(mod_matrix))
  ind <- fit$interactions$indicator[[2]]
  if (length(ind) > 0) {
    ind <- matrix(ind, ncol = 3)
    est <- unlist(fit$interactions$weightsAgg[[2]]) * unlist(fit$interactions$signs[[2]])
    for (m in seq_len(nrow(mod_matrix))) {
      hit <- which(apply(ind, 1, function(r) setequal(r, mod_matrix[m, ])))
      if (length(hit) == 1) out[m] <- est[hit]
    }
  }
  out
}

# Each link at one age: the model is conditioned on that age. mgm scales every
# variable (mean 0, SD 1), so the age is given on that scale.
get_links_at_age <- function(fit, age, age_values, mod_matrix) {
  z  <- (age - mean(age_values)) / sd(age_values)
  cf <- condition(fit, values = setNames(list(z), as.character(age_col)))
  sapply(seq_len(nrow(mod_matrix)), function(m) {
    r <- mod_matrix[m, 1]; s <- mod_matrix[m, 2]
    if (cf$pairwise$wadj[r, s] == 0) 0 else cf$pairwise$wadj[r, s] * cf$pairwise$signs[r, s]
  })
}

################################################################################
#              Moderated network in each imputed dataset
# Output: results_mod[[sex]][[i]] with the moderation effects and the links at
#         each age of age_grid, for imputed dataset i
################################################################################

results_mod <- list()

for (sex in names(sexes)) {
  results_mod[[sex]] <- lapply(seq_along(DATA_LIST), function(i) {
    DATA_SET <- DATA_LIST[[i]][DATA_LIST[[i]]$Sexe == sexes[[sex]], ]
    if (i == 1) cat(sex, ": n =", nrow(DATA_SET),
                    "| sample size used by the EBIC after mgm rescales the weights =",
                    round(sum(DATA_SET$Weight) / max(DATA_SET$Weight)), "\n")

    fit <- mgm(data       = as.matrix(DATA_SET[, mod_vars]),
               type       = rep("g", length(mod_vars)),
               level      = rep(1, length(mod_vars)),
               lambdaSel  = "EBIC",
               lambdaGam  = 0.5,
               ruleReg    = "AND",
               moderators = mod_matrix,
               weights    = DATA_SET$Weight,
               scale      = TRUE,
               pbar       = FALSE,
               signInfo   = FALSE)

    list(moderation = get_moderation(fit, mod_matrix),
         links_by_age = sapply(age_grid, function(a) get_links_at_age(fit, a, DATA_SET$Age, mod_matrix)))
  })
  cat("Finished:", sex, "\n")
}

saveRDS(results_mod, file.path(out_dir_mod, "results_by_imputation.rds"))

################################################################################
#                       Pooling across imputations
# Regularised estimates have no standard errors, so each estimate is pooled as
# its mean across the 20 imputations (Rubin's rules point estimate), with the
# number of imputations in which it was selected (nonzero).
################################################################################

results_mod <- readRDS(file.path(out_dir_mod, "results_by_imputation.rds"))

moderation_table <- do.call(rbind, lapply(names(sexes), function(sex) {
  est <- sapply(results_mod[[sex]], function(r) r$moderation)   # links x imputations
  data.frame(sex                  = sex,
             link                 = links$link,
             age_moderation       = round(rowMeans(est), 3),
             imputations_selected = rowSums(est != 0))
}))

links_by_age <- do.call(rbind, lapply(names(sexes), function(sex) {
  arr <- sapply(results_mod[[sex]], function(r) r$links_by_age, simplify = "array")   # links x ages x imputations
  pooled <- apply(arr, c(1, 2), mean)
  data.frame(sex  = sex,
             link = rep(links$link, times = length(age_grid)),
             soma = rep(links$soma, times = length(age_grid)),
             age  = rep(age_grid, each = nrow(links)),
             edge = round(as.vector(pooled), 3))
}))

print(moderation_table, row.names = FALSE)
write.csv(moderation_table, file.path(out_dir_mod, "age_moderation_effects.csv"), row.names = FALSE)
write.csv(links_by_age,     file.path(out_dir_mod, "links_by_age.csv"),          row.names = FALSE)

################################################################################
#                       Plot: each link across age
################################################################################

links_by_age <- read.csv(file.path(out_dir_mod, "links_by_age.csv"))

p_links <- ggplot(links_by_age, aes(x = age, y = edge, colour = link)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(linewidth = 0.8) +
  facet_grid(soma ~ sex) +
  labs(title  = "Links between reproductive and somatic nodes across age",
       x      = "Age (years)",
       y      = "Edge weight (mgm, pooled across imputations)",
       colour = "Link") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir_mod, "links_by_age.pdf"), p_links, width = 10, height = 8)
