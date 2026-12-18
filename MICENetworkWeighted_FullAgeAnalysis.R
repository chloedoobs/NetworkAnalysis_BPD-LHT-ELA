################################################################################
#                MICE Imputed Data: Does the Network Change with Age?
#
# Tests whether the links of the Deprivation-Threat network change with age,
# separately for men and women, with a focus on the links between
# reproductive and somatic (maintenance) life history indicators.
# Two approaches:
#
# Part A: Moderated network (Haslbeck, Borsboom & Waldorp, 2021; mgm package)
#   - Nodes: the 18 network nodes of the main analysis plus age, so every
#     link is adjusted for age.
#   - Age moderates all 153 links between the 18 network nodes. The 12 links
#     between the reproductive nodes (age at first intercourse, number of
#     children, number of marriages, venereal diagnosis) and the somatic nodes
#     (BMI, metabolic disorder, physical health) are flagged in the tables.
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
# Part B: Age groups
#   - The age at which metabolic disorder starts to rise is read from a plot
#     of the data, and set as the cut point before any network is estimated.
#   - Each sex is split into a younger and an older group at that age, and
#     networks are estimated exactly as in MICENetworkWeighted_BySex.R:
#     weighted correlations, age removed within each group, EBICglasso,
#     pooled across the 20 imputations, clique percolation.
#   - Sensitivity check: the cut point is also moved 5 years earlier and later.
#
# Input
#   data/MultipleImputation/DATA_LIST_processed.rds (from MultipleImputation-V2.R)
#
# Output
#   results/MultipleImputation/Weighted_BySex_AgeAnalysis
#
# Run the Setup section first. Every later section loads what it needs from
# the output folder, so each one can then be run on its own.
################################################################################

################################################################################
#                                   Setup
################################################################################

library(here)
source(here("NetworkModelSetup.R"))   # packages, folders, variable lists, helper functions
library(CliquePercolation)

out_dir_age <- file.path(results_dir, "MultipleImputation", "Weighted_BySex_FullAgeAnalysis")
dir.create(out_dir_age, recursive = TRUE, showWarnings = FALSE)

DATA_LIST <- readRDS(file.path(MICE_dir, "DATA_LIST_processed.rds"))   # 20 imputed datasets

# Sexe is coded 0 = male, 1 = female
sexes <- c(Men = 0, Women = 1)
stopifnot(all(DATA_LIST[[1]]$Sexe %in% sexes))

# Deprivation-Threat network nodes and their short codes
dt_vars <- model_list[["depthreat"]]
info_dt <- get_node_info("depthreat")
focal_node <- "L_A"   # age at first sexual intercourse

# Reproductive and somatic nodes whose links are examined
repro_vars <- c("FirstSexualIntercourseAge", "NumberChildren", "NumberMarriages", "VenerealDiag")
soma_vars  <- c("BMI", "MetabolicDis", "PhysicalHealthFunctioningSF12V2R")

# One row per reproductive and somatic link
links <- expand.grid(repro = repro_vars, soma = soma_vars, stringsAsFactors = FALSE)
links$link <- paste(lht_labels[match(links$repro, lht_nodes)],
                    lht_labels[match(links$soma,  lht_nodes)], sep = " - ")

################################################################################
#                     PART A: AGE AS A MODERATOR (mgm)
################################################################################

################################################################################
#                Part A Setup: model nodes and moderated links
################################################################################

# The model contains the 18 network nodes plus age. Age is the last column.
mod_vars <- c(dt_vars, "Age")
age_col  <- length(mod_vars)   # column number of age (19)

# Every pair of the 18 network nodes, one row per pair (153 pairs)
node_pairs <- t(combn(length(dt_vars), 2))
n_links    <- nrow(node_pairs)

# Tell mgm that age may change every pair.
# Each row holds three column numbers, node 1, node 2 and age.
mod_matrix <- cbind(node_pairs, age_col)

# A text key for each row (for example "10-14-19"), used to find the links mgm selects
mod_keys <- apply(mod_matrix, 1, function(row) paste(sort(row), collapse = "-"))

# Readable name for each link, for example "L_NC - L_B"
link_names <- paste(info_dt$labels[node_pairs[, 1]],
                    info_dt$labels[node_pairs[, 2]], sep = " - ")

# TRUE for the 12 links between a reproductive node and a somatic node
node_1 <- dt_vars[node_pairs[, 1]]
node_2 <- dt_vars[node_pairs[, 2]]
is_repro_soma <- (node_1 %in% repro_vars & node_2 %in% soma_vars) |
  (node_1 %in% soma_vars  & node_2 %in% repro_vars)

# Ages at which each link is reported and plotted (25, 30, ..., 85)
age_grid <- seq(25, 85, by = 5)
stopifnot(min(age_grid) >= min(DATA_LIST[[1]]$Age), max(age_grid) <= max(DATA_LIST[[1]]$Age))

n_imp <- length(DATA_LIST)   # number of imputed datasets (20)

################################################################################
#              A1. Moderated network in each imputed dataset
# For each sex and each imputed dataset, this saves
#   - the age moderation effect of every link (0 if not selected)
#   - the strength of every link at each age of age_grid
################################################################################

mod_effects  <- list()   # one table per sex, links x imputations
edges_by_age <- list()   # one table per sex, links x ages x imputations

for (sex in names(sexes)) {
  
  # Empty tables, filled with zeros, to store the results
  mod_effects[[sex]]  <- matrix(0, nrow = n_links, ncol = n_imp)
  edges_by_age[[sex]] <- array(0, dim = c(n_links, length(age_grid), n_imp))
  
  for (i in 1:n_imp) {
    
    # Keep only the participants of this sex
    d <- DATA_LIST[[i]]
    d <- d[d$Sexe == sexes[[sex]], ]
    
    # Sample sizes, printed once per sex for the methods section.
    # mgm rescales the weights so that the largest is 1, which lowers the
    # sample size used by the EBIC.
    if (i == 1) cat(sex, ": n =", nrow(d),
                    "| sample size used by the EBIC =", round(sum(d$Weight) / max(d$Weight)), "\n")
    cat(sex, "imputation", i, "of", n_imp, "\n")
    
    # Fit the moderated network
    fit <- mgm(data       = as.matrix(d[, mod_vars]),
               type       = rep("g", length(mod_vars)),   # all variables continuous
               level      = rep(1, length(mod_vars)),
               lambdaSel  = "EBIC",
               lambdaGam  = 0.5,
               ruleReg    = "AND",
               moderators = mod_matrix,
               weights    = d$Weight,
               scale      = TRUE,                         # every variable given mean 0 and SD 1
               pbar       = FALSE,
               signInfo   = FALSE)
    
    # Step 1. Save the age moderation effects.
    # mgm lists each selected effect as a row of three column numbers.
    found <- fit$interactions$indicator[[2]]
    if (length(found) > 0) {
      found <- matrix(found, ncol = 3)
      sizes <- unlist(fit$interactions$weightsAgg[[2]]) * unlist(fit$interactions$signs[[2]])
      for (k in 1:nrow(found)) {
        m <- match(paste(sort(found[k, ]), collapse = "-"), mod_keys)   # which link it is
        mod_effects[[sex]][m, i] <- sizes[k]
      }
    }
    
    # Step 2. Save the strength of every link at each age.
    # mgm scaled age, so each age is converted to the same scale first.
    for (a in 1:length(age_grid)) {
      age_scaled <- (age_grid[a] - mean(d$Age)) / sd(d$Age)
      age_value  <- list(age_scaled)
      names(age_value) <- as.character(age_col)
      
      net <- condition(fit, values = age_value)   # the network at this age
      
      strength <- net$pairwise$wadj[node_pairs]    # one value per link
      sign     <- net$pairwise$signs[node_pairs]
      edges_by_age[[sex]][, a, i] <- ifelse(strength == 0, 0, strength * sign)
    }
  }
  cat("Finished:", sex, "\n")
}

results_by_imp <- list(mod_effects = mod_effects, edges_by_age = edges_by_age)

saveRDS(results_by_imp,
        file.path(out_dir_age, "A_results_by_imputation.rds"))

# Age moderation effect of every link in each imputation (0 = not selected) 
mod_by_imp <- NULL
for (sex in names(sexes)) {
  tab <- data.frame(sex = sex, link = link_names, results_by_imp$mod_effects[[sex]])
  names(tab)[-(1:2)] <- paste0("imp_", 1:n_imp)
  mod_by_imp <- rbind(mod_by_imp, tab)
}
write.csv(mod_by_imp, file.path(out_dir_age, "A_results_by_imputation.csv"), row.names = FALSE)
################################################################################
#                    A2. Pooling across imputations
# Regularised estimates have no standard errors, so each estimate is pooled as
# its mean across the 20 imputations (Rubin's rules point estimate), with the
# number of imputations in which it was selected (nonzero).
################################################################################

results_A <- readRDS(file.path(out_dir_age, "A_results_by_imputation.rds"))

moderation_table <- NULL
links_by_age     <- NULL

for (sex in names(sexes)) {
  
  # One row per link
  effects <- results_A$mod_effects[[sex]]
  moderation_table <- rbind(moderation_table, data.frame(
    sex                  = sex,
    link                 = link_names,
    repro_soma           = is_repro_soma,
    age_moderation       = round(rowMeans(effects), 3),
    imputations_selected = rowSums(effects != 0)))
  
  # One row per link and age
  pooled <- apply(results_A$edges_by_age[[sex]], c(1, 2), mean)   # links x ages
  links_by_age <- rbind(links_by_age, data.frame(
    sex        = sex,
    link       = rep(link_names, times = length(age_grid)),
    repro_soma = rep(is_repro_soma, times = length(age_grid)),
    age        = rep(age_grid, each = n_links),
    edge       = round(as.vector(pooled), 3)))
}

write.csv(moderation_table, file.path(out_dir_age, "A_age_moderation_effects.csv"), row.names = FALSE)
write.csv(links_by_age,     file.path(out_dir_age, "A_links_by_age.csv"),          row.names = FALSE)

# Links moderated by age in at least one imputation (the full table is in the csv)
moderated <- moderation_table[moderation_table$imputations_selected > 0, ]
moderated <- moderated[order(-moderated$imputations_selected), ]
cat("Links moderated by age in at least one imputation:", nrow(moderated), "of", nrow(moderation_table), "\n")
print(moderated, row.names = FALSE)

# The 12 reproductive and somatic links
print(moderation_table[moderation_table$repro_soma, ], row.names = FALSE)

################################################################################
#                    A3. Plot: links across age
# Plots every link moderated by age in at least one imputation, for each sex.
# A flat line means the link does not change with age.
################################################################################

moderation_table <- read.csv(file.path(out_dir_age, "A_age_moderation_effects.csv"))
links_by_age     <- read.csv(file.path(out_dir_age, "A_links_by_age.csv"))

moderated_links <- unique(moderation_table$link[moderation_table$imputations_selected > 0])

if (length(moderated_links) == 0) {
  cat("No link was moderated by age in any imputation, so there is nothing to plot.\n")
} else {
  p_links <- ggplot(links_by_age[links_by_age$link %in% moderated_links, ],
                    aes(x = age, y = edge, colour = link)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_line(linewidth = 0.8) +
    facet_wrap(~ sex) +
    labs(title  = "Links moderated by age",
         x      = "Age (years)",
         y      = "Edge weight (mgm, pooled across imputations)",
         colour = "Link") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"))
  
  ggsave(file.path(out_dir_age, "A_links_by_age.pdf"), p_links, width = 10, height = 6)
}

################################################################################
#                         PART B: AGE GROUPS
################################################################################

################################################################################
#         B1. Where does metabolic disorder start to rise with age?
# Survey weighted mean of metabolic disorder and BMI at each year of age, for
# men and women, averaged across the 20 imputations. Look at the plot and
# choose the cut point in B2 BEFORE running any age group network.
################################################################################

ages <- sort(unique(floor(DATA_LIST[[1]]$Age)))

somatic_by_age <- do.call(rbind, lapply(names(sexes), function(sex) {
  do.call(rbind, lapply(c("MetabolicDis", "BMI"), function(v) {
    per_imp <- sapply(DATA_LIST, function(d) {
      d <- d[d$Sexe == sexes[[sex]], ]
      sapply(ages, function(a) {
        idx <- floor(d$Age) == a
        if (any(idx)) weighted.mean(d[[v]][idx], d$Weight[idx]) else NA
      })
    })   # ages x imputations
    data.frame(sex = sex, variable = v, age = ages,
               n = sapply(ages, function(a) sum(floor(DATA_LIST[[1]]$Age[DATA_LIST[[1]]$Sexe == sexes[[sex]]]) == a)),
               weighted_mean = rowMeans(per_imp))
  }))
}))

write.csv(somatic_by_age, file.path(out_dir_age, "B1_somatic_by_age.csv"), row.names = FALSE)

p_somatic <- ggplot(somatic_by_age, aes(x = age, y = weighted_mean, colour = sex)) +
  geom_point(aes(size = n), alpha = 0.4) +
  geom_smooth(aes(weight = n), method = "loess", span = 0.3, se = FALSE) +
  facet_wrap(~ variable, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = seq(20, 100, by = 5)) +
  labs(title = "Metabolic disorder and BMI by age",
       subtitle = "Survey weighted mean at each year of age, averaged across imputations",
       x = "Age (years)", y = "Weighted mean", colour = "Sex", size = "n") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir_age, "B1_somatic_by_age.pdf"), p_somatic, width = 10, height = 8)

################################################################################
#              B2. Age group networks for each sex and cut point
# Set the cut point chosen from the B1 plot. Participants younger than the cut
# form the younger group, the rest the older group. Age is removed within each
# group, as it still varies inside each group.
# Output: group_networks[[shift]][[sex]][[group]]
################################################################################

# Settings: the cut point read from the B1 plot (the same age for both sexes, or one each)
age_cut    <- c(Men = 40, Women = 40)   # check B1 graph
cut_shifts <- c(-5, 0, 5)               # sensitivity check: cut moved 5 years earlier and later
stopifnot(!anyNA(age_cut))

group_networks <- list()

for (shift in cut_shifts) {
  shift_name <- sprintf("shift_%+d", shift)
  
  for (sex in names(sexes)) {
    cut <- age_cut[[sex]] + shift
    
    for (group in c("Younger", "Older")) {
      
      # Estimate the network in each imputed dataset
      nets <- lapply(DATA_LIST, function(DATA_SET) {
        DATA_SET <- DATA_SET[DATA_SET$Sexe == sexes[[sex]], ]
        DATA_SET <- if (group == "Younger") DATA_SET[DATA_SET$Age < cut, ] else DATA_SET[DATA_SET$Age >= cut, ]
        R_adj <- partial_out_covariates(weighted_cor(DATA_SET, c(dt_vars, "Age")), "Age")
        stopifnot(identical(colnames(R_adj), dt_vars))
        list(edges = extract_edge_vector(EBICglasso(S = R_adj, n = nrow(DATA_SET), gamma = 0.5)),
             n     = nrow(DATA_SET))
      })
      
      # Pool the edge estimates across imputations
      rubin_res <- rubin_pool_vector(lapply(nets, function(net) net$edges))
      
      group_networks[[shift_name]][[sex]][[group]] <- list(
        cut         = cut,
        label       = if (group == "Younger") paste("under", cut) else paste(cut, "and over"),
        n           = nets[[1]]$n,
        edge_table  = data.frame(edge        = edge_labels_for(dt_vars),
                                 estimate    = rubin_res$qbar,
                                 between_var = rubin_res$B),
        network     = reconstruct_adj_from_vector(rubin_res$qbar, dt_vars, paste(sex, group, cut))
      )
    }
  }
}

# Number of participants in each group
group_sizes <- do.call(rbind, lapply(names(group_networks), function(s) {
  do.call(rbind, lapply(names(sexes), function(sex) {
    do.call(rbind, lapply(c("Younger", "Older"), function(group) {
      g <- group_networks[[s]][[sex]][[group]]
      data.frame(shift = s, sex = sex, group = group, ages = g$label, n = g$n)
    }))
  }))
}))
print(group_sizes, row.names = FALSE)

saveRDS(group_networks, file.path(out_dir_age, "B_group_networks.rds"))
write.csv(group_sizes, file.path(out_dir_age, "B2_group_sizes.csv"), row.names = FALSE)

################################################################################
#        B3. Reproductive and somatic links in the younger and older groups
################################################################################

group_networks <- readRDS(file.path(out_dir_age, "B_group_networks.rds"))

link_edges <- paste(links$repro, links$soma, sep = "__")   # same order as edge_labels_for
stopifnot(all(link_edges %in% group_networks[[1]][[1]][[1]]$edge_table$edge))

group_link_table <- do.call(rbind, lapply(names(group_networks), function(s) {
  do.call(rbind, lapply(names(sexes), function(sex) {
    younger <- group_networks[[s]][[sex]]$Younger
    older   <- group_networks[[s]][[sex]]$Older
    data.frame(shift      = s,
               sex        = sex,
               cut        = younger$cut,
               link       = links$link,
               younger    = round(younger$edge_table$estimate[match(link_edges, younger$edge_table$edge)], 3),
               older      = round(older$edge_table$estimate[match(link_edges, older$edge_table$edge)], 3),
               difference = round(older$edge_table$estimate[match(link_edges, older$edge_table$edge)] -
                                    younger$edge_table$estimate[match(link_edges, younger$edge_table$edge)], 3))
  }))
}))

print(group_link_table[group_link_table$shift == "shift_+0", ], row.names = FALSE)
write.csv(group_link_table, file.path(out_dir_age, "B3_links_by_age_group.csv"), row.names = FALSE)

################################################################################
#                 B4. Clique percolation community detection
# Weighted clique percolation on each pooled network; negative edges are
# treated as positive (absolute values). Clique size k and intensity threshold
# I are chosen by grid search (k = 3 to 6, I = 0.10 to 0.50), selecting the
# combination with the highest fuzzy modularity (Santiago et al., 2024).
# Node codes are taken from the node numbers, because qgraph shortens some
# labels inside cpAlgorithm.
################################################################################

group_networks <- readRDS(file.path(out_dir_age, "B_group_networks.rds"))

cp_groups        <- list()   # cp_groups[[shift]][[sex]][[group]]
communities_age  <- list()   # node community tables
focal_status_age <- list()   # status of L_A in each group

for (s in names(group_networks)) {
  for (sex in names(sexes)) {
    for (group in c("Younger", "Older")) {
      g <- group_networks[[s]][[sex]][[group]]
      
      # Copy of the pooled matrix labelled with the short node codes
      mat_labelled <- g$network
      dimnames(mat_labelled) <- list(info_dt$labels, info_dt$labels)
      
      # Parameter tuning: each combination of k and I, scored by fuzzy modularity
      thresh <- cpThreshold(mat_labelled,
                            method    = "weighted",
                            k.range   = 3:6,
                            I.range   = seq(0.1, 0.5, by = 0.05),
                            threshold = "fuzzymod")
      best <- thresh[which.max(thresh$FuzzyMod), ]
      
      # Run the clique percolation with the chosen k and I
      cp <- cpAlgorithm(mat_labelled, method = "weighted", k = best$k, I = best$Intensity)
      cp_groups[[s]][[sex]][[group]] <- cp
      
      # Node communities, overlapping nodes list several communities
      comm_codes <- lapply(cp$list.of.communities.numbers, function(nums) info_dt$labels[nums])
      membership <- data.frame(node      = unlist(comm_codes),
                               community = rep(seq_along(comm_codes), lengths(comm_codes)))
      node_overlap <- aggregate(community ~ node, membership,
                                function(x) paste(sort(unique(x)), collapse = ", "))
      isolated_codes <- info_dt$labels[cp$isolated.nodes.numbers]
      isolated <- data.frame(node = isolated_codes, community = rep(NA_character_, length(isolated_codes)))
      communities_age[[s]][[sex]][[group]] <- rbind(node_overlap, isolated)
      
      # Status of L_A: the communities it belongs to and the nodes it is grouped with
      in_comm <- which(sapply(comm_codes, function(comm) focal_node %in% comm))
      focal_status_age[[paste(s, sex, group)]] <- data.frame(
        shift            = s,
        sex              = sex,
        group            = group,
        ages             = g$label,
        k                = best$k,
        I                = best$Intensity,
        n_communities    = length(comm_codes),
        L_A_memberships  = length(in_comm),
        L_A_overlapping  = length(in_comm) > 1,
        L_A_grouped_with = paste(sapply(in_comm, function(c) paste(setdiff(comm_codes[[c]], focal_node), collapse = ", ")),
                                 collapse = " | ")
      )
    }
  }
}

focal_status_age <- do.call(rbind, focal_status_age)
print(focal_status_age, row.names = FALSE)

saveRDS(cp_groups,       file.path(out_dir_age, "B_cp_groups.rds"))
saveRDS(communities_age, file.path(out_dir_age, "B_communities.rds"))
write.csv(focal_status_age, file.path(out_dir_age, "B4_focal_node_status_by_age_group.csv"), row.names = FALSE)

# Community membership of every node in the four groups, one file per cut point
for (s in names(communities_age)) {
  tables <- list(communities_age[[s]]$Men$Younger,   communities_age[[s]]$Men$Older,
                 communities_age[[s]]$Women$Younger, communities_age[[s]]$Women$Older)
  for (t in seq_along(tables)) names(tables[[t]])[2] <- c("men_younger", "men_older", "women_younger", "women_older")[t]
  community_comparison <- Reduce(function(a, b) merge(a, b, by = "node", all = TRUE), tables)
  write.csv(community_comparison, file.path(out_dir_age, paste0("B4_community_comparison_", s, ".csv")), row.names = FALSE)
}

################################################################################
#                    B5. Network and community plots
# The four groups of each cut point share one layout, based on the average of
# their networks, so they can be compared by eye.
################################################################################

group_networks <- readRDS(file.path(out_dir_age, "B_group_networks.rds"))
cp_groups      <- readRDS(file.path(out_dir_age, "B_cp_groups.rds"))

for (s in names(group_networks)) {
  all_nets <- unlist(lapply(group_networks[[s]], function(sx) lapply(sx, function(g) g$network)), recursive = FALSE)
  set.seed(123)
  L <- make_layout(Reduce(`+`, all_nets) / length(all_nets), info_dt$labels)
  
  for (sex in names(sexes)) {
    for (group in c("Younger", "Older")) {
      g  <- group_networks[[s]][[sex]][[group]]
      cp <- cp_groups[[s]][[sex]][[group]]
      file_tag <- paste0(s, "_", sex, "_", group)
      
      # Network coloured by domain
      draw_network(g$network, info_dt,
                   L            = L,
                   node_colours = info_dt$colors,
                   title_text   = paste0("MICE Weighted Network: Deprivation-Threat (", sex, ", ", g$label, ")"),
                   key_title    = "Domain",
                   key_labels   = c("BPD", "Life History Theory", "Early Life Adversity"),
                   key_fills    = unname(domain_colours[c("BPD", "LHT", "ELA")]),
                   file = file.path(out_dir_age, paste0("B5_network_", file_tag, ".pdf")))
      
      # Network coloured by community: overlapping nodes dark grey, isolated light grey
      node_cols <- setNames(rep("grey90", length(info_dt$labels)), info_dt$labels)
      for (comm_idx in seq_along(cp$list.of.communities.numbers)) {
        for (node_code in info_dt$labels[cp$list.of.communities.numbers[[comm_idx]]]) {
          if (node_cols[node_code] == "grey90") {
            node_cols[node_code] <- pal[comm_idx]
          } else {
            node_cols[node_code] <- "grey60"
          }
        }
      }
      
      n_comm <- length(cp$list.of.communities.numbers)
      draw_network(g$network, info_dt,
                   L            = L,
                   node_colours = node_cols,
                   title_text   = paste0("MICE Weighted Clique Percolation Network: Deprivation-Threat (", sex, ", ", g$label, ")"),
                   key_title    = "Communities",
                   key_labels   = c(paste("Community", seq_len(n_comm)), "Overlapping", "Isolated"),
                   key_fills    = c(pal[seq_len(n_comm)], "grey60", "grey90"),
                   label_colour = "black",
                   file = file.path(out_dir_age, paste0("B5_communities_", file_tag, ".pdf")))
    }
  }
  cat("Saved plots:", s, "\n")
}