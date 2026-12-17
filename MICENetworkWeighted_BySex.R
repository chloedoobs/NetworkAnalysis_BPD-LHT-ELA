################################################################################
#        MICE Imputed Data: Survey Weighted Networks for Men and Women
#
# Estimates the main survey weighted networks separately for men and for
# women, so that their structure can be compared descriptively. The method is
# the same as in MICENetworkWeighted_Adjusted.R, applied to each sex in turn,
# with age adjusted within each sex.
#
# Method (for each sex, each ELA model)
#   1. Survey weighted Pearson correlation matrix, including age, in each of
#      the 20 imputed datasets, using only the participants of that sex.
#   2. Age removed with the partial correlation formula.
#   3. EBICglasso network (gamma = 0.5) for each matrix.
#   4. Pooling: each edge is averaged across the 20 imputations.
#   5. Clique percolation, with k and I chosen by grid search.
#   Men and women are plotted with the same node layout, so the two networks
#   can be compared by eye.
#
# Comparison (descriptive, no statistical test)
#   - Community membership of every node in men and in women
#   - Status of age at first sexual intercourse (L_A): overlapping or not
#   - Correlation between the edges of the two networks, and the edges that
#     differ most
#
# Input
#   data/MultipleImputation/DATA_LIST_processed.rds (from MultipleImputation-V2.R)
#
# Output
#   results/MultipleImputation/Weighted_BySex_Adjusted_Age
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

# Variables adjusted for, within each sex
covariate_nodes <- c("Age")

# Output folder, named after the adjustment
out_dir_sex <- file.path(results_dir, "MultipleImputation",
                         paste0("Weighted_BySex_Adjusted_", paste(covariate_nodes, collapse = "_")))
dir.create(out_dir_sex, recursive = TRUE, showWarnings = FALSE)

DATA_LIST <- readRDS(file.path(MICE_dir, "DATA_LIST_processed.rds"))   # 20 imputed datasets

# Sexe is coded 0 = male, 1 = female
sexes <- c(Men = 0, Women = 1)
stopifnot(all(DATA_LIST[[1]]$Sexe %in% sexes))
print(table(Sex = factor(DATA_LIST[[1]]$Sexe, levels = sexes, labels = names(sexes))))

focal_node <- "L_A"   # age at first sexual intercourse

################################################################################
#                Weighted correlation matrices for each sex
# Survey weighted Pearson correlations, including the covariates, for each
# sex, imputed dataset and model.
# Output: cor_matrices_sex[[sex]][[i]][[model]]
################################################################################

cor_matrices_sex <- list()
n_sex <- list()   # number of participants of each sex, for EBICglasso

for (sex in names(sexes)) {
  # Participants of this sex in each imputed dataset
  data_sex <- lapply(DATA_LIST, function(DATA_SET) DATA_SET[DATA_SET$Sexe == sexes[[sex]], ])
  n_sex[[sex]] <- nrow(data_sex[[1]])
  cat(sex, ": n =", n_sex[[sex]], "\n")
  
  cor_matrices_sex[[sex]] <- lapply(data_sex, function(DATA_SET) {
    lapply(model_list, function(network_vars) weighted_cor(DATA_SET, c(network_vars, covariate_nodes)))
  })
}

saveRDS(cor_matrices_sex, file.path(out_dir_sex, "weighted_cor_matrices_with_covariates.rds"))
saveRDS(n_sex,            file.path(out_dir_sex, "n_by_sex.rds"))

################################################################################
#                    Remove the effect of the covariates
################################################################################

cor_matrices_sex <- readRDS(file.path(out_dir_sex, "weighted_cor_matrices_with_covariates.rds"))

adjusted_cor_matrices_sex <- lapply(cor_matrices_sex, function(sex_matrices) {
  lapply(sex_matrices, function(dataset_matrices) {
    mapply(function(R, network_vars) {
      R_adj <- partial_out_covariates(R, covariate_nodes)
      stopifnot(identical(colnames(R_adj), network_vars))   # same nodes, same order
      R_adj
    }, dataset_matrices, model_list, SIMPLIFY = FALSE)
  })
})

saveRDS(adjusted_cor_matrices_sex, file.path(out_dir_sex, "weighted_cor_matrices_adjusted.rds"))

################################################################################
#              Network estimation and pooling across imputations
# EBICglasso (gamma = 0.5) on each adjusted matrix, with n the number of
# participants of that sex. Each edge is then averaged across the 20
# imputations (Rubin's rules point estimate).
# Output: pooled_networks_sex[[sex]][[model]]
#         pooled_edge_tables_sex[[sex]][[model]]
################################################################################

adjusted_cor_matrices_sex <- readRDS(file.path(out_dir_sex, "weighted_cor_matrices_adjusted.rds"))
n_sex <- readRDS(file.path(out_dir_sex, "n_by_sex.rds"))

pooled_networks_sex    <- list()
pooled_edge_tables_sex <- list()

for (sex in names(sexes)) {
  for (model_name in names(model_list)) {
    network_vars <- model_list[[model_name]]
    
    # Estimate the network in each imputed dataset
    edge_vecs <- lapply(adjusted_cor_matrices_sex[[sex]], function(dataset_matrices) {
      net <- EBICglasso(S = dataset_matrices[[model_name]], n = n_sex[[sex]], gamma = 0.5)
      extract_edge_vector(net)
    })
    
    # Pool the edge estimates across imputations
    rubin_res <- rubin_pool_vector(edge_vecs)
    
    pooled_edge_tables_sex[[sex]][[model_name]] <- data.frame(
      edge        = edge_labels_for(network_vars),
      estimate    = rubin_res$qbar,
      between_var = rubin_res$B
    )
    pooled_networks_sex[[sex]][[model_name]] <- reconstruct_adj_from_vector(rubin_res$qbar, network_vars, model_name)
  }
}

saveRDS(pooled_networks_sex,    file.path(out_dir_sex, "pooled_networks.rds"))
saveRDS(pooled_edge_tables_sex, file.path(out_dir_sex, "pooled_edge_tables.rds"))

################################################################################
#                              Network plots
# Nodes coloured by domain. Men and women share one layout per model, based on
# the average of the two networks, so they can be compared by eye. The
# layouts are saved for the community plots.
################################################################################

pooled_networks_sex <- readRDS(file.path(out_dir_sex, "pooled_networks.rds"))

layouts_sex <- list()

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)
  
  set.seed(123)
  layouts_sex[[model_name]] <- make_layout((pooled_networks_sex$Men[[model_name]] +
                                              pooled_networks_sex$Women[[model_name]]) / 2,
                                           info$labels)
  
  for (sex in names(sexes)) {
    draw_network(pooled_networks_sex[[sex]][[model_name]], info,
                 L            = layouts_sex[[model_name]],
                 node_colours = info$colors,
                 title_text   = paste0("MICE Weighted Network: ", display_label, " (", sex, ")"),
                 key_title    = "Domain",
                 key_labels   = c("BPD", "Life History Theory", "Early Life Adversity"),
                 key_fills    = unname(domain_colours[c("BPD", "LHT", "ELA")]),
                 file = file.path(out_dir_sex, paste0("network_", display_label, "_", sex, ".pdf")))
  }
}

saveRDS(layouts_sex, file.path(out_dir_sex, "layouts.rds"))

################################################################################
#                 Clique percolation community detection
# Weighted clique percolation on each pooled network; negative edges are
# treated as positive (absolute values). Clique size k and intensity threshold
# I are chosen by grid search (k = 3 to 6, I = 0.10 to 0.50), selecting the
# combination with the highest fuzzy modularity (Santiago et al., 2024).
# Nodes may belong to more than one community.
################################################################################

pooled_networks_sex <- readRDS(file.path(out_dir_sex, "pooled_networks.rds"))

cp_list_sex      <- list()   # cp_list_sex[[sex]][[model]]
cp_label_sex     <- list()   # maps cpAlgorithm labels back to node codes
communities_sex  <- list()   # node community tables
focal_status_sex <- list()   # status of L_A in each sex and model

for (sex in names(sexes)) {
  for (model_name in names(model_list)) {
    display_label <- display_names[[model_name]]
    info <- get_node_info(model_name)
    
    # Short labelled copy of the pooled matrix, to avoid truncation inside cpAlgorithm
    mat_labelled <- pooled_networks_sex[[sex]][[model_name]]
    dimnames(mat_labelled) <- list(info$labels, info$labels)
    
    # Parameter tuning: each combination of k and I, scored by fuzzy modularity
    thresh <- cpThreshold(mat_labelled,
                          method    = "weighted",
                          k.range   = 3:6,
                          I.range   = seq(0.1, 0.5, by = 0.05),
                          threshold = "fuzzymod")
    best <- thresh[which.max(thresh$FuzzyMod), ]
    cat("\nChosen parameters for", model_name, sex, ": k =", best$k, ", I =", best$Intensity, "\n")
    
    # Run the clique percolation with the chosen k and I
    cp <- cpAlgorithm(mat_labelled, method = "weighted", k = best$k, I = best$Intensity)
    cp_list_sex[[sex]][[model_name]] <- cp
    
    # Mapping: cpAlgorithm labels to the short node codes (qgraph shortens some
    # labels inside cpAlgorithm, e.g. E_EN becomes E_E)
    all_cp_numbers <- unique(c(unlist(cp$list.of.communities.numbers), cp$isolated.nodes.numbers))
    all_cp_labels  <- unique(c(unlist(cp$list.of.communities.labels), cp$isolated.nodes.labels))
    label_map <- setNames(info$labels[all_cp_numbers], all_cp_labels)
    cp_label_sex[[sex]][[model_name]] <- label_map
    
    # Node communities, overlapping nodes list several communities
    membership <- data.frame(
      node      = unname(label_map[unlist(cp$list.of.communities.labels)]),
      community = rep(seq_along(cp$list.of.communities.labels),
                      lengths(cp$list.of.communities.labels))
    )
    node_overlap <- aggregate(community ~ node, membership,
                              function(x) paste(sort(unique(x)), collapse = ", "))
    isolated_codes <- unname(label_map[cp$isolated.nodes.labels])
    isolated <- data.frame(node = isolated_codes, community = rep(NA_character_, length(isolated_codes)))
    communities_sex[[sex]][[model_name]] <- rbind(node_overlap, isolated)
    
    # Status of L_A: the communities it belongs to and the nodes it is grouped with
    in_comm <- which(sapply(cp$list.of.communities.labels, function(comm) focal_node %in% comm))
    focal_status_sex[[paste(model_name, sex)]] <- data.frame(
      model            = display_label,
      sex              = sex,
      k                = best$k,
      I                = best$Intensity,
      n_communities    = length(cp$list.of.communities.labels),
      L_A_memberships  = length(in_comm),
      L_A_overlapping  = length(in_comm) > 1,
      L_A_grouped_with = paste(sapply(in_comm, function(c) {
        members <- cp$list.of.communities.labels[[c]]
        paste(members[members != focal_node], collapse = ", ")
      }), collapse = " | ")
    )
  }
}

focal_status_sex <- do.call(rbind, focal_status_sex)
print(focal_status_sex, row.names = FALSE)

saveRDS(cp_list_sex,     file.path(out_dir_sex, "cp_list.rds"))
saveRDS(cp_label_sex,    file.path(out_dir_sex, "cp_label_map.rds"))
saveRDS(communities_sex, file.path(out_dir_sex, "communities.rds"))
write.csv(focal_status_sex, file.path(out_dir_sex, "focal_node_status_by_sex.csv"), row.names = FALSE)

################################################################################
#                        Clique percolation plots
# Nodes coloured by community; overlapping nodes dark grey, isolated nodes
# light grey. Same layout as the network plots.
################################################################################

pooled_networks_sex <- readRDS(file.path(out_dir_sex, "pooled_networks.rds"))
layouts_sex         <- readRDS(file.path(out_dir_sex, "layouts.rds"))
cp_list_sex         <- readRDS(file.path(out_dir_sex, "cp_list.rds"))
cp_label_sex        <- readRDS(file.path(out_dir_sex, "cp_label_map.rds"))

for (sex in names(sexes)) {
  for (model_name in names(model_list)) {
    display_label <- display_names[[model_name]]
    info <- get_node_info(model_name)
    cp   <- cp_list_sex[[sex]][[model_name]]
    
    # Colour each node by its community
    node_cols <- setNames(rep("grey90", length(info$labels)), info$labels)
    
    for (comm_idx in seq_along(cp$list.of.communities.labels)) {
      for (node in cp$list.of.communities.labels[[comm_idx]]) {
        node_code <- cp_label_sex[[sex]][[model_name]][[node]]
        
        if (node_cols[node_code] == "grey90") {
          node_cols[node_code] <- pal[comm_idx]
        } else {
          node_cols[node_code] <- "grey60"
        }
      }
    }
    
    n_comm <- length(cp$list.of.communities.labels)
    draw_network(pooled_networks_sex[[sex]][[model_name]], info,
                 L            = layouts_sex[[model_name]],
                 node_colours = node_cols,
                 title_text   = paste0("MICE Weighted Clique Percolation Network: ", display_label, " (", sex, ")"),
                 key_title    = "Communities",
                 key_labels   = c(paste("Community", seq_len(n_comm)), "Overlapping", "Isolated"),
                 key_fills    = c(pal[seq_len(n_comm)], "grey60", "grey90"),
                 label_colour = "black",
                 file = file.path(out_dir_sex, paste0("communities_", display_label, "_", sex, ".pdf")))
  }
}

################################################################################
#                     Comparison of men and women
# Descriptive only. Community numbers are arbitrary, so compare which nodes
# are grouped together, not the numbers themselves.
################################################################################

pooled_edge_tables_sex <- readRDS(file.path(out_dir_sex, "pooled_edge_tables.rds"))
communities_sex        <- readRDS(file.path(out_dir_sex, "communities.rds"))

edge_summaries_sex <- list()

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  
  # Community membership side by side
  community_comparison <- merge(communities_sex$Men[[model_name]], communities_sex$Women[[model_name]],
                                by = "node", suffixes = c("_men", "_women"), all = TRUE)
  write.csv(community_comparison,
            file.path(out_dir_sex, paste0("community_comparison_", model_name, ".csv")), row.names = FALSE)
  
  # Edge comparison, ordered by the largest difference
  men   <- pooled_edge_tables_sex$Men[[model_name]]
  women <- pooled_edge_tables_sex$Women[[model_name]]
  stopifnot(identical(men$edge, women$edge))
  
  edge_comparison <- data.frame(edge       = men$edge,
                                men        = men$estimate,
                                women      = women$estimate,
                                difference = women$estimate - men$estimate)
  edge_comparison <- edge_comparison[order(-abs(edge_comparison$difference)), ]
  write.csv(edge_comparison,
            file.path(out_dir_sex, paste0("edge_comparison_", model_name, ".csv")), row.names = FALSE)
  
  edge_summaries_sex[[model_name]] <- data.frame(
    model              = display_label,
    edge_correlation   = round(cor(edge_comparison$men, edge_comparison$women), 3),
    largest_difference = round(max(abs(edge_comparison$difference)), 3),
    edges_men_only     = sum(edge_comparison$men != 0 & edge_comparison$women == 0),
    edges_women_only   = sum(edge_comparison$men == 0 & edge_comparison$women != 0)
  )
}

edge_summaries_sex <- do.call(rbind, edge_summaries_sex)
print(edge_summaries_sex, row.names = FALSE)
write.csv(edge_summaries_sex, file.path(out_dir_sex, "edge_comparison_summary.csv"), row.names = FALSE)