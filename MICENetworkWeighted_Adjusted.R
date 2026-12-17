################################################################################
#                 MICE Imputed Data: Survey Weighted Networks
#
# Estimates survey weighted regularised partial correlation networks for each
# of the 20 imputed datasets and the three ELA models, pools them across
# imputations, and examines centrality and community structure.
#
# Adjustment
#   The variables in covariate_nodes (age) are adjusted for: weighted
#   correlation matrices are computed including them, and their effect is
#   then removed with the partial correlation formula before the network is
#   estimated. This is equivalent to correlating the residuals of each network
#   variable after a weighted linear regression on the covariates.
#
# Input
#   data/MultipleImputation/DATA_LIST_processed.rds (from MultipleImputation-V2.R)
#
# Output
#   results/MultipleImputation/Weighted_Adjusted_Age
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

# Variables adjusted for
covariate_nodes <- c("Age")

# Output folder, named after the adjustment
out_dir_mice_w <- file.path(results_dir, "MultipleImputation",
                            paste0("Weighted_Adjusted_", paste(covariate_nodes, collapse = "_")))
dir.create(out_dir_mice_w, recursive = TRUE, showWarnings = FALSE)

DATA_LIST <- readRDS(file.path(MICE_dir, "DATA_LIST_processed.rds"))   # 20 imputed datasets

################################################################################
#                      Weighted correlation matrices
# Survey weighted Pearson correlations for each imputed dataset and model,
# including the covariates, computed with cov.wt() and the NESARC final weights.
################################################################################

# Check: cov.wt() gives the same correlations as jtools::svycor() with the full
# survey design, on the first imputed dataset
options(survey.lonely.psu = "adjust")
check_vars   <- c("UnstableRelation", "FirstSexualIntercourseAge", "BMI", "ELACumulative", "Age")
check_design <- svydesign(ids = ~Psu, strata = ~Stratum, weights = ~Weight, data = DATA_LIST[[1]], nest = TRUE)
check_svy    <- jtools::svycor(as.formula(paste("~", paste(check_vars, collapse = " + "))),
                               design = check_design, sig.stats = FALSE)
check_diff   <- max(abs(as.matrix(check_svy$cors)[check_vars, check_vars] -
                        weighted_cor(DATA_LIST[[1]], check_vars)))
cat("Largest difference between cov.wt and svycor:", check_diff, "\n")
stopifnot(check_diff < 1e-6)

cor_matrices_mice_w <- lapply(DATA_LIST, function(DATA_SET) {
  lapply(model_list, function(network_vars) weighted_cor(DATA_SET, c(network_vars, covariate_nodes)))
})

saveRDS(cor_matrices_mice_w, file.path(out_dir_mice_w, "weighted_cor_matrices_with_covariates.rds"))

################################################################################
#                    Remove the effect of the covariates
################################################################################

cor_matrices_mice_w <- readRDS(file.path(out_dir_mice_w, "weighted_cor_matrices_with_covariates.rds"))

adjusted_cor_matrices_mice_w <- lapply(cor_matrices_mice_w, function(dataset_matrices) {
  mapply(function(R, network_vars) {
    R_adj <- partial_out_covariates(R, covariate_nodes)
    stopifnot(identical(colnames(R_adj), network_vars))   # same nodes, same order
    R_adj
  }, dataset_matrices, model_list, SIMPLIFY = FALSE)
})

saveRDS(adjusted_cor_matrices_mice_w, file.path(out_dir_mice_w, "weighted_cor_matrices_adjusted.rds"))

################################################################################
#              Network estimation and pooling across imputations
# EBICglasso (gamma = 0.5) on each adjusted matrix, with n the number of
# participants. Each edge is then averaged across the 20 imputations (Rubin's
# rules point estimate) and its between imputation variance is recorded.
################################################################################

adjusted_cor_matrices_mice_w <- readRDS(file.path(out_dir_mice_w, "weighted_cor_matrices_adjusted.rds"))

pooled_edge_tables_mice_w <- list()
pooled_networks_mice_w    <- list()

for (model_name in names(model_list)) {
  network_vars <- model_list[[model_name]]

  # Estimate the network in each imputed dataset
  edge_vecs <- lapply(seq_along(DATA_LIST), function(i) {
    net <- EBICglasso(S = adjusted_cor_matrices_mice_w[[i]][[model_name]],
                      n = nrow(DATA_LIST[[i]]),
                      gamma = 0.5)
    extract_edge_vector(net)
  })

  # Pool the edge estimates across imputations
  rubin_res <- rubin_pool_vector(edge_vecs)

  pooled_edge_tables_mice_w[[model_name]] <- data.frame(
    edge        = edge_labels_for(network_vars),
    estimate    = rubin_res$qbar,
    between_var = rubin_res$B
  )

  # Reconstruct the pooled adjacency matrix
  pooled_networks_mice_w[[model_name]] <- reconstruct_adj_from_vector(rubin_res$qbar, network_vars, model_name)
}

saveRDS(pooled_edge_tables_mice_w, file.path(out_dir_mice_w, "MICE_w_pooled_edge_tables.rds"))
saveRDS(pooled_networks_mice_w,    file.path(out_dir_mice_w, "MICE_w_pooled_networks.rds"))

################################################################################
#                              Network plots
# Nodes coloured by domain. The layout of each model is saved so the community
# plots use the same node positions.
################################################################################

pooled_networks_mice_w <- readRDS(file.path(out_dir_mice_w, "MICE_w_pooled_networks.rds"))

layouts_mice_w <- list()

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)
  mat  <- pooled_networks_mice_w[[model_name]]

  set.seed(123)
  layouts_mice_w[[model_name]] <- make_layout(mat, info$labels)

  draw_network(mat, info,
               L            = layouts_mice_w[[model_name]],
               node_colours = info$colors,
               title_text   = paste0("MICE Weighted Network: ", display_label),
               key_title    = "Domain",
               key_labels   = c("BPD", "Life History Theory", "Early Life Adversity"),
               key_fills    = unname(domain_colours[c("BPD", "LHT", "ELA")]),
               file = file.path(out_dir_mice_w, paste0("MICE_w_network_", display_label, ".pdf")))
}

saveRDS(layouts_mice_w, file.path(out_dir_mice_w, "MICE_w_layouts.rds"))

################################################################################
#                                Centrality
################################################################################

pooled_networks_mice_w <- readRDS(file.path(out_dir_mice_w, "MICE_w_pooled_networks.rds"))

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)

  g <- qgraph(pooled_networks_mice_w[[model_name]], labels = info$labels, DoNotPlot = TRUE)

  p <- centralityPlot(g,
                      include = c("Strength", "Betweenness", "Closeness", "ExpectedInfluence"),
                      orderBy = "Strength",
                      scale = "z-scores",
                      print = FALSE) +
    labs(title = paste0("Centrality Indices: MICE Weighted ", display_label),
         x = "Z-score",
         y = "Node") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))

  ggsave(file.path(out_dir_mice_w, paste0("MICE_w_centrality_", display_label, ".pdf")),
         plot = p, width = 10, height = 7)
  cat("Saved centrality plot:", model_name, "\n")
}

################################################################################
#                 Clique percolation community detection
# Weighted clique percolation on each pooled network; negative edges are
# treated as positive (absolute values). Clique size k and intensity threshold
# I are chosen by grid search (k = 3 to 6, I = 0.10 to 0.50), selecting the
# combination with the highest fuzzy modularity (Santiago et al., 2024).
# Nodes may belong to more than one community.
################################################################################

pooled_networks_mice_w <- readRDS(file.path(out_dir_mice_w, "MICE_w_pooled_networks.rds"))

cp_list_mice_w  <- list()   # clique percolation results per model
cp_label_mice_w <- list()   # maps cpAlgorithm labels back to node codes

for (model_name in names(model_list)) {
  info <- get_node_info(model_name)

  # Short labelled copy of the pooled matrix, to avoid truncation inside cpAlgorithm
  mat_labelled <- pooled_networks_mice_w[[model_name]]
  dimnames(mat_labelled) <- list(info$labels, info$labels)

  # Parameter tuning: each combination of k and I, scored by fuzzy modularity
  thresh <- cpThreshold(mat_labelled,
                        method    = "weighted",
                        k.range   = 3:6,
                        I.range   = seq(0.1, 0.5, by = 0.05),
                        threshold = "fuzzymod")
  best <- thresh[which.max(thresh$FuzzyMod), ]
  cat("\nChosen parameters for", model_name, ": k =", best$k, ", I =", best$Intensity, "\n")

  # Run the clique percolation with the chosen k and I
  cp <- cpAlgorithm(mat_labelled, method = "weighted", k = best$k, I = best$Intensity)

  # Node communities, overlapping nodes list several communities
  membership <- data.frame(
    node = info$labels[unlist(cp$list.of.communities.numbers)],
    community = rep(seq_along(cp$list.of.communities.labels),
                    lengths(cp$list.of.communities.labels))
  )
  node_overlap <- aggregate(community ~ node, membership,
                            function(x) paste(sort(unique(x)), collapse = ", "))
  
  # Add isolated nodes explicitly
  isolated_codes <- info$labels[cp$isolated.nodes.numbers]
  isolated <- data.frame(node = isolated_codes, community = rep(NA_character_, length(isolated_codes)))

  write.csv(rbind(node_overlap, isolated),
            file.path(out_dir_mice_w, paste0("MICE_w_communities_", model_name, ".csv")),
            row.names = FALSE)

  # Mapping: cpAlgorithm labels to the short node codes
  all_cp_numbers <- unique(c(unlist(cp$list.of.communities.numbers), cp$isolated.nodes.numbers))
  all_cp_labels  <- unique(c(unlist(cp$list.of.communities.labels), cp$isolated.nodes.labels))
  cp_label_mice_w[[model_name]] <- setNames(info$labels[all_cp_numbers], all_cp_labels)
  cp_list_mice_w[[model_name]]  <- cp

  cat("Communities found:", length(cp$list.of.communities.labels),
      "| Isolated nodes:", length(cp$isolated.nodes.labels), "\n")
}

saveRDS(cp_list_mice_w,  file.path(out_dir_mice_w, "MICE_w_cp_list.rds"))
saveRDS(cp_label_mice_w, file.path(out_dir_mice_w, "MICE_w_cp_label_map.rds"))

################################################################################
#                        Clique percolation plots
# Nodes coloured by community; overlapping nodes dark grey, isolated nodes
# light grey. Same layout as the network plots.
################################################################################

pooled_networks_mice_w <- readRDS(file.path(out_dir_mice_w, "pooled_networks.rds"))
layouts_mice_w         <- readRDS(file.path(out_dir_mice_w, "layouts.rds"))
cp_list_mice_w         <- readRDS(file.path(out_dir_mice_w, "MICE_w_cp_list.rds"))
cp_label_mice_w        <- readRDS(file.path(out_dir_mice_w, "MICE_w_cp_label_map.rds"))

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)
  cp   <- cp_list_mice_w[[model_name]]

  # Colour each node by its community
  node_cols <- setNames(rep("grey90", length(info$labels)), info$labels)

  for (comm_idx in seq_along(cp$list.of.communities.labels)) {
    for (node in cp$list.of.communities.labels[[comm_idx]]) {
      node_code <- cp_label_mice_w[[model_name]][[node]]

      if (node_cols[node_code] == "grey90") {
        node_cols[node_code] <- pal[comm_idx]
      } else {
        node_cols[node_code] <- "grey60"
      }
    }
  }

  n_comm <- length(cp$list.of.communities.labels)
  draw_network(pooled_networks_mice_w[[model_name]], info,
               L            = layouts_mice_w[[model_name]],
               node_colours = node_cols,
               title_text   = paste0("MICE Weighted Clique Percolation Network: ", display_label),
               key_title    = "Communities",
               key_labels   = c(paste("Community", seq_len(n_comm)), "Overlapping", "Isolated"),
               key_fills    = c(pal[seq_len(n_comm)], "grey60", "grey90"),
               label_colour = "black",
               file = file.path(out_dir_mice_w, paste0("MICE_w_communities_", display_label, ".pdf")))
  cat("Saved community plot:", model_name, "\n")
}
