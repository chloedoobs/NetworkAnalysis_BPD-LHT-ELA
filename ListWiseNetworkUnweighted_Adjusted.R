################################################################################
#                    Listwise Deletion: Unweighted Networks
#
# Estimates unweighted regularised partial correlation networks on the
# complete case sample (listwise deletion, N = 30,149) for the three ELA
# models, then assesses centrality, stability and communities.
#
# Adjustment
#   The variables in covariate_nodes (age) are adjusted for: each network
#   variable is replaced by its residual from a linear regression on the
#   covariates, so every edge is a partial correlation adjusted for them.
#
# Input
#   DATA_LW, the complete case dataset created in NetworkModelSetup.R
#
# Output
#   results/Network_List-wise/Unweighted_Adjusted_Age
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
out_dir_lw_uw <- file.path(results_dir, "Network_List-wise",
                           paste0("Unweighted_Adjusted_", paste(covariate_nodes, collapse = "_")))
dir.create(out_dir_lw_uw, recursive = TRUE, showWarnings = FALSE)

################################################################################
#                           Network estimation
# EBICglasso (gamma = 0.5, Pearson correlations) on the age adjusted
# variables, for each model.
# Output: network_objects_lw_uw  full estimateNetwork objects (for bootnet)
#         networks_lw_uw         adjacency matrices
################################################################################

network_objects_lw_uw <- lapply(model_list, function(network_vars) {
  estimateNetwork(residualise(DATA_LW, network_vars, covariate_nodes),
                  default   = "EBICglasso",
                  corMethod = "cor",
                  missing   = "pairwise")
})
networks_lw_uw <- lapply(network_objects_lw_uw, function(net) net$graph)

saveRDS(network_objects_lw_uw, file.path(out_dir_lw_uw, "lw_uw_network_objects.rds"))
saveRDS(networks_lw_uw,        file.path(out_dir_lw_uw, "lw_uw_networks.rds"))

################################################################################
#                              Network plots
# Nodes coloured by domain. The layout of each model is saved so the community
# plots use the same node positions.
################################################################################

networks_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_networks.rds"))

layouts_lw_uw <- list()

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)
  mat  <- networks_lw_uw[[model_name]]

  set.seed(123)
  layouts_lw_uw[[model_name]] <- make_layout(mat, info$labels)

  draw_network(mat, info,
               L            = layouts_lw_uw[[model_name]],
               node_colours = info$colors,
               title_text   = paste0("Listwise Unweighted Network: ", display_label),
               key_title    = "Domain",
               key_labels   = c("BPD", "Life History Theory", "Early Life Adversity"),
               key_fills    = unname(domain_colours[c("BPD", "LHT", "ELA")]),
               label_colour = "black",
               file = file.path(out_dir_lw_uw, paste0("lw_uw_network_", display_label, ".pdf")))
}

saveRDS(layouts_lw_uw, file.path(out_dir_lw_uw, "lw_uw_layouts.rds"))

################################################################################
#                                Centrality
################################################################################

networks_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_networks.rds"))

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)

  g <- qgraph(networks_lw_uw[[model_name]], labels = info$labels, DoNotPlot = TRUE)

  p <- centralityPlot(g,
                      include = c("Strength", "Betweenness", "Closeness", "ExpectedInfluence"),
                      orderBy = "ExpectedInfluence",
                      scale = "z-scores",
                      print = FALSE) +
    labs(title = paste0("Centrality Indices: Listwise Unweighted ", display_label),
         x = "Z-score",
         y = "Node") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))

  ggsave(file.path(out_dir_lw_uw, paste0("lw_uw_centrality_", display_label, ".pdf")),
         plot = p, width = 10, height = 7)
  cat("Saved centrality plot:", model_name, "\n")
}

################################################################################
#                            Bootstrap Stability
# Age is removed once in the full dataset, before bootstrapping.
#   Edge accuracy:        nonparametric bootstrap (1000 samples)
#   Centrality stability: case dropping bootstrap (1000 samples), summarised by
#                         the CS coefficient, which should not be below 0.25
#                         and preferably above 0.5 (Epskamp et al., 2018)
################################################################################

network_objects_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_network_objects.rds"))

boot_edges_lw_uw      <- list()
boot_centrality_lw_uw <- list()

for (model_name in names(model_list)) {
  cat("Running bootstrap for:", model_name, "\n")

  boot_edges_lw_uw[[model_name]] <- bootnet(network_objects_lw_uw[[model_name]],
                                            nBoots = 1000)

  boot_centrality_lw_uw[[model_name]] <- bootnet(network_objects_lw_uw[[model_name]],
                                                 nBoots     = 1000,
                                                 type       = "case",
                                                 statistics = c("Strength", "Betweenness", "Closeness", "ExpectedInfluence"))
}

saveRDS(boot_edges_lw_uw,      file.path(out_dir_lw_uw, "lw_uw_boot_edges.rds"))
saveRDS(boot_centrality_lw_uw, file.path(out_dir_lw_uw, "lw_uw_boot_centrality.rds"))

# CS coefficients, one row per model
cs_results_lw_uw <- data.frame()

for (model_name in names(model_list)) {
  cs_df <- as.data.frame(t(corStability(boot_centrality_lw_uw[[model_name]])))
  cs_df$model <- model_name
  cs_results_lw_uw <- rbind(cs_results_lw_uw, cs_df)
}

print(cs_results_lw_uw)
write.csv(cs_results_lw_uw, file.path(out_dir_lw_uw, "lw_uw_CS_coefficients.csv"), row.names = FALSE)

################################################################################
#                              Bootstrap Plots
################################################################################

boot_edges_lw_uw      <- readRDS(file.path(out_dir_lw_uw, "lw_uw_boot_edges.rds"))
boot_centrality_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_boot_centrality.rds"))

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]

  # Centrality stability plot
  p_stab <- plot(boot_centrality_lw_uw[[model_name]],
                 statistics = c("Strength", "Betweenness", "Closeness", "ExpectedInfluence")) +
    labs(title  = paste0("Centrality Stability: ", display_label),
         x      = "Proportion of Cases Dropped",
         y      = "Correlation with Original Centrality",
         colour = "Centrality Measure") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))

  ggsave(file.path(out_dir_lw_uw, paste0("lw_uw_centrality_stability_", display_label, ".pdf")),
         plot = p_stab, width = 10, height = 7)

  # Edge weight accuracy plot
  p_edge <- plot(boot_edges_lw_uw[[model_name]],
                 labels = FALSE,
                 order = "sample") +
    labs(title = paste0("Edge Weight Accuracy: ", display_label),
         x     = "Edge Weight",
         y     = "Edges (ordered by sample value)") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))

  ggsave(file.path(out_dir_lw_uw, paste0("lw_uw_edge_accuracy_", display_label, ".pdf")),
         plot = p_edge, width = 10, height = 7)

  cat("Saved bootstrap plots:", model_name, "\n")
}

################################################################################
#                 Clique percolation community detection
# Weighted clique percolation on each network; negative edges are treated as
# positive (absolute values). Clique size k and intensity threshold I are
# chosen by grid search (k = 3 to 6, I = 0.10 to 0.50), selecting the
# combination with the highest fuzzy modularity (Santiago et al., 2024).
# Nodes may belong to more than one community.
################################################################################

networks_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_networks.rds"))

cp_list_lw_uw  <- list()   # clique percolation results per model
cp_label_lw_uw <- list()   # maps cpAlgorithm labels back to node codes

for (model_name in names(model_list)) {
  info <- get_node_info(model_name)

  # Short labelled copy of the network, to avoid truncation inside cpAlgorithm
  mat_labelled <- networks_lw_uw[[model_name]]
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
            file.path(out_dir_lw_uw, paste0("lw_uw_communities_", model_name, ".csv")),
            row.names = FALSE)

  # Mapping: cpAlgorithm labels to the short node codes
  all_cp_numbers <- unique(c(unlist(cp$list.of.communities.numbers), cp$isolated.nodes.numbers))
  all_cp_labels  <- unique(c(unlist(cp$list.of.communities.labels), cp$isolated.nodes.labels))
  cp_label_lw_uw[[model_name]] <- setNames(info$labels[all_cp_numbers], all_cp_labels)
  cp_list_lw_uw[[model_name]]  <- cp

  cat("Communities found:", length(cp$list.of.communities.labels),
      "| Isolated nodes:", length(cp$isolated.nodes.labels), "\n")
}

saveRDS(cp_list_lw_uw,  file.path(out_dir_lw_uw, "lw_uw_cp_list.rds"))
saveRDS(cp_label_lw_uw, file.path(out_dir_lw_uw, "lw_uw_cp_label_map.rds"))

################################################################################
#                        Clique percolation plots
# Nodes coloured by community; overlapping nodes dark grey, isolated nodes
# light grey. Same layout as the network plots.
################################################################################

networks_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_networks.rds"))
layouts_lw_uw  <- readRDS(file.path(out_dir_lw_uw, "lw_uw_layouts.rds"))
cp_list_lw_uw  <- readRDS(file.path(out_dir_lw_uw, "lw_uw_cp_list.rds"))
cp_label_lw_uw <- readRDS(file.path(out_dir_lw_uw, "lw_uw_cp_label_map.rds"))

for (model_name in names(model_list)) {
  display_label <- display_names[[model_name]]
  info <- get_node_info(model_name)
  cp   <- cp_list_lw_uw[[model_name]]

  # Colour each node by its community
  node_cols <- setNames(rep("grey90", length(info$labels)), info$labels)

  for (comm_idx in seq_along(cp$list.of.communities.labels)) {
    for (node in cp$list.of.communities.labels[[comm_idx]]) {
      node_code <- cp_label_lw_uw[[model_name]][[node]]

      if (node_cols[node_code] == "grey90") {
        node_cols[node_code] <- pal[comm_idx]
      } else {
        node_cols[node_code] <- "grey60"
      }
    }
  }

  n_comm <- length(cp$list.of.communities.labels)
  draw_network(networks_lw_uw[[model_name]], info,
               L            = layouts_lw_uw[[model_name]],
               node_colours = node_cols,
               title_text   = paste0("Listwise Unweighted Clique Percolation Network: ", display_label),
               key_title    = "Communities",
               key_labels   = c(paste("Community", seq_len(n_comm)), "Overlapping", "Isolated"),
               key_fills    = c(pal[seq_len(n_comm)], "grey60", "grey90"),
               vsize        = 7,
               label_cex    = 1,
               label_colour = "black",
               neg_col      = "#ff00ee",
               file = file.path(out_dir_lw_uw, paste0("lw_uw_communities_", display_label, ".pdf")))
  cat("Saved community plot:", model_name, "\n")
}
