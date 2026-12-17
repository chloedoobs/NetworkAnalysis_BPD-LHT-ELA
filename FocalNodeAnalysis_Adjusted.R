################################################################################
#   Focal Node Analysis: Age at First Sexual Intercourse (L_A)
#   MICE weighted networks, adjusted for the covariates of the main analysis
#
# Purpose
#   Tests whether L_A remains an overlapping (bridging) node when other life
#   history nodes are removed: none (baseline), one, two or three at a time.
#
# Method
#   For each scenario the removed nodes are dropped and the network is
#   re-estimated, as if those variables had not been measured:
#     1. Remove the effect of the covariates (age by default) from each of the
#        20 weighted correlation matrices, as in the main analysis.
#     2. Drop the removed nodes from each matrix.
#     3. Estimate an EBICglasso network for each imputation and pool them
#        (mean of each edge across imputations).
#     4. Run weighted clique percolation on the pooled network.
#   Clique size k and intensity I are held fixed at the values chosen for the
#   main analysis of each model, so any change in L_A's status is due only to
#   the removed nodes.
#
# Input (results/MultipleImputation/Weighted_Adjusted_Age, from
# MICENetworkWeighted_Adjusted.R)
#   weighted_cor_matrices_with_covariates.rds   weighted correlation matrices
#   cp_list.rds                                 main clique percolation results (k, I)
#   pooled_networks.rds                         main pooled networks (baseline check)
#
# Output (results/SensitivityAnalysis/FocalNodeAnalysis_Adjusted_Age)
#   Results tables (csv and rds) and three plots: tile plot of every scenario,
#   retention by node, and presence grid.
################################################################################

library(here)
source(here("NetworkModelSetup.R"))   # packages, folders, variable lists, helpers
library(CliquePercolation)

# ------------------------------------------------------------------------------
# Settings and inputs
# ------------------------------------------------------------------------------

# Must match covariate_nodes in MICENetworkWeighted_Adjusted.R
covariate_nodes <- c("Age")

adj_tag   <- paste0("Adjusted_", paste(covariate_nodes, collapse = "_"))
focal_node      <- "L_A"                          # short label used in the networks
focal_node_full <- "FirstSexualIntercourseAge"
other_lht       <- setdiff(lht_labels, focal_node) # the six other life history nodes

MICE_adj_dir <- file.path(results_dir, "MultipleImputation", paste0("Weighted_", adj_tag))
focal_dir    <- file.path(results_dir, "SensitivityAnalysis_Adjusted_Age", paste0("FocalNodeAnalysis_", adj_tag))
dir.create(focal_dir, recursive = TRUE, showWarnings = FALSE)

cor_matrices <- readRDS(file.path(MICE_adj_dir, "weighted_cor_matrices_with_covariates.rds"))
cp_main      <- readRDS(file.path(MICE_adj_dir, "MICE_w_cp_list.rds"))
pooled_main  <- readRDS(file.path(MICE_adj_dir, "MICE_w_pooled_networks.rds"))

# Sample size for EBICglasso (same in every imputed dataset)
n_obs <- nrow(readRDS(file.path(MICE_dir, "DATA_LIST_processed.rds"))[[1]])

# ------------------------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------------------------

# Pooled network for a set of nodes: EBICglasso on each imputation, then the
# mean of each edge across imputations
pooled_network <- function(adj_cor_list, keep_nodes) {
  nets <- lapply(adj_cor_list, function(R) {
    EBICglasso(S = R[keep_nodes, keep_nodes], n = n_obs, gamma = 0.5)
  })
  Reduce(`+`, nets) / length(nets)
}

################################################################################
#                               Main loop
################################################################################

all_results <- list()

for (model_name in names(model_list)) {
  
  cat("\n========== Model:", model_name, "==========\n")
  info <- get_node_info(model_name)
  
  # Adjusted correlation matrices for this model, relabelled with short codes
  adj_cor_list <- lapply(cor_matrices, function(m) {
    R <- partial_out_covariates(m[[model_name]], covariate_nodes)
    stopifnot(identical(colnames(R), model_list[[model_name]]))
    dimnames(R) <- list(info$labels, info$labels)
    R
  })
  
  # k and I from the main analysis of this model
  k_main <- cp_main[[model_name]]$k
  I_main <- cp_main[[model_name]]$I
  cat("Using k =", k_main, "and I =", I_main, "\n")
  
  # Scenarios: baseline, then every combination of 1, 2 and 3 removed nodes
  drop_sets <- c(list(character(0)),
                 combn(other_lht, 1, simplify = FALSE),
                 combn(other_lht, 2, simplify = FALSE),
                 combn(other_lht, 3, simplify = FALSE))
  
  rows <- vector("list", length(drop_sets))
  
  for (j in seq_along(drop_sets)) {
    drop_set   <- drop_sets[[j]]
    keep_nodes <- setdiff(info$labels, drop_set)
    
    net <- pooled_network(adj_cor_list, keep_nodes)
    
    # Baseline check: must reproduce the main analysis network
    if (length(drop_set) == 0) {
      main_mat <- pooled_main[[model_name]]
      dimnames(main_mat) <- list(info$labels, info$labels)
      baseline_diff <- max(abs(net[upper.tri(net)] - main_mat[upper.tri(main_mat)]))
      cat("Baseline vs main network, largest edge difference:", baseline_diff, "\n")
      stopifnot(baseline_diff < 1e-8)
    }
    
    cp <- cpAlgorithm(net, method = "weighted", k = k_main, I = I_main)
    
    # Communities containing L_A. Node codes are taken from the node numbers,
    # because qgraph shortens some labels inside cpAlgorithm (e.g. E_EN becomes E_E)
    comm_codes   <- lapply(cp$list.of.communities.numbers, function(nums) keep_nodes[nums])
    in_comm      <- which(sapply(comm_codes, function(comm) focal_node %in% comm))
    comm_members <- sapply(in_comm, function(c) paste(setdiff(comm_codes[[c]], focal_node), collapse = ", "))
    
    rows[[j]] <- data.frame(
      model             = model_name,
      dropped           = if (length(drop_set) == 0) "none" else paste(drop_set, collapse = " + "),
      n_dropped         = length(drop_set),
      n_nodes           = length(keep_nodes),
      n_communities     = length(cp$list.of.communities.labels),
      focal_memberships = length(in_comm),
      is_overlapping    = length(in_comm) > 1,
      is_isolated       = focal_node %in% keep_nodes[cp$isolated.nodes.numbers],
      comm_1_members    = if (length(in_comm) >= 1) comm_members[1] else NA_character_,
      comm_2_members    = if (length(in_comm) >= 2) comm_members[2] else NA_character_,
      k_used            = k_main,
      I_used            = I_main
    )
    
    cat("Dropped:", rows[[j]]$dropped,
        "| communities:", rows[[j]]$n_communities,
        "| L_A memberships:", rows[[j]]$focal_memberships,
        "| overlapping:", rows[[j]]$is_overlapping, "\n")
  }
  
  all_results[[model_name]] <- bind_rows(rows)
}

overlap_df_all <- bind_rows(all_results)

saveRDS(overlap_df_all, file.path(focal_dir, "focal_overlap_stability.rds"))
write.csv(overlap_df_all, file.path(focal_dir, "focal_overlap_stability.csv"), row.names = FALSE)

# Summary: number of scenarios in which L_A stays overlapping
summary_table <- overlap_df_all %>%
  group_by(model, n_dropped) %>%
  summarise(scenarios = n(), overlapping = sum(is_overlapping), .groups = "drop")
print(summary_table)
write.csv(summary_table, file.path(focal_dir, "focal_overlap_summary.csv"), row.names = FALSE)

################################################################################
#                                  Plots
################################################################################

overlap_plot_df <- overlap_df_all %>%
  mutate(
    n_dropped = factor(n_dropped, levels = 0:3,
                       labels = c("Baseline", "Leave one out", "Leave two out", "Leave three out")),
    dropped   = factor(dropped, levels = unique(dropped)),
    overlap_status = case_when(
      is_isolated    ~ "Isolated",
      is_overlapping ~ "Overlapping",
      TRUE           ~ "Single community"
    ),
    overlap_status = factor(overlap_status,
                            levels = c("Overlapping", "Single community", "Isolated"))
  )

# Tile plot: L_A status in each scenario
# Cell label = communities L_A belongs to / total communities
p_tile <- ggplot(overlap_plot_df, aes(x = dropped, y = model, fill = overlap_status)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = paste0(focal_memberships, "/", n_communities)), size = 3) +
  scale_fill_manual(values = c("Overlapping"      = "#3975a6",
                               "Single community" = "#4fc7f2",
                               "Isolated"         = "#b1f2ac"),
                    drop = FALSE) +
  facet_wrap(~ n_dropped, scales = "free_x") +
  labs(title    = paste0("Overlap Stability of ", focal_node_full, " (", focal_node,
                         "), "), #, adj_label
       subtitle = "Cell label = communities L_A belongs to / total communities",
       x = "Nodes removed", y = "Model", fill = "L_A status") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        plot.title  = element_text(face = "bold"),
        strip.text  = element_text(face = "bold"))

ggsave(file.path(focal_dir, "focal_overlap_stability_tile.pdf"), p_tile, width = 16, height = 6)

# ------------------------------------------------------------------------------
# Retention by node
# For each life history node: the percentage of scenarios in which L_A stays
# overlapping when that node is removed (each node is removed in 16 scenarios).
# 0% means the bridge depends on that node; close to 100% means it does not.
# ------------------------------------------------------------------------------

retention_df <- do.call(rbind, lapply(names(model_list), function(m) {
  d <- overlap_df_all[overlap_df_all$model == m & overlap_df_all$n_dropped > 0, ]
  removed_sets <- strsplit(d$dropped, " + ", fixed = TRUE)
  baseline_overlap <- overlap_df_all$is_overlapping[overlap_df_all$model == m &
                                                      overlap_df_all$n_dropped == 0]
  do.call(rbind, lapply(other_lht, function(node) {
    removed <- sapply(removed_sets, function(set) node %in% set)
    data.frame(
      model        = paste0(display_names[[m]], " (baseline: ",
                            ifelse(baseline_overlap, "overlapping", "not overlapping"), ")"),
      node         = factor(node, levels = other_lht),
      scenarios    = sum(removed),
      retained     = sum(d$is_overlapping[removed]),
      pct_retained = 100 * mean(d$is_overlapping[removed])
    )
  }))
}))

write.csv(retention_df, file.path(focal_dir, "focal_retention_by_node.csv"), row.names = FALSE)
print(retention_df)

p_retention <- ggplot(retention_df, aes(x = node, y = pct_retained)) +
  geom_col(fill = domain_colours[["LHT"]], width = 0.7) +
  geom_text(aes(label = paste0(retained, "/", scenarios)), vjust = -0.4, size = 3.2) +
  facet_wrap(~ model, nrow = 1) +
  scale_y_continuous(limits = c(0, 110), breaks = seq(0, 100, 25)) +
  labs(title    = paste0("Does ", focal_node, " stay a bridge when each life history node is removed?"),
       subtitle = paste0("Percentage of scenarios in which L_A remains overlapping when the node is removed"), # (", adj_label, ")
       x = "Removed node", y = "L_A remains overlapping (%)") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"))

ggsave(file.path(focal_dir, "focal_retention_by_node.pdf"), p_retention, width = 14, height = 5)

# ------------------------------------------------------------------------------
# Presence grid
# One column per scenario, grouped by how many nodes were removed (Baseline,
# leave one out, leave two out, leave three out) and sorted by L_A status
# within each group. Black dots mark the removed nodes; the top row shows
# L_A's status. The Baseline column is the main analysis network.
# ------------------------------------------------------------------------------

status_levels  <- c("Overlapping", "Single community", "Isolated")
removal_levels <- c("BL", "LOO", "LTO", "L3O")

grid_df <- do.call(rbind, lapply(names(model_list), function(m) {
  d <- overlap_df_all[overlap_df_all$model == m, ]
  d$status <- ifelse(d$is_isolated, "Isolated",
                     ifelse(d$is_overlapping, "Overlapping", "Single community"))
  d <- d[order(d$n_dropped, factor(d$status, levels = status_levels)), ]
  removed_sets <- strsplit(d$dropped, " + ", fixed = TRUE)
  do.call(rbind, lapply(seq_len(nrow(d)), function(r) {
    data.frame(model    = display_names[[m]],
               removal  = factor(removal_levels[d$n_dropped[r] + 1], levels = removal_levels),
               position = r,
               status   = factor(d$status[r], levels = status_levels),
               node     = other_lht,
               removed  = other_lht %in% removed_sets[[r]])
  }))
}))

status_df <- unique(grid_df[, c("model", "removal", "position", "status")])

p_grid <- ggplot() +
  geom_tile(data = status_df, aes(x = position, y = "L_A status", fill = status),
            height = 0.8, colour = "white") +
  geom_point(data = grid_df, aes(x = position, y = node, colour = removed), size = 2.5) +
  scale_y_discrete(limits = c(rev(other_lht), "L_A status")) +
  scale_fill_manual(values = c("Overlapping"      = "#3975a6",
                               "Single community" = "#4fc7f2",
                               "Isolated"         = "#b1f2ac"),
                    drop = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey88"), guide = "none") +
  facet_grid(model ~ removal, scales = "free_x", space = "free_x") +
  labs(title    = paste0("Status of ", focal_node, " when life history nodes are removed"), #(", adj_label, ")
       subtitle = "Each column is one scenario; black dots mark the removed nodes. BL = baseline (main analysis network); LOO, LTO, L3O = leave one, two, three out.",
       x = NULL, y = NULL, fill = "L_A status") +
  theme_bw(base_size = 11) +
  theme(axis.text.x      = element_blank(),
        axis.ticks.x     = element_blank(),
        panel.grid       = element_blank(),
        panel.spacing.x  = unit(0.8, "lines"),
        plot.title       = element_text(face = "bold"),
        strip.text       = element_text(face = "bold"),
        legend.position  = "bottom")

ggsave(file.path(focal_dir, "focal_presence_grid.pdf"), p_grid, width = 14, height = 9)

cat("\nDone. Results saved in:", focal_dir, "\n")