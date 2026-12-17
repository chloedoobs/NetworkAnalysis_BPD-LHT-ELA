################################################################################
#              Network Comparison: Source Script (adjusted networks)
#
# Purpose
#   Loads the adjusted networks from all four pipelines and defines
#   the helper functions used to compare them in NetworkComparisonTest.R.
#   This script is sourced, not run on its own.
#
# Networks loaded (one per ELA model: simple, subcon, depthreat)
#   Listwise weighted     results/Network_List-wise/Weighted_Adjusted_Age
#   Listwise unweighted   results/Network_List-wise/Unweighted_Adjusted_Age
#   MICE weighted         results/MultipleImputation/Weighted_Adjusted_Age   (pooled)
#   MICE unweighted       results/MultipleImputation/Unweighted_Adjusted_Age (pooled)
#   (folder names follow covariate_nodes below, which must match the network scripts)
#
# Comparisons (all on the upper triangle, i.e. each edge counted once)
#   Difference matrix     edge by edge differences between two networks
#   Global strength       sum of absolute edge weights in a network
#   Network correlation   Spearman correlation between the edges of two networks
################################################################################

library(here)
source(here("NetworkModelSetup.R"))   # packages, folders, variable lists

# Must match covariate_nodes in the four network scripts
covariate_nodes <- c("Age")
adj_tag <- paste0("Adjusted_", paste(covariate_nodes, collapse = "_"))

# ------------------------------------------------------------------------------
# Listwise networks
# ------------------------------------------------------------------------------

# Weighted
adj_mats_w <- readRDS(file.path(results_dir, "Network_List-wise", paste0("Weighted_", adj_tag), "lw_w_networks.rds"))
lww_simple    <- adj_mats_w[["simple"]]
lww_subcon    <- adj_mats_w[["subcon"]]
lww_depthreat <- adj_mats_w[["depthreat"]]
all_lw_w <- list(lww_simple, lww_subcon, lww_depthreat)

# Unweighted
networks_lw_uw <- readRDS(file.path(results_dir, "Network_List-wise", paste0("Unweighted_", adj_tag), "lw_uw_networks.rds"))
lwu_simple    <- networks_lw_uw[["simple"]]
lwu_subcon    <- networks_lw_uw[["subcon"]]
lwu_depthreat <- networks_lw_uw[["depthreat"]]
all_lw_uw <- list(lwu_simple, lwu_subcon, lwu_depthreat)

# ------------------------------------------------------------------------------
# MICE networks (pooled across the 20 imputations)
# ------------------------------------------------------------------------------

# Weighted
p_adj_mats_w <- readRDS(file.path(results_dir, "MultipleImputation", paste0("Weighted_", adj_tag),
                                  "MICE_w_pooled_networks.rds"))
MICEw_simple    <- p_adj_mats_w[["simple"]]
MICEw_subcon    <- p_adj_mats_w[["subcon"]]
MICEw_depthreat <- p_adj_mats_w[["depthreat"]]
all_MICE_w <- list(MICEw_simple, MICEw_subcon, MICEw_depthreat)

# Unweighted
p_adj_mats_uw <- readRDS(file.path(results_dir, "MultipleImputation", paste0("Unweighted_", adj_tag),
                                   "MICE_uw_pooled_networks.rds"))
MICEu_simple    <- p_adj_mats_uw[["simple"]]
MICEu_subcon    <- p_adj_mats_uw[["subcon"]]
MICEu_depthreat <- p_adj_mats_uw[["depthreat"]]
all_MICE_uw <- list(MICEu_simple, MICEu_subcon, MICEu_depthreat)

# ------------------------------------------------------------------------------
# Output folders (created if they do not exist)
# ------------------------------------------------------------------------------

sens_dir <- file.path(results_dir, paste0("SensitivityAnalysis_", adj_tag))

# Difference matrices
dm_ssd_dir     <- file.path(sens_dir, "DifferenceMatrix", "ModelComp")            # between ELA models
dm_w_uw_dir    <- file.path(sens_dir, "DifferenceMatrix", "WeightedUnweighted")   # weighted vs unweighted
dm_mice_lw_dir <- file.path(sens_dir, "DifferenceMatrix", "MICEvsLW")             # MICE vs listwise

# Global strength
gsc_dir <- file.path(sens_dir, "GlobalStrengthComp")

# Network correlations
nc_ssd_dir     <- file.path(sens_dir, "NetworkCorrelation", "ModelComp")
nc_w_uw_dir    <- file.path(sens_dir, "NetworkCorrelation", "WeightedUnweighted")
nc_mice_lw_dir <- file.path(sens_dir, "NetworkCorrelation", "MICEvsLW")

for (d in c(dm_ssd_dir, dm_w_uw_dir, dm_mice_lw_dir, gsc_dir,
            nc_ssd_dir, nc_w_uw_dir, nc_mice_lw_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

################################################################################
#                            Helper functions
# Comparisons are restricted to the nodes the two networks share (e.g. the BPD
# and LHT nodes when comparing two different ELA models).
################################################################################

# ------------------------------------------------------------------------------
# Difference matrix: network 1 minus network 2, with summary statistics
# ------------------------------------------------------------------------------
compute_diff_mtx <- function(adj1, adj2, name1, name2, save_dir, filename) {

  shared_nodes <- intersect(rownames(adj1), rownames(adj2))
  diff_mat <- adj1[shared_nodes, shared_nodes] - adj2[shared_nodes, shared_nodes]

  upper <- diff_mat[upper.tri(diff_mat)]
  summary <- data.frame(
    comparison      = paste(name1, "vs", name2),
    mean_abs_diff   = mean(abs(upper)),
    max_abs_diff    = max(abs(upper)),
    prop_changed    = mean(abs(upper) > 0),      # proportion of edges that differ at all
    prop_changed_01 = mean(abs(upper) > 0.01),   # differ by more than 0.01
    prop_changed_05 = mean(abs(upper) > 0.05)    # differ by more than 0.05
  )

  saveRDS(diff_mat, file.path(save_dir, paste0(filename, "_diffmat.rds")))
  write.csv(summary, file.path(save_dir, paste0(filename, "_summary.csv")), row.names = FALSE)

  list(diff_matrix = diff_mat, summary = summary)
}

# ------------------------------------------------------------------------------
# Heatmap of edge differences (green: network 1 stronger, blue: network 2 stronger)
# ------------------------------------------------------------------------------
plot_diff_heatmap <- function(adj1, adj2, name1, name2, save_dir, filename) {

  shared_nodes <- intersect(rownames(adj1), rownames(adj2))
  diff_mat <- adj1[shared_nodes, shared_nodes] - adj2[shared_nodes, shared_nodes]

  ut <- which(upper.tri(diff_mat), arr.ind = TRUE)
  plot_data <- data.frame(
    node1      = rownames(diff_mat)[ut[, 1]],
    node2      = colnames(diff_mat)[ut[, 2]],
    difference = diff_mat[ut]
  )

  p <- ggplot(plot_data, aes(x = node1, y = node2, fill = difference)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "green", midpoint = 0,
                         name = paste0("Difference\n(", name1, " - ", name2, ")")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title  = element_text(hjust = 0.5)) +
    labs(title = paste("Edge differences:", name1, "vs", name2), x = "", y = "")

  ggsave(file.path(save_dir, paste0(filename, "_heatmap.png")),
         plot = p, width = 8, height = 7, dpi = 300)

  p
}

# ------------------------------------------------------------------------------
# Global strength: sum of absolute edge weights
# ------------------------------------------------------------------------------
compute_global_strength <- function(adj, name, save_dir, filename) {

  summary <- data.frame(
    network         = name,
    global_strength = sum(abs(adj[upper.tri(adj)]))
  )

  write.csv(summary, file.path(save_dir, paste0(filename, "_gs.csv")), row.names = FALSE)

  summary
}

# ------------------------------------------------------------------------------
# Network correlation: Spearman correlation between the edges of two networks
# ------------------------------------------------------------------------------
compute_net_cor <- function(adj1, adj2, name1, name2, save_dir, filename) {

  shared_nodes <- intersect(rownames(adj1), rownames(adj2))
  adj1 <- adj1[shared_nodes, shared_nodes]
  adj2 <- adj2[shared_nodes, shared_nodes]

  cor_result <- cor.test(adj1[upper.tri(adj1)], adj2[upper.tri(adj2)], method = "spearman")

  net_cor_summary <- data.frame(
    comparison = paste(name1, "vs", name2),
    r          = round(unname(cor_result$estimate), 4),
    p_value    = round(cor_result$p.value, 4)
  )

  write.csv(net_cor_summary, file.path(save_dir, paste0("net_cor_", filename, "_summary.csv")),
            row.names = FALSE)

  net_cor_summary
}
