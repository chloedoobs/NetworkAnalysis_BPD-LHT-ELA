################################################################################
#                Network Comparison (sex and age adjusted networks)
#
# Purpose
#   Descriptive sensitivity analyses comparing the adjusted networks across
#   analysis choices. Networks and helper functions come from NCTSource.R.
#
# Comparisons
#   1. ELA model comparison (Cumulative vs Subconstruct vs Deprivation-Threat),
#      within each of the four pipelines:
#        difference matrix, global strength, network correlation
#   2. Weighted vs unweighted, for listwise and MICE:
#        difference matrix, network correlation
#   3. MICE vs listwise, for weighted and unweighted:
#        difference matrix, network correlation
#
# Output (results/SensitivityAnalysis)
#   Per comparison files plus combined summary tables.
################################################################################

library(here)
source(here("NCTSource.R"))   # networks, output folders and helper functions

model_names <- c("Cumulative", "Subcon", "Depthreat")

# ------------------------------------------------------------------------------
# Which networks are compared
# ------------------------------------------------------------------------------

# 1. ELA construct model comparison within each pipeline
ssd_configs <- list(
  list(networks = all_lw_w,    prefix = "lw_w"),
  list(networks = all_lw_uw,   prefix = "lw_uw"),
  list(networks = all_MICE_w,  prefix = "mice_w"),
  list(networks = all_MICE_uw, prefix = "mice_uw")
)

# 2. Weighted vs unweighted
w_uw_configs <- list(
  list(w = all_lw_w,   uw = all_lw_uw,   prefix = "lw"),
  list(w = all_MICE_w, uw = all_MICE_uw, prefix = "mice")
)

# 3. MICE vs listwise
mice_lw_configs <- list(
  list(mice = all_MICE_w,  lw = all_lw_w,  prefix = "w"),
  list(mice = all_MICE_uw, lw = all_lw_uw, prefix = "uw")
)

################################################################################
#                           Difference matrices
################################################################################

# 1. ELA construct model comparison: every pair of models within each pipeline
dm_ssd_summary <- data.frame()

for (set in ssd_configs) {
  for (i in 1:(length(set$networks) - 1)) {
    for (j in (i + 1):length(set$networks)) {
      file_id <- paste0(set$prefix, "_", model_names[i], "_vs_", model_names[j])
      
      dm_results <- compute_diff_mtx(set$networks[[i]], set$networks[[j]],
                                     model_names[i], model_names[j],
                                     dm_ssd_dir, file_id)
      plot_diff_heatmap(set$networks[[i]], set$networks[[j]],
                        model_names[i], model_names[j],
                        dm_ssd_dir, file_id)
      
      result_row <- dm_results$summary
      result_row$dataset <- set$prefix
      dm_ssd_summary <- rbind(dm_ssd_summary, result_row)
    }
  }
}

write.csv(dm_ssd_summary, file.path(dm_ssd_dir, "DMSummary_Models_all.csv"), row.names = FALSE)

# 2. Weighted vs unweighted, for each model
dm_w_uw_summary <- data.frame()

for (set in w_uw_configs) {
  for (i in seq_along(set$w)) {
    file_id <- paste0(set$prefix, "_", model_names[i], "_w_vs_uw")
    
    dm_results <- compute_diff_mtx(set$w[[i]], set$uw[[i]],
                                   paste0(model_names[i], "_w"), paste0(model_names[i], "_uw"),
                                   dm_w_uw_dir, file_id)
    plot_diff_heatmap(set$w[[i]], set$uw[[i]],
                      paste0(model_names[i], "_w"), paste0(model_names[i], "_uw"),
                      dm_w_uw_dir, file_id)
    
    result_row <- dm_results$summary
    result_row$dataset <- set$prefix
    dm_w_uw_summary <- rbind(dm_w_uw_summary, result_row)
  }
}

write.csv(dm_w_uw_summary, file.path(dm_w_uw_dir, "DMSummary_WUW_all.csv"), row.names = FALSE)

# 3. MICE vs listwise, for each model
dm_mice_lw_summary <- data.frame()

for (set in mice_lw_configs) {
  for (i in seq_along(set$mice)) {
    file_id <- paste0(set$prefix, "_", model_names[i], "_mice_vs_lw")
    
    dm_results <- compute_diff_mtx(set$mice[[i]], set$lw[[i]],
                                   paste0(model_names[i], "_mice"), paste0(model_names[i], "_lw"),
                                   dm_mice_lw_dir, file_id)
    plot_diff_heatmap(set$mice[[i]], set$lw[[i]],
                      paste0(model_names[i], "_mice"), paste0(model_names[i], "_lw"),
                      dm_mice_lw_dir, file_id)
    
    result_row <- dm_results$summary
    result_row$dataset <- set$prefix
    dm_mice_lw_summary <- rbind(dm_mice_lw_summary, result_row)
  }
}

write.csv(dm_mice_lw_summary, file.path(dm_mice_lw_dir, "DMSummary_MICEvsLW_all.csv"), row.names = FALSE)

################################################################################
#                     Global strength (ELA model comparison)
################################################################################

gsc_summary <- data.frame()

for (set in ssd_configs) {
  for (i in seq_along(set$networks)) {
    result_row <- compute_global_strength(set$networks[[i]], model_names[i],
                                          gsc_dir, paste0(set$prefix, "_", model_names[i]))
    result_row$dataset <- set$prefix
    gsc_summary <- rbind(gsc_summary, result_row)
  }
}

write.csv(gsc_summary, file.path(gsc_dir, "GSSummary_all.csv"), row.names = FALSE)

################################################################################
#                           Network correlations
################################################################################

# 1. ELA model comparison: every pair of models within each pipeline
nc_ssd_summary <- data.frame()

for (set in ssd_configs) {
  for (i in 1:(length(set$networks) - 1)) {
    for (j in (i + 1):length(set$networks)) {
      result_row <- compute_net_cor(set$networks[[i]], set$networks[[j]],
                                    model_names[i], model_names[j], nc_ssd_dir,
                                    paste0(set$prefix, "_", model_names[i], "_vs_", model_names[j]))
      result_row$dataset <- set$prefix
      nc_ssd_summary <- rbind(nc_ssd_summary, result_row)
    }
  }
}

write.csv(nc_ssd_summary, file.path(nc_ssd_dir, "NetCorSummary_Models_all.csv"), row.names = FALSE)

# 2. Weighted vs unweighted, for each model
nc_w_uw_summary <- data.frame()

for (set in w_uw_configs) {
  for (i in seq_along(set$w)) {
    result_row <- compute_net_cor(set$w[[i]], set$uw[[i]],
                                  paste0(model_names[i], "_w"), paste0(model_names[i], "_uw"),
                                  nc_w_uw_dir, paste0(set$prefix, "_", model_names[i], "_w_vs_uw"))
    result_row$dataset <- set$prefix
    nc_w_uw_summary <- rbind(nc_w_uw_summary, result_row)
  }
}

write.csv(nc_w_uw_summary, file.path(nc_w_uw_dir, "NetCorSummary_WUW_all.csv"), row.names = FALSE)

# 3. MICE vs listwise, for each model
nc_mice_lw_summary <- data.frame()

for (set in mice_lw_configs) {
  for (i in seq_along(set$mice)) {
    result_row <- compute_net_cor(set$mice[[i]], set$lw[[i]],
                                  paste0(model_names[i], "_mice"), paste0(model_names[i], "_lw"),
                                  nc_mice_lw_dir, paste0(set$prefix, "_", model_names[i], "_mice_vs_lw"))
    result_row$dataset <- set$prefix
    nc_mice_lw_summary <- rbind(nc_mice_lw_summary, result_row)
  }
}

write.csv(nc_mice_lw_summary, file.path(nc_mice_lw_dir, "NetCorSummary_MICEvsLW_all.csv"), row.names = FALSE)

################################################################################
#                            Combined summaries
################################################################################

# Difference matrices
dm_ssd_summary$comparison_type     <- "Model_Comparison"
dm_w_uw_summary$comparison_type    <- "Weighted_vs_Unweighted"
dm_mice_lw_summary$comparison_type <- "MICE_vs_Listwise"
dm_all <- rbind(dm_ssd_summary, dm_w_uw_summary, dm_mice_lw_summary)
write.csv(dm_all, file.path(sens_dir, "DMSummary_full.csv"), row.names = FALSE)

# Global strength
gsc_summary$comparison_type <- "Model_Comparison"
write.csv(gsc_summary, file.path(sens_dir, "GSSummary_full.csv"), row.names = FALSE)

# Network correlations
nc_ssd_summary$comparison_type     <- "Model_Comparison"
nc_w_uw_summary$comparison_type    <- "Weighted_vs_Unweighted"
nc_mice_lw_summary$comparison_type <- "MICE_vs_Listwise"
nc_all <- rbind(nc_ssd_summary, nc_w_uw_summary, nc_mice_lw_summary)
write.csv(nc_all, file.path(sens_dir, "NetCorSummary_full.csv"), row.names = FALSE)

print(dm_all)
print(gsc_summary)
print(nc_all)