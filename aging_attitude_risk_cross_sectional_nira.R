# Aging attitude risk and psychological symptoms:
# cross-sectional network analysis and simulated intervention.

set.seed(20260512)

#=============================================================================
# 1. Packages and paths
#=============================================================================

required_packages <- c(
  "readr", "dplyr", "tidyr", "ggplot2", "qgraph", "bootnet",
  "networktools", "openxlsx", "gridExtra", "scales", "mgm", "patchwork"
)

missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(
    "Missing R packages: ", paste(missing_packages, collapse = ", "),
    "\nInstall them with:\ninstall.packages(c(\"",
    paste(missing_packages, collapse = "\", \""), "\"))"
  )
}

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(qgraph)
library(bootnet)
library(networktools)
library(openxlsx)
library(gridExtra)
library(scales)
library(mgm)
library(patchwork)

resolve_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  script_path <- NA_character_
  if (length(file_arg) > 0) {
    script_path <- normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)
  }

  candidates <- unique(c(
    normalizePath(getwd(), winslash = "/", mustWork = FALSE),
    normalizePath(dirname(getwd()), winslash = "/", mustWork = FALSE),
    normalizePath(dirname(dirname(getwd())), winslash = "/", mustWork = FALSE),
    if (!is.na(script_path)) normalizePath(dirname(script_path), winslash = "/", mustWork = FALSE),
    if (!is.na(script_path)) normalizePath(dirname(dirname(script_path)), winslash = "/", mustWork = FALSE),
    if (!is.na(script_path)) normalizePath(dirname(dirname(dirname(script_path))), winslash = "/", mustWork = FALSE)
  ))

  for (candidate in candidates) {
    data_path <- file.path(candidate, "codex file", "analysis", "cleaned_network_data.csv")
    if (file.exists(data_path)) return(candidate)
  }
  stop("Cannot locate project root. Set working directory to the project root or run the script from its saved path.")
}

project_root <- resolve_project_root()
analysis_dir <- file.path(project_root, "codex file", "analysis")
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
result_dir <- file.path(project_root, "final results", paste0(timestamp, "_cross_sectional_risk_network_nira"))

cross_dir <- file.path(result_dir, "01_cross_sectional_network")
cross_fig_dir <- file.path(cross_dir, "figures")
cross_table_dir <- file.path(cross_dir, "tables")
nira_dir <- file.path(result_dir, "02_network_intervention")
nira_fig_dir <- file.path(nira_dir, "figures")
nira_table_dir <- file.path(nira_dir, "tables")
summary_dir <- file.path(result_dir, "03_summary")

dir.create(cross_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cross_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(nira_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(nira_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

run_log_file <- file.path(result_dir, "run_log.txt")
sink(run_log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

cat("Project root:", project_root, "\n")
cat("Result directory:", result_dir, "\n")

#=============================================================================
# 2. Load data and prepare standardized network nodes
#=============================================================================

data_path <- file.path(analysis_dir, "cleaned_network_data.csv")
data_all <- readr::read_csv(data_path, show_col_types = FALSE)
names(data_all) <- trimws(names(data_all))

raw_network_vars <- c(paste0("PHQ", 1:9), paste0("GAD", 1:7), "AAQ_total", "SRA_total")
missing_vars <- setdiff(raw_network_vars, names(data_all))
if (length(missing_vars) > 0) {
  stop("Required variables not found: ", paste(missing_vars, collapse = ", "))
}

z_score <- function(x) {
  x <- as.numeric(x)
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}

range_check <- data.frame(
  Variable = c(paste0("PHQ", 1:9), paste0("GAD", 1:7), "AAQ_total", "SRA_total"),
  Min = sapply(data_all[c(paste0("PHQ", 1:9), paste0("GAD", 1:7), "AAQ_total", "SRA_total")], min, na.rm = TRUE),
  Max = sapply(data_all[c(paste0("PHQ", 1:9), paste0("GAD", 1:7), "AAQ_total", "SRA_total")], max, na.rm = TRUE),
  stringsAsFactors = FALSE
)
write.csv(range_check, file.path(cross_table_dir, "Score_Range_Check.csv"), row.names = FALSE, fileEncoding = "UTF-8")

data_prepared <- data_all %>%
  mutate(
    AAQ_risk_raw = -1 * as.numeric(AAQ_total),
    AAQ_risk = -1 * z_score(AAQ_total)
  )

network_vars <- c("AAQ_risk", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total")
network_data <- data.frame(
  AAQ_risk = data_prepared$AAQ_risk,
  data_all[paste0("PHQ", 1:9)] %>% mutate(across(everything(), z_score)),
  data_all[paste0("GAD", 1:7)] %>% mutate(across(everything(), z_score)),
  SRA_total = z_score(data_all$SRA_total),
  check.names = FALSE
)
colnames(network_data) <- network_vars

write.csv(data_prepared, file.path(cross_table_dir, "analysis_data_with_AAQ_risk_raw.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(network_data, file.path(cross_table_dir, "standardized_network_data_18_nodes.csv"), row.names = FALSE, fileEncoding = "UTF-8")

standardization_check <- data.frame(
  Node = network_vars,
  Mean = sapply(network_data, mean, na.rm = TRUE),
  SD = sapply(network_data, sd, na.rm = TRUE),
  Min = sapply(network_data, min, na.rm = TRUE),
  Max = sapply(network_data, max, na.rm = TRUE),
  stringsAsFactors = FALSE
)
standardization_check$Correlation_With_AAQ_Total <- NA_real_
standardization_check$Correlation_With_AAQ_Total[standardization_check$Node == "AAQ_risk"] <-
  cor(network_data$AAQ_risk, data_all$AAQ_total, use = "pairwise.complete.obs")
write.csv(standardization_check, file.path(cross_table_dir, "Standardization_Check.csv"), row.names = FALSE, fileEncoding = "UTF-8")

#=============================================================================
# 3. Node labels, communities, and colors
#=============================================================================

node_abbr <- c("AAR", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA")
node_full_labels <- c(
  "Aging Attitude Risk",
  "Anhedonia",
  "Depressed Mood",
  "Sleep Problems",
  "Fatigue",
  "Appetite Changes",
  "Guilt/Worthlessness",
  "Concentration Difficulties",
  "Psychomotor Changes",
  "Suicidal Ideation",
  "Nervousness",
  "Uncontrollable Worry",
  "Excessive Worry",
  "Trouble Relaxing",
  "Restlessness",
  "Irritability",
  "Fear of Something Bad",
  "Suicide Risk Total"
)

node_map <- data.frame(
  Node = network_vars,
  Abbreviation = node_abbr,
  Full_Label = node_full_labels,
  stringsAsFactors = FALSE
)
write.csv(node_map, file.path(cross_table_dir, "Node_Label_Map.csv"), row.names = FALSE, fileEncoding = "UTF-8")

feature_group <- list(
  `Aging attitude risk` = 1,
  `Depression symptoms` = 2:10,
  `Anxiety symptoms` = 11:17,
  `Suicide risk` = 18
)

communities <- c(
  "Aging attitude risk",
  rep("Depression symptoms", 9),
  rep("Anxiety symptoms", 7),
  "Suicide risk"
)
names(communities) <- network_vars

community_colors <- c(
  `Aging attitude risk` = "#E64B35FF",
  `Depression symptoms` = "#4DBBD5FF",
  `Anxiety symptoms` = "#00A087FF",
  `Suicide risk` = "#3C5488FF"
)

node_colors_vec <- community_colors[communities]
names(node_colors_vec) <- network_vars

#=============================================================================
# 4. Descriptive checks and helper functions
#=============================================================================

missing_table <- data.frame(
  Variable = colnames(network_data),
  Missing_N = sapply(network_data, function(x) sum(is.na(x))),
  Missing_Percent = round(sapply(network_data, function(x) mean(is.na(x)) * 100), 2),
  stringsAsFactors = FALSE
)
write.csv(missing_table, file.path(cross_table_dir, "Missingness_Table.csv"), row.names = FALSE, fileEncoding = "UTF-8")

descriptive_table <- data.frame(
  Variable = colnames(network_data),
  Abbreviation = node_abbr,
  Full_Label = node_full_labels,
  Community = communities[colnames(network_data)],
  N = sapply(network_data, function(x) sum(!is.na(x))),
  Mean = round(sapply(network_data, mean, na.rm = TRUE), 4),
  SD = round(sapply(network_data, sd, na.rm = TRUE), 4),
  Min = round(sapply(network_data, min, na.rm = TRUE), 4),
  Max = round(sapply(network_data, max, na.rm = TRUE), 4),
  stringsAsFactors = FALSE
)
write.csv(descriptive_table, file.path(cross_table_dir, "Descriptive_Statistics_Standardized.csv"), row.names = FALSE, fileEncoding = "UTF-8")

raw_descriptive_table <- data.frame(
  Variable = c("AAQ_total", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total"),
  N = sapply(data_all[c("AAQ_total", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total")], function(x) sum(!is.na(x))),
  Mean = round(sapply(data_all[c("AAQ_total", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total")], mean, na.rm = TRUE), 4),
  SD = round(sapply(data_all[c("AAQ_total", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total")], sd, na.rm = TRUE), 4),
  Min = round(sapply(data_all[c("AAQ_total", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total")], min, na.rm = TRUE), 4),
  Max = round(sapply(data_all[c("AAQ_total", paste0("PHQ", 1:9), paste0("GAD", 1:7), "SRA_total")], max, na.rm = TRUE),
              4),
  stringsAsFactors = FALSE
)
write.csv(raw_descriptive_table, file.path(cross_table_dir, "Descriptive_Statistics_Raw_Scores.csv"), row.names = FALSE, fileEncoding = "UTF-8")

estimate_ggm <- function(df) {
  estimateNetwork(
    df,
    default = "EBICglasso",
    tuning = 0.5,
    corMethod = "cor_auto",
    corArgs = list(
      missing = "pairwise",
      forcePD = TRUE
    ),
    verbose = FALSE
  )
}

get_edge_table <- function(edge_matrix, node_map, communities_vec) {
  upper_idx <- upper.tri(edge_matrix, diag = FALSE)
  edge_df <- data.frame(
    Node1 = rownames(edge_matrix)[row(edge_matrix)[upper_idx]],
    Node2 = colnames(edge_matrix)[col(edge_matrix)[upper_idx]],
    Weight = edge_matrix[upper_idx],
    stringsAsFactors = FALSE
  ) %>%
    filter(Weight != 0) %>%
    mutate(
      AbsWeight = abs(Weight),
      Community1 = communities_vec[Node1],
      Community2 = communities_vec[Node2]
    ) %>%
    left_join(node_map %>% select(Node, Abbreviation, Full_Label), by = c("Node1" = "Node")) %>%
    rename(Node1_Abbreviation = Abbreviation, Node1_Full = Full_Label) %>%
    left_join(node_map %>% select(Node, Abbreviation, Full_Label), by = c("Node2" = "Node")) %>%
    rename(Node2_Abbreviation = Abbreviation, Node2_Full = Full_Label) %>%
    arrange(desc(AbsWeight))

  return(edge_df)
}

extract_ei_strength <- function(qgraph_obj, node_map, communities_vec) {
  cent_raw <- qgraph::centralityTable(qgraph_obj, standardized = FALSE)
  cent_z <- qgraph::centralityTable(qgraph_obj, standardized = TRUE)
  measure_names <- unique(cent_raw$measure)
  normalize_centrality_node <- function(x) {
    dplyr::recode(
      as.character(x),
      "AAQ" = "AAQ_risk",
      "SRA" = "SRA_total",
      .default = as.character(x)
    )
  }

  strength_name <- if ("Strength" %in% measure_names) "Strength" else stop("Strength not found in centralityTable.")
  ei_name <- dplyr::case_when(
    "ExpectedInfluence" %in% measure_names ~ "ExpectedInfluence",
    "OutExpectedInfluence" %in% measure_names ~ "OutExpectedInfluence",
    "InExpectedInfluence" %in% measure_names ~ "InExpectedInfluence",
    TRUE ~ NA_character_
  )
  if (is.na(ei_name)) stop("Expected Influence not found in centralityTable.")

  strength_raw <- cent_raw %>% filter(measure == strength_name) %>% select(node, value) %>% rename(Strength = value)
  strength_z <- cent_z %>% filter(measure == strength_name) %>% select(node, value) %>% rename(Strength_Z = value)
  ei_raw <- cent_raw %>% filter(measure == ei_name) %>% select(node, value) %>% rename(EI = value)
  ei_z <- cent_z %>% filter(measure == ei_name) %>% select(node, value) %>% rename(EI_Z = value)

  out <- strength_raw %>%
    left_join(strength_z, by = "node") %>%
    left_join(ei_raw, by = "node") %>%
    left_join(ei_z, by = "node") %>%
    rename(Node = node) %>%
    mutate(Node = normalize_centrality_node(Node), Community = communities_vec[Node]) %>%
    left_join(node_map, by = "Node") %>%
    select(Node, Abbreviation, Full_Label, Community, Strength, Strength_Z, EI, EI_Z)

  return(out)
}

extract_bridge_table <- function(network_obj, node_map, communities_vec) {
  br <- networktools::bridge(
    network_obj$graph,
    communities = communities_vec,
    useCommunities = "all"
  )

  out <- data.frame(
    Node = names(br$`Bridge Expected Influence (1-step)`),
    Bridge_Strength = as.numeric(br$`Bridge Strength`),
    Bridge_Betweenness = as.numeric(br$`Bridge Betweenness`),
    Bridge_Closeness = as.numeric(br$`Bridge Closeness`),
    Bridge_EI = as.numeric(br$`Bridge Expected Influence (1-step)`),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      Node = as.character(Node),
      Bridge_Strength_Z = z_score(Bridge_Strength),
      Bridge_Betweenness_Z = z_score(Bridge_Betweenness),
      Bridge_Closeness_Z = z_score(Bridge_Closeness),
      Bridge_EI_Z = z_score(Bridge_EI),
      Community = communities_vec[Node]
    ) %>%
    left_join(node_map, by = "Node") %>%
    select(
      Node, Abbreviation, Full_Label, Community,
      Bridge_Strength, Bridge_Strength_Z,
      Bridge_Betweenness, Bridge_Betweenness_Z,
      Bridge_Closeness, Bridge_Closeness_Z,
      Bridge_EI, Bridge_EI_Z
    )

  return(out)
}

get_predictability_table <- function(network_obj, data_cc, node_map, communities_vec) {
  qg_tmp <- qgraph::qgraph(network_obj$graph, DoNotPlot = TRUE)
  r2_try <- try(qgraph::centrality(qg_tmp, R2 = TRUE)$R2, silent = TRUE)

  if (!inherits(r2_try, "try-error") && !is.null(r2_try)) {
    r2_vec <- as.numeric(r2_try)
    names(r2_vec) <- colnames(data_cc)
    source_used <- "qgraph::centrality"
  } else {
    x <- scale(as.matrix(data_cc))
    fit_mgm <- mgm::mgm(
      data = x,
      type = rep("g", ncol(x)),
      level = rep(1, ncol(x)),
      k = 2,
      lambdaSel = "EBIC",
      lambdaGam = 0.5,
      pbar = FALSE
    )
    pred_obj <- mgm::predict(
      object = fit_mgm,
      data = x,
      errorCon = c("R2")
    )
    pred_df <- as.data.frame(pred_obj$error)
    r2_col <- grep("R2", names(pred_df), value = TRUE)[1]
    if (is.na(r2_col)) stop("Cannot extract R2 from mgm::predict.")
    r2_vec <- pred_df[[r2_col]]
    names(r2_vec) <- colnames(data_cc)
    source_used <- "mgm::predict"
  }

  out <- data.frame(
    Node = names(r2_vec),
    Predictability_R2 = as.numeric(r2_vec),
    Source = source_used,
    stringsAsFactors = FALSE
  ) %>%
    mutate(Node = as.character(Node), Community = communities_vec[Node]) %>%
    left_join(node_map, by = "Node") %>%
    select(Node, Abbreviation, Full_Label, Community, Predictability_R2, Source)

  return(out)
}

plot_metric_bar <- function(df, value_col, title_text, xlab_text, fill_palette, all_nodes) {
  df <- df %>%
    filter(!is.na(Abbreviation)) %>%
    distinct(Abbreviation, .keep_all = TRUE)

  missing_nodes <- setdiff(all_nodes, df$Abbreviation)
  if (length(missing_nodes) > 0) {
    empty_df <- data.frame(Abbreviation = missing_nodes, stringsAsFactors = FALSE)
    empty_df[[value_col]] <- 0
    empty_df$Community <- vapply(
      missing_nodes,
      function(x) {
        idx <- which(node_map$Abbreviation == x)
        if (length(idx) == 0) return(NA_character_)
        communities[[node_map$Node[idx][1]]]
      },
      character(1)
    )
    df <- bind_rows(df, empty_df)
  }

  df_plot <- df %>%
    arrange(.data[[value_col]]) %>%
    mutate(Abbreviation = factor(Abbreviation, levels = unique(Abbreviation)))

  ggplot(df_plot, aes(x = .data[[value_col]], y = Abbreviation, fill = Community)) +
    geom_col(width = 0.72, alpha = 0.92) +
    scale_fill_manual(values = fill_palette, drop = FALSE) +
    labs(title = title_text, x = xlab_text, y = NULL) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      legend.position = "bottom",
      legend.title = element_blank(),
      axis.text.y = element_text(face = "bold"),
      panel.grid = element_blank()
    )
}

safe_cor_stability <- function(boot_obj, stat_name) {
  out <- try(corStability(boot_obj, statistics = stat_name), silent = TRUE)
  if (inherits(out, "try-error")) return(NA_real_)
  as.numeric(out)
}

#=============================================================================
# 5. Full-sample cross-sectional network
#=============================================================================

cat("\n================ FULL-SAMPLE RISK NETWORK ================\n")
net_full <- estimate_ggm(network_data)

edge_matrix_full <- getWmat(net_full)
write.csv(edge_matrix_full, file.path(cross_table_dir, "Full_Network_Edge_Matrix.csv"), fileEncoding = "UTF-8")

edge_table_full <- get_edge_table(edge_matrix_full, node_map, communities)
write.csv(edge_table_full, file.path(cross_table_dir, "Full_Network_Edge_Table.csv"), row.names = FALSE, fileEncoding = "UTF-8")

aaq_edge_table <- edge_table_full %>%
  filter(Node1 == "AAQ_risk" | Node2 == "AAQ_risk") %>%
  arrange(desc(AbsWeight))
write.csv(aaq_edge_table, file.path(cross_table_dir, "AAQ_Risk_Direct_Edges.csv"), row.names = FALSE, fileEncoding = "UTF-8")

network_data_cc <- na.omit(network_data)
predictability_full <- get_predictability_table(
  network_obj = net_full,
  data_cc = network_data_cc,
  node_map = node_map,
  communities_vec = communities
)
write.csv(predictability_full, file.path(cross_table_dir, "Full_Network_Predictability.csv"), row.names = FALSE, fileEncoding = "UTF-8")

pred_vec <- predictability_full$Predictability_R2
names(pred_vec) <- predictability_full$Node
pred_vec <- pred_vec[colnames(network_data)]

layout_full <- qgraph::qgraph(
  net_full$graph,
  layout = "spring",
  DoNotPlot = TRUE
)$layout

pdf(file.path(cross_fig_dir, "01_Full_Risk_Network.pdf"), width = 12, height = 8)
qgraph::qgraph(
  net_full$graph,
  layout = layout_full,
  groups = feature_group,
  color = community_colors,
  labels = node_abbr,
  nodeNames = node_full_labels,
  pie = pred_vec,
  vsize = 8,
  legend = TRUE,
  legend.cex = 0.43,
  borders = FALSE,
  edge.labels = FALSE,
  minimum = 0.01,
  cut = 0,
  details = TRUE,
  title = "Full-sample aging attitude risk network"
)
dev.off()
cat("Saved: 01_Full_Risk_Network.pdf\n")

qg_full_silent <- qgraph::qgraph(net_full$graph, DoNotPlot = TRUE)
centrality_full <- extract_ei_strength(qg_full_silent, node_map, communities)
write.csv(centrality_full, file.path(cross_table_dir, "Full_Network_Centrality.csv"), row.names = FALSE, fileEncoding = "UTF-8")

bridge_full <- extract_bridge_table(net_full, node_map, communities)
write.csv(bridge_full, file.path(cross_table_dir, "Full_Network_Bridge_Centrality.csv"), row.names = FALSE, fileEncoding = "UTF-8")

p_strength <- plot_metric_bar(
  centrality_full,
  value_col = "Strength",
  title_text = "Strength",
  xlab_text = "Strength (raw)",
  fill_palette = community_colors,
  all_nodes = node_abbr
)

p_ei <- plot_metric_bar(
  centrality_full,
  value_col = "EI",
  title_text = "Expected Influence",
  xlab_text = "Expected Influence (raw)",
  fill_palette = community_colors,
  all_nodes = node_abbr
)

p_bridge_ei <- plot_metric_bar(
  bridge_full,
  value_col = "Bridge_EI",
  title_text = "Bridge Expected Influence",
  xlab_text = "Bridge Expected Influence (1-step, raw)",
  fill_palette = community_colors,
  all_nodes = node_abbr
)

pdf(file.path(cross_fig_dir, "02_Centrality_Plots_Nature.pdf"), width = 18, height = 7)
print(
  (p_strength + p_ei + p_bridge_ei) +
    patchwork::plot_layout(ncol = 3, guides = "collect") &
    theme(legend.position = "bottom", legend.title = element_blank())
)
dev.off()
cat("Saved: 02_Centrality_Plots_Nature.pdf\n")

#=============================================================================
# 6. Bootstrap accuracy and stability
#=============================================================================

cat("\n================ BOOTSTRAP ================\n")
nCores_use <- max(1, parallel::detectCores() - 1)
cat("Using cores:", nCores_use, "\n")

boot_nonpara <- bootnet(
  net_full,
  nBoots = 1000,
  nCores = nCores_use,
  type = "nonparametric",
  statistics = c("edge", "strength", "expectedInfluence", "bridgeExpectedInfluence"),
  communities = communities,
  useCommunities = "all"
)

boot_case <- bootnet(
  net_full,
  nBoots = 1000,
  nCores = nCores_use,
  type = "case",
  statistics = c("strength", "expectedInfluence", "bridgeExpectedInfluence"),
  communities = communities,
  useCommunities = "all"
)

saveRDS(boot_nonpara, file.path(cross_table_dir, "Boot_Nonparametric_Full.rds"))
saveRDS(boot_case, file.path(cross_table_dir, "Boot_CaseDropping_Full.rds"))

pdf(file.path(cross_fig_dir, "03_Bootstrap_Edge_Accuracy.pdf"), width = 12, height = 8)
plot(boot_nonpara, labels = FALSE, order = "sample")
dev.off()
cat("Saved: 03_Bootstrap_Edge_Accuracy.pdf\n")

pdf(file.path(cross_fig_dir, "04_Bootstrap_Edge_Difference.pdf"), width = 12, height = 8)
plot(boot_nonpara, "edge", plot = "difference", onlyNonZero = TRUE, order = "sample")
dev.off()
cat("Saved: 04_Bootstrap_Edge_Difference.pdf\n")

pdf(file.path(cross_fig_dir, "05_Case_Dropping_Stability.pdf"), width = 12, height = 8)
plot(
  boot_case,
  statistics = c("strength", "expectedInfluence", "bridgeExpectedInfluence")
)
dev.off()
cat("Saved: 05_Case_Dropping_Stability.pdf\n")

cs_table <- data.frame(
  Statistic = c("Strength", "ExpectedInfluence", "BridgeExpectedInfluence"),
  CS_Coefficient = c(
    safe_cor_stability(boot_case, "strength"),
    safe_cor_stability(boot_case, "expectedInfluence"),
    safe_cor_stability(boot_case, "bridgeExpectedInfluence")
  ),
  stringsAsFactors = FALSE
)
write.csv(cs_table, file.path(cross_table_dir, "Full_Network_CS_Coefficients.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(cs_table)

#=============================================================================
# 7. Network intervention simulation: full-sample 18-node network
#=============================================================================

run_nira_analysis_ggm <- function(data, network_object, intervention_strength = 1.0, seed = 42) {
  set.seed(seed)
  pcor_matrix <- network_object$graph
  cov_matrix <- cov(data, use = "pairwise.complete.obs")
  baseline_means <- colMeans(data, na.rm = TRUE)
  baseline_total_mean <- sum(baseline_means)
  node_sds <- apply(data, 2, sd, na.rm = TRUE)

  results <- lapply(seq_along(network_vars), function(i) {
    node <- network_vars[i]
    connected_effect <- pcor_matrix[i, ]
    connected_effect[i] <- 0
    propagated_change <- -intervention_strength * connected_effect
    propagated_change[is.na(propagated_change)] <- 0

    simulated_means <- baseline_means + propagated_change
    simulated_means[i] <- baseline_means[i] - intervention_strength

    data.frame(
      node = node,
      baseline_mean_score = baseline_means[i],
      baseline_sd = node_sds[i],
      baseline_total_mean = baseline_total_mean,
      simulated_total_mean = sum(simulated_means),
      effect_allev = baseline_total_mean - sum(simulated_means),
      stringsAsFactors = FALSE
    )
  })

  results_df <- do.call(rbind, results) %>%
    left_join(node_map, by = c("node" = "Node")) %>%
    mutate(Community = communities[node]) %>%
    select(node, Abbreviation, Full_Label, Community, everything()) %>%
    arrange(desc(effect_allev))

  return(list(
    results = results_df,
    baseline = list(mean = baseline_total_mean, node_means = baseline_means),
    pcor_matrix = pcor_matrix,
    cov_matrix = cov_matrix,
    node_sds = node_sds,
    network = network_object
  ))
}

plot_nira_results <- function(nira_result, output_dir) {
  results_df <- nira_result$results
  baseline_mean <- nira_result$baseline$mean
  top_n <- min(10, nrow(results_df))
  plot_data <- results_df[1:top_n, ]
  plot_data$Abbreviation <- factor(plot_data$Abbreviation, levels = rev(plot_data$Abbreviation))

  p <- ggplot(plot_data, aes(x = effect_allev, y = Abbreviation, fill = Community)) +
    geom_col(width = 0.72, alpha = 0.92) +
    scale_fill_manual(values = community_colors, drop = FALSE) +
    labs(
      title = "Top 10 Simulated Intervention Targets",
      subtitle = sprintf("Baseline total standardized risk burden: %.4f", baseline_mean),
      x = "Estimated Reduction in Total Standardized Risk Burden",
      y = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      axis.text.y = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid = element_blank()
    )

  ggsave(file.path(output_dir, "01_NIRA_Top10_Targets.pdf"), p, width = 9, height = 6)
  ggsave(file.path(output_dir, "01_NIRA_Top10_Targets.png"), p, width = 9, height = 6, dpi = 300)
  return(p)
}

bootstrap_ei_bei_ggm <- function(data, n_boot = 500, seed = 42) {
  set.seed(seed)
  ei_list <- list()
  bei_list <- list()

  for (i in 1:n_boot) {
    if (i %% 50 == 0) cat(sprintf("  NIRA EI/BEI bootstrap: %d/%d\n", i, n_boot))
    boot_indices <- sample(seq_len(nrow(data)), nrow(data), replace = TRUE)
    data_boot <- data[boot_indices, ]
    tryCatch({
      net_boot <- estimate_ggm(data_boot)
      weights <- getWmat(net_boot)

      ei <- colSums(weights, na.rm = TRUE)
      ei_list[[length(ei_list) + 1]] <- ei

      bei <- numeric(ncol(weights))
      names(bei) <- colnames(weights)
      for (node in colnames(weights)) {
        other_communities <- names(communities)[communities != communities[node]]
        bei[node] <- sum(weights[node, other_communities], na.rm = TRUE)
      }
      bei_list[[length(bei_list) + 1]] <- bei
    }, error = function(e) {
      NULL
    })
  }

  ei_mat <- do.call(rbind, ei_list)
  bei_mat <- do.call(rbind, bei_list)

  summary_df <- data.frame(
    node = colnames(ei_mat),
    EI_mean = colMeans(ei_mat, na.rm = TRUE),
    EI_CI_lower = apply(ei_mat, 2, quantile, probs = 0.025, na.rm = TRUE),
    EI_CI_upper = apply(ei_mat, 2, quantile, probs = 0.975, na.rm = TRUE),
    BEI_mean = colMeans(bei_mat, na.rm = TRUE),
    BEI_CI_lower = apply(bei_mat, 2, quantile, probs = 0.025, na.rm = TRUE),
    BEI_CI_upper = apply(bei_mat, 2, quantile, probs = 0.975, na.rm = TRUE),
    stringsAsFactors = FALSE
  ) %>%
    left_join(node_map, by = c("node" = "Node")) %>%
    mutate(Community = communities[node]) %>%
    select(node, Abbreviation, Full_Label, Community, everything())

  return(list(summary = summary_df, ei_bootstrap = ei_mat, bei_bootstrap = bei_mat))
}

cat("\n================ NIRA ================\n")
nira_full <- run_nira_analysis_ggm(
  data = network_data,
  network_object = net_full,
  intervention_strength = 1.0,
  seed = 42
)

write.csv(nira_full$results, file.path(nira_table_dir, "NIRA_GGM_results_full_sample.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(nira_full$results[1:min(10, nrow(nira_full$results)), ], file.path(nira_table_dir, "NIRA_GGM_top10_full_sample.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(nira_full$pcor_matrix, file.path(nira_table_dir, "GGM_pcor_matrix_full_sample.csv"), fileEncoding = "UTF-8")
write.csv(nira_full$cov_matrix, file.path(nira_table_dir, "GGM_cov_matrix_full_sample.csv"), fileEncoding = "UTF-8")

plot_nira_results(nira_full, nira_fig_dir)

boot_ei_bei <- bootstrap_ei_bei_ggm(data = network_data, n_boot = 500, seed = 42)
write.csv(boot_ei_bei$summary, file.path(nira_table_dir, "EI_BEI_GGM_summary_full_sample.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(boot_ei_bei$ei_bootstrap, file.path(nira_table_dir, "EI_bootstrap_matrix_full_sample.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(boot_ei_bei$bei_bootstrap, file.path(nira_table_dir, "BEI_bootstrap_matrix_full_sample.csv"), row.names = FALSE, fileEncoding = "UTF-8")

ei_median <- median(boot_ei_bei$summary$EI_mean, na.rm = TRUE)
bei_median <- median(boot_ei_bei$summary$BEI_mean, na.rm = TRUE)

p_ei_bei <- boot_ei_bei$summary %>%
  ggplot(aes(x = EI_mean, y = BEI_mean, color = Community)) +
  geom_vline(xintercept = ei_median, linetype = "dashed", color = "gray50", alpha = 0.6) +
  geom_hline(yintercept = bei_median, linetype = "dashed", color = "gray50", alpha = 0.6) +
  geom_point(size = 4, alpha = 0.75) +
  geom_text(aes(label = Abbreviation), hjust = -0.15, vjust = 0.5, size = 3, show.legend = FALSE) +
  scale_color_manual(values = community_colors, drop = FALSE) +
  labs(
    title = "EI-BEI Classification",
    x = "Expected Influence",
    y = "Bridge Expected Influence",
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "bottom",
    panel.grid = element_blank()
  )

ggsave(file.path(nira_fig_dir, "02_EI_BEI_Classification.pdf"), p_ei_bei, width = 10, height = 8)
ggsave(file.path(nira_fig_dir, "02_EI_BEI_Classification.png"), p_ei_bei, width = 10, height = 8, dpi = 300)

#=============================================================================
# 8. Integrated workbook and documentation
#=============================================================================

wb <- createWorkbook()
addWorksheet(wb, "Node_Label_Map")
writeData(wb, "Node_Label_Map", node_map)
addWorksheet(wb, "Score_Range_Check")
writeData(wb, "Score_Range_Check", range_check)
addWorksheet(wb, "Standardization_Check")
writeData(wb, "Standardization_Check", standardization_check)
addWorksheet(wb, "Missingness")
writeData(wb, "Missingness", missing_table)
addWorksheet(wb, "Raw_Descriptives")
writeData(wb, "Raw_Descriptives", raw_descriptive_table)
addWorksheet(wb, "Standardized_Descriptives")
writeData(wb, "Standardized_Descriptives", descriptive_table)
addWorksheet(wb, "Edge_Table")
writeData(wb, "Edge_Table", edge_table_full)
addWorksheet(wb, "AAQ_Risk_Edges")
writeData(wb, "AAQ_Risk_Edges", aaq_edge_table)
addWorksheet(wb, "Predictability")
writeData(wb, "Predictability", predictability_full)
addWorksheet(wb, "Centrality")
writeData(wb, "Centrality", centrality_full)
addWorksheet(wb, "Bridge_Centrality")
writeData(wb, "Bridge_Centrality", bridge_full)
addWorksheet(wb, "CS_Coefficients")
writeData(wb, "CS_Coefficients", cs_table)
addWorksheet(wb, "NIRA_Full_Ranking")
writeData(wb, "NIRA_Full_Ranking", nira_full$results)
addWorksheet(wb, "NIRA_Top10")
writeData(wb, "NIRA_Top10", nira_full$results[1:min(10, nrow(nira_full$results)), ])
addWorksheet(wb, "EI_BEI_Summary")
writeData(wb, "EI_BEI_Summary", boot_ei_bei$summary)
saveWorkbook(wb, file.path(result_dir, "aging_attitude_risk_network_results.xlsx"), overwrite = TRUE)

file_dictionary <- data.frame(
  Module = c(
    rep("Cross-sectional network", 13),
    rep("Network intervention", 8),
    rep("Summary", 3),
    "Root"
  ),
  File = c(
    "01_cross_sectional_network/figures/01_Full_Risk_Network.pdf",
    "01_cross_sectional_network/figures/02_Centrality_Plots_Nature.pdf",
    "01_cross_sectional_network/figures/03_Bootstrap_Edge_Accuracy.pdf",
    "01_cross_sectional_network/figures/04_Bootstrap_Edge_Difference.pdf",
    "01_cross_sectional_network/figures/05_Case_Dropping_Stability.pdf",
    "01_cross_sectional_network/tables/Node_Label_Map.csv",
    "01_cross_sectional_network/tables/Standardization_Check.csv",
    "01_cross_sectional_network/tables/Full_Network_Edge_Matrix.csv",
    "01_cross_sectional_network/tables/Full_Network_Edge_Table.csv",
    "01_cross_sectional_network/tables/AAQ_Risk_Direct_Edges.csv",
    "01_cross_sectional_network/tables/Full_Network_Centrality.csv",
    "01_cross_sectional_network/tables/Full_Network_Bridge_Centrality.csv",
    "01_cross_sectional_network/tables/Full_Network_CS_Coefficients.csv",
    "02_network_intervention/figures/01_NIRA_Top10_Targets.pdf",
    "02_network_intervention/figures/01_NIRA_Top10_Targets.png",
    "02_network_intervention/figures/02_EI_BEI_Classification.pdf",
    "02_network_intervention/figures/02_EI_BEI_Classification.png",
    "02_network_intervention/tables/NIRA_GGM_results_full_sample.csv",
    "02_network_intervention/tables/NIRA_GGM_top10_full_sample.csv",
    "02_network_intervention/tables/GGM_pcor_matrix_full_sample.csv",
    "02_network_intervention/tables/EI_BEI_GGM_summary_full_sample.csv",
    "03_summary/README_results.md",
    "03_summary/result_interpretation.txt",
    "03_summary/file_dictionary.xlsx",
    "aging_attitude_risk_network_results.xlsx"
  ),
  Description = c(
    "Main full-sample risk network figure with node predictability pies.",
    "Strength, expected influence, and bridge expected influence plots.",
    "Nonparametric bootstrap edge accuracy plot.",
    "Bootstrap edge difference plot.",
    "Case-dropping centrality stability plot.",
    "Node abbreviations, full labels, and order.",
    "Mean, SD, and AAQ_risk reverse-standardization checks.",
    "18 by 18 estimated edge-weight matrix.",
    "Sorted nonzero edge table.",
    "Edges directly connected with AAQ_risk.",
    "Node strength and expected influence.",
    "Bridge centrality indices.",
    "CS coefficients for centrality stability.",
    "Top 10 simulated intervention target figure.",
    "PNG version of the NIRA Top 10 figure.",
    "EI-BEI classification figure.",
    "PNG version of EI-BEI classification figure.",
    "Complete 18-node NIRA ranking.",
    "Top 10 NIRA target table.",
    "Partial correlation matrix used for NIRA.",
    "Bootstrap summary of EI and BEI.",
    "Plain-language guide to methods and output folders.",
    "Chinese interpretation of key results.",
    "Excel file dictionary for all major output files.",
    "Integrated workbook of major tables."
  ),
  stringsAsFactors = FALSE
)

file_dict_wb <- createWorkbook()
addWorksheet(file_dict_wb, "File_Dictionary")
writeData(file_dict_wb, "File_Dictionary", file_dictionary)
saveWorkbook(file_dict_wb, file.path(summary_dir, "file_dictionary.xlsx"), overwrite = TRUE)

top_edges <- head(edge_table_full, min(10, nrow(edge_table_full)))
top_aaq_edges <- head(aaq_edge_table, min(10, nrow(aaq_edge_table)))
top_centrality_strength <- head(centrality_full %>% arrange(desc(Strength)), min(5, nrow(centrality_full)))
top_centrality_ei <- head(centrality_full %>% arrange(desc(EI)), min(5, nrow(centrality_full)))
top_bridge_ei <- head(bridge_full %>% arrange(desc(Bridge_EI)), min(5, nrow(bridge_full)))
top_nira <- head(nira_full$results, min(10, nrow(nira_full$results)))

format_edge_lines <- function(df) {
  if (nrow(df) == 0) return("- No nonzero edges.")
  paste0(
    "- ", df$Node1_Abbreviation, " (", df$Node1_Full, ") -- ",
    df$Node2_Abbreviation, " (", df$Node2_Full, "): weight = ",
    round(df$Weight, 4)
  )
}

format_node_lines <- function(df, value_col) {
  if (nrow(df) == 0) return("- No available nodes.")
  paste0(
    "- ", df$Abbreviation, " (", df$Full_Label, "): ",
    value_col, " = ", round(df[[value_col]], 4)
  )
}

format_nira_lines <- function(df) {
  if (nrow(df) == 0) return("- No available NIRA results.")
  paste0(
    "- ", seq_len(nrow(df)), ". ", df$Abbreviation, " (", df$Full_Label,
    "): estimated reduction = ", round(df$effect_allev, 4)
  )
}

readme_lines <- c(
  "# Aging Attitude Risk Network Analysis Results",
  "",
  paste0("- Project root: ", project_root),
  paste0("- Result directory: ", result_dir),
  "- Data source: codex file/analysis/cleaned_network_data.csv.",
  "- Main nodes: AAQ_risk, PHQ1-PHQ9, GAD1-GAD7, and SRA_total.",
  "- AAQ_risk was computed as -1 * scale(AAQ_total), so higher values indicate greater aging attitude risk.",
  "- All 18 network and NIRA nodes were standardized before analysis.",
  "- Network estimation: EBICglasso, tuning = 0.5, cor_auto, pairwise missing handling.",
  "- Network intervention simulation: full-sample 18-node network only; intervention strength = 1 SD.",
  "- The network edges are conditional associations, not causal effects.",
  "- NIRA results are model-based simulated priorities and should not be interpreted as real-world intervention effects.",
  "",
  "## Folder structure",
  "- 01_cross_sectional_network: main network figures and network-analysis tables.",
  "- 02_network_intervention: NIRA figures and simulated intervention tables.",
  "- 03_summary: readable method notes, result interpretation, and file dictionary.",
  "- aging_attitude_risk_network_results.xlsx: integrated workbook of major tables."
)
writeLines(readme_lines, file.path(summary_dir, "README_results.md"), useBytes = TRUE)

interpretation_lines <- c(
  "老化态度风险与心理症状横断面网络分析及模拟干预结果解读",
  "",
  "一、分析设定",
  paste0("本次分析使用总样本，样本量为 ", nrow(network_data), "。网络包括 18 个标准化节点：AAQ_risk、PHQ1-PHQ9、GAD1-GAD7 和 SRA_total。"),
  "AAQ_risk 由 AAQ_total 反向标准化得到，分数越高表示老化态度风险越高。所有节点在进入网络和 NIRA 前均已标准化，因此 NIRA 中降低 1 个单位可理解为降低 1 个标准差。",
  "",
  "二、AAQ_risk 的直接连接",
  if (nrow(top_aaq_edges) > 0) "AAQ_risk 与以下节点存在非零直接边，说明在控制其他节点后仍存在条件关联：" else "AAQ_risk 未估计出非零直接边。",
  format_edge_lines(top_aaq_edges),
  "",
  "三、全网络最强边",
  "全网络中绝对权重最大的边如下：",
  format_edge_lines(top_edges),
  "",
  "四、中心性和桥接中心性",
  "Strength 排名前五的节点：",
  format_node_lines(top_centrality_strength, "Strength"),
  "",
  "Expected Influence 排名前五的节点：",
  format_node_lines(top_centrality_ei, "EI"),
  "",
  "Bridge Expected Influence 排名前五的节点：",
  format_node_lines(top_bridge_ei, "Bridge_EI"),
  "",
  "注意：AAQ_risk 和 SRA_total 均为单节点社区，桥接中心性应作为探索性指标解释。",
  "",
  "五、网络模拟干预结果",
  "NIRA 基于总样本 18 节点网络逐一模拟降低每个节点 1 个标准差，并估计整体标准化风险网络负担的下降幅度。排名前十的模拟干预靶点为：",
  format_nira_lines(top_nira),
  "",
  "六、解释边界",
  "本研究为横断面网络分析。网络边表示条件相关，不代表因果方向。NIRA 结果是基于当前网络结构的模拟优先级，不能直接解释为真实干预效果。后续论文写作应将其表述为探索性、模型驱动的潜在靶点排序。"
  ,
  "此外，EBICglasso 在本次运行中提示选择了较密集的正则化网络，因此对非常小的边权应谨慎解释。论文中建议重点报告 AAQ_risk 的主要直接连接、绝对权重较大的边、稳定性指标和 NIRA 排名前列节点，而不对极小边作过度解释。"
)
writeLines(interpretation_lines, file.path(summary_dir, "result_interpretation.txt"), useBytes = TRUE)
writeLines(interpretation_lines, file.path(summary_dir, "结果解读.txt"), useBytes = TRUE)

run_notes <- c(
  "# Run notes",
  "",
  paste0("- Project root: ", project_root),
  paste0("- Result directory: ", result_dir),
  paste0("- Data file: ", data_path),
  "- Analysis type: full-sample cross-sectional risk network + full-sample NIRA.",
  "- Network comparison was intentionally removed from this analysis.",
  "- Nodes were standardized before network estimation and NIRA.",
  "- AAQ_risk = -1 * scale(AAQ_total).",
  "- Bootstrap settings: network nBoots = 1000; NIRA EI/BEI n_boot = 500."
)
writeLines(run_notes, file.path(result_dir, "run_notes.md"), useBytes = TRUE)

cat("\n================ ANALYSIS FINISHED ================\n")
cat("Main outputs saved to:\n")
cat(result_dir, "\n")
cat("Integrated workbook:\n")
cat(file.path(result_dir, "aging_attitude_risk_network_results.xlsx"), "\n")
cat("Readable interpretation:\n")
cat(file.path(summary_dir, "result_interpretation.txt"), "\n")
cat("===================================================\n")
