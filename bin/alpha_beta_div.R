#!/usr/bin/env Rscript

# -------------------------------
# Alpha and Beta diversity
# Written by Karla Ruiz and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------

#BiocManager::install("microbiome")
#BiocManager::install("MicrobiotaProcess")
#devtools::install_github("microsud/microbiomeutilities")
#devtools::install_github("thomasp85/patchwork")
#remotes::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")

# ----- Load libraries -----
suppressMessages(library(phyloseq))
suppressMessages(library(microbiomeutilities))
suppressMessages(library(microbiome))
suppressMessages(library(patchwork))
suppressMessages(library(tidyverse))
suppressMessages(library(ggpubr))
suppressMessages(library(viridis))
suppressMessages(library(MicrobiotaProcess))
suppressMessages(library(optparse))
suppressMessages(library(vegan))
suppressMessages(library(rlang))
suppressMessages(library(RColorBrewer))
suppressMessages(library(pairwiseAdonis))

#----- Input files -----
# Parse the command-line arguments
parser <- OptionParser(usage = "%prog [options] phyloseq condition_column",
                       option_list = list(
                         make_option("--multiregion", action = "store_true", default = FALSE,
                                     help = "Data from ampliseq --multiregion (SIDLE): skip Chao1 and UniFrac")),
                       description = "-----------------------------------------------------------
  Description: This script performs alpha and beta diversity analyses.
  Required input:
     1. physeq.RDS: Phyloseq object.
     2. Condition column: the name of the column in the metadata file that contains the condition to be tested.
                        -----------------------------------------------------------")

arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)
multiregion <- arguments$options$multiregion

# Check if required arguments are provided
if (length(arguments$args) < 2) {
  stop("Error: Phyloseq object and column name from the metadata file are required.")
}

# Use the arguments
phylo_obj<- arguments$args[1]
cond_test<- arguments$args[2]

#---- Importing data ----
#ps <- readRDS("./nfdata/taxonomic_composition/physeq.RDS")
ps <- readRDS(phylo_obj)

# SIDLE: ampliseq drops features < 5 reads before reconstruction (no singletons for Chao1)
use_chao1   <- !multiregion
use_unifrac <- !is.null(phy_tree(ps, errorIfNULL = FALSE))

#Set up
groups_info <- cond_test
groups_names <- unique(ps@sam_data[[cond_test]])

group_levels <- levels(as.factor(sample_data(ps)[[groups_info]]))
#group_cols <- setNames(viridis(length(group_levels), option = "D"), group_levels)
n_cols <- length(groups_names)
group_cols <- setNames(if (n_cols <= 8) brewer.pal(8, "Set2")[seq_len(n_cols)] else colorRampPalette(brewer.pal(8, "Set2"))(n_cols), group_levels)
sample_data(ps)[[groups_info]] <- factor(sample_data(ps)[[groups_info]],
                                         levels = names(group_cols))

if (!cond_test %in% colnames(sample_data(ps))) {
  stop(paste("Column", cond_test, "does not exist in sample_data(ps)"))
}                                         

#Folder paths
alpha_divs_folder <- "./alpha_diversity"
dir.create(alpha_divs_folder, recursive = TRUE, showWarnings = FALSE)

# ---- Alpha Diversity ----
tax_levels <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

# Remove empty taxas
ps_clean <- subset_taxa(ps, !apply(is.na(tax_table(ps)) | tax_table(ps) == "", 1, all))

# remove empty samples
if (any(sample_sums(ps_clean) == 0)) {
  removed <- sample_names(ps_clean)[sample_sums(ps_clean) == 0]
  cat("Empty samples were removed:", removed, "\n")
  
  ps_clean <- prune_samples(sample_sums(ps_clean) > 0, ps_clean)
}
sum(sample_sums(ps_clean) == 0)

# -------------------------------
# Alfa diversity per condition
# -------------------------------
div_alfa <- alpha(ps_clean, index = "all")
meta_ps <- meta(ps_clean)

div_alfa <- div_alfa %>%
  rownames_to_column("sample")

div_meta <- merge(div_alfa, meta_ps, by = "sample")
if (!use_chao1) div_meta$chao1 <- NULL
write.csv(div_meta, file.path(alpha_divs_folder, "alpha_diversity.csv"), row.names = FALSE)

interest_index <- c("chao1", "observed", "diversity_shannon", "diversity_gini_simpson", groups_info)
index_names <- c("Chao1", "Observed ASVs", "Shannon", "Gini-Simpson", groups_info)

if (!use_chao1) { interest_index <- interest_index[-1]; index_names <- index_names[-1] }
div <- div_meta %>% select(all_of(interest_index))
colnames(div) <- index_names

div_long <- div %>%
  pivot_longer(cols = -all_of(groups_info), names_to = "Index", values_to = "Value")

#With error bars 
plots_err <- list()

for (i in unique(div_long$Index)) {
  tmp <- div_long %>% filter(Index == i)
  
  #Adjust angle based on number of groups
  n_groups <- length(unique(tmp[[groups_info]]))
  
  angle_x <- ifelse(n_groups <= 5, 0,
                    ifelse(n_groups <= 10, 30,
                           ifelse(n_groups <= 20, 45, 60)))
  
  p <- tryCatch({
    ggboxplot(tmp, x = groups_info, y = "Value",
              fill = groups_info, palette = group_cols) +
      #rotate_x_text() +
      rotate_x_text(angle = angle_x, hjust = 1) +
      #rremove("x.text") +
      labs(title = i, y = i, x = "") +
      stat_compare_means(method = "kruskal.test", label.y.npc = "top") +
      stat_compare_means(method = "wilcox.test",
                         comparisons = combn(groups_names, 2, simplify = FALSE),
                         label = "p.signif") +
      theme(legend.position = "none")
  }, error = function(e) {
    message("Error while creating ", i, "plot : ", e$message)
    return(ggplot() + labs(title = paste("Error ", i)))
  })
  
  plots_err[[i]] <- p
}

# Export combined plot with dynamic width
max_groups <- max(sapply(plots_err, function(p) length(unique(p$data[[groups_info]]))))

# Set width based on number of groups, with limits
width_plot <- max(10, min(40, max_groups * 1))  # 1 inch per group, min 10, max 40

# Set height based on number of rows
n_rows <- ceiling(length(plots_err)/2)   # si ncol = 2
height_plot <- n_rows * 5

combined_plot_err <- ggarrange(plotlist = plots_err, ncol = 2, nrow = 2)
ggsave(file.path(alpha_divs_folder, "alpha_diversity_indices_errorbar.png"), plot = combined_plot_err, width = width_plot, height = height_plot, dpi = 300)
ggsave(file.path(alpha_divs_folder, "alpha_diversity_indices_errorbar.pdf"), plot = combined_plot_err, width = width_plot, height = height_plot)

plots <- list()

for (i in unique(div_long$Index)) {
  tmp <- div_long %>% filter(Index == i)
  
  #Adjust angle based on number of groups
  n_groups <- length(unique(tmp[[groups_info]]))
  
  angle_x <- ifelse(n_groups <= 5, 0,
                    ifelse(n_groups <= 10, 30,
                           ifelse(n_groups <= 20, 45, 60)))
  
  p <- tryCatch({
    ggboxplot(tmp, x = groups_info, y = "Value",
              fill = groups_info, palette = group_cols) +
      #rotate_x_text() +
      #rremove("x.text") +
      rotate_x_text(angle = angle_x, hjust = 1) +
      labs(title = i, y = i, x = "") +
      theme(legend.position = "none")
  }, error = function(e) {
    message("Error while creating ", i, "plot : ", e$message)
    return(ggplot() + labs(title = paste("Error ", i)))
  })
  
  plots[[i]] <- p
}
# Export combined plot with dynamic width
max_groups <- max(sapply(plots, function(p) length(unique(p$data[[groups_info]]))))

# Set width based on number of groups, with limits
width_plot <- max(10, min(40, max_groups * 1))  # 1 inch per group, min 10, max 40

# Set height based on number of rows
n_rows <- ceiling(length(plots)/2)   # si ncol = 2
height_plot <- n_rows * 5

combined_plot <- ggarrange(plotlist = plots, ncol = 2, nrow = 2)
ggsave(file.path(alpha_divs_folder, "alpha_diversity_indices.png"), plot = combined_plot, width = width_plot, height = height_plot, dpi = 300)
ggsave(file.path(alpha_divs_folder, "alpha_diversity_indices.pdf"), plot = combined_plot, width = width_plot, height = height_plot)

# -------------------------------
# Stats per index
# -------------------------------
stats_results <- lapply(unique(div_long$Index), function(idx) {
  tmp <- div_long %>% filter(Index == idx)
  
  tryCatch({
    norm_test <- shapiro.test(tmp$Value)$p.value
    test_type <- ifelse(norm_test > 0.05, "ANOVA", "Kruskal-Wallis")
    
    p_val <- if (test_type == "ANOVA") {
      summary(aov(Value ~ get(groups_info), data = tmp))[[1]][["Pr(>F)"]][1]
    } else {
      kruskal.test(Value ~ get(groups_info), data = tmp)$p.value
    }
    
    sig <- case_when(
      p_val <= 0.001 ~ "***",
      p_val <= 0.01  ~ "**",
      p_val <= 0.05  ~ "*",
      TRUE           ~ "ns"
    )
    
    data.frame(Index = idx, Test = test_type, p_value = p_val, Significance = sig)
  }, error = function(e) {
    message("Error ", idx, ": ", e$message)
    return(data.frame(Index = idx, Test = NA, p_value = NA, Significance = NA))
  })
}) %>% bind_rows()

write.csv(stats_results, file.path(alpha_divs_folder, "alpha_diversity_stats_global.csv"), row.names = FALSE)

# -------------------------------
# Stats per pairs 
# -------------------------------
pairwise_results <- list()

for (idx in unique(div_long$Index)) {
  tmp <- div_long %>% filter(Index == idx)
  
  pw_df <- tryCatch({
    test <- pairwise.wilcox.test(tmp$Value, tmp[[groups_info]], p.adjust.method = "BH")
    as.data.frame(as.table(test$p.value)) %>%
      filter(!is.na(Freq)) %>%
      rename(Group1 = Var1, Group2 = Var2, p_value = Freq) %>%
      mutate(Index = idx)
  }, error = function(e) {
    message("Pairwise error for", idx, ": ", e$message)
    return(NULL)
  })
  
  if (!is.null(pw_df)) {
    pairwise_results[[idx]] <- pw_df
  }
}

pairwise_df <- bind_rows(pairwise_results) %>%
  mutate(Significance = case_when(
    p_value <= 0.001 ~ "***",
    p_value <= 0.01 ~ "**",
    p_value <= 0.05 ~ "*",
    TRUE ~ "ns"
  ))


write.csv(pairwise_df, file.path(alpha_divs_folder, "alpha_diversity_pairwise_stats.csv"), row.names = FALSE)

# Shapiro test per group
shapiro_output <- tryCatch({
  by(div_long$Value, div_long[[groups_info]], shapiro.test)
}, error = function(e) {
  message("Error Shapiro test: ", e$message)
  return(NULL)
})

capture.output(shapiro_output, file =  file.path(alpha_divs_folder, "alpha_shapiro_test_per_group.txt"))

# -------------------------------
# Richness
# -------------------------------
mdg_samps <- tryCatch({
  merge_samples(ps_clean, groups_info)
}, error = function(e) {
  stop("Error merging samples: ", e$message)
})

sample_data(mdg_samps)[[groups_info]] <- factor(sample_names(mdg_samps))

rich_measures <- c("Chao1", "Observed", "Shannon", "InvSimpson")
if (!use_chao1) rich_measures <- setdiff(rich_measures, "Chao1")

richness_plot <- tryCatch({
  plot_richness(mdg_samps, color = groups_info, measures = rich_measures) +
    geom_point(size = 5, alpha = 0.7) +
    scale_color_manual(values = group_cols) + theme_bw() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Alpha Diversity", x = "", y = "Index")
}, error = function(e) {
  message("Error while plotting merged samples: ", e$message)
  return(ggplot() + labs(title = "Error in plot merged samples"))
})

# Save plot
n_samples <- length(unique(sample_data(mdg_samps)[[groups_info]]))
width_plot <- max(10, n_samples * 1)  # 1 inch per sample, minimum 10 inches

# Adjust height based on number of metrics
n_metrics <- length(rich_measures)  # o el número de índices que estás mostrando
height_plot <- max(6, n_metrics * 1.5)

ggsave(filename = file.path(alpha_divs_folder, "alpha_diversity_merged.png"),
       plot = richness_plot, width = width_plot, height = height_plot, dpi = 300)

ggsave(filename = file.path(alpha_divs_folder, "alpha_diversity_merged.pdf"),
       plot = richness_plot, width = width_plot, height = height_plot)


# ---- Beta Diversity ----
#Folders paths 
beta_divs_folder <- "./beta_diversity"
pcoa_folder <- file.path(beta_divs_folder, paste0("pcoa"))
nmds_folder <- file.path(beta_divs_folder, paste0("nmds"))
permanova_folder <- file.path(beta_divs_folder, paste0("permanova"))
beta_disp_folder <- file.path(beta_divs_folder, paste0("beta_dispersion"))

dir.create(beta_divs_folder, showWarnings = FALSE, recursive = TRUE)
dir.create(pcoa_folder, showWarnings = FALSE, recursive = TRUE)
dir.create(nmds_folder, showWarnings = FALSE, recursive = TRUE)
dir.create(permanova_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(beta_disp_folder, recursive = TRUE, showWarnings = FALSE)

nice_names <- c(bray = "Bray-Curtis",
                jaccard = "Jaccard",
                unifrac = "UniFrac",
                unifrac_weighted = "UniFrac Weighted"
)

# -------------------------------
# PCoA
# -------------------------------
#dist_methods <- c("bray", "jaccard", "unifrac", "unifrac_weighted")
dist_methods <- c("bray", "jaccard", if (use_unifrac) c("unifrac", "unifrac_weighted"))
pcoa_plots <- list()

for (method in dist_methods) {
  file_suffix <- gsub("_", "", method)
  
  tryCatch({
    pcoa_result <- get_pcoa(obj = ps_clean,
                            distmethod = ifelse(method %in% c("unifrac", "unifrac_weighted"), "unifrac", method),
                            method = "hellinger",
                            weighted = (method == "unifrac_weighted"))
    
    p <- ggordpoint(obj = pcoa_result, biplot = TRUE, speciesannot = FALSE,
                    factorNames = groups_info, ellipse = TRUE) +
      scale_color_manual(values = group_cols) +
      scale_fill_manual(values = group_cols) +
      theme_classic() +
      ggtitle(paste("PCoA -", nice_names[method]))
    
    ggsave(file.path(pcoa_folder, paste0("pcoa_", file_suffix, ".png")),
           plot = p, width = 10, height = 10, dpi = 300)
    ggsave(file.path(pcoa_folder, paste0("pcoa_", file_suffix, ".pdf")),
           plot = p, width = 10, height = 10)
    
    pcoa_plots[[method]] <- p
  }, error = function(e) {
    message("Error in PCoA method ", method, ": ", e$message)
  })
}

pcoa_all_plot <- ggarrange(plotlist = pcoa_plots, ncol = 2, nrow = 2, common.legend = TRUE, legend = "bottom")
ggsave(file.path(pcoa_folder, "pcoa_all_methods.png"), plot = pcoa_all_plot, width = 16, height = 12, dpi = 300)
ggsave(file.path(pcoa_folder, "pcoa_all_methods.pdf"), plot = pcoa_all_plot, width = 16, height = 12)

# -------------------------------
# NMDS
# -------------------------------
nmds_methods <- list(
  bray = list(dist = "bray"),
  jaccard = list(dist = "jaccard", binary = TRUE),
  unifrac = list(dist = "unifrac", weighted = FALSE),
  unifrac_weighted = list(dist = "unifrac", weighted = TRUE)
)

nmds_methods <- nmds_methods[dist_methods]

nmds_plots <- list()
all_coords_list <- list()

for (method in names(nmds_methods)) {
  params <- nmds_methods[[method]]
  
  args <- list(ps_clean, method = "NMDS", distance = params$dist)
  if (!is.null(params$binary)) args$binary <- params$binary
  if (!is.null(params$weighted)) args$weighted <- params$weighted
  
  tryCatch({
    nmds_ord <- do.call(ordinate, args)
    
    #coords for plotting
    coords <- scores(nmds_ord, display = "sites")
    all_coords_list[[method]] <- coords
    
    # Dynamic shapes
    n_groups <- length(unique(sample_data(ps_clean)[[groups_info]]))
    shapes <- rep(0:25, length.out = n_groups)
    
    p <- plot_ordination(ps_clean, nmds_ord, color = groups_info, shape = groups_info) +
      geom_point(size = 2.5) +
      #scale_fill_manual(values = group_cols) +
      scale_color_manual(values = group_cols) +
      scale_shape_manual(values = shapes) +
      theme_classic() +
      ggtitle(paste("NMDS -", nice_names[method]))
    
    nmds_plots[[method]] <- p
    
    # #Adjust size of the plot based on number of groups
    coords <- scores(nmds_ord, display = "sites")
    write.table(coords, file = file.path(nmds_folder, paste0("nmds_", method, "_scores.txt")),
                sep = "\t", quote = FALSE)
  }, error = function(e) {
    message("Error in NMDS method ", method, ": ", e$message)
  })
}

all_coords <- do.call(rbind, all_coords_list)
x_limits <- range(all_coords[,1])
y_limits <- range(all_coords[,2])

# Redo and save plots with same axis limits
for (method in names(nmds_plots)) {
  p <- nmds_plots[[method]] + coord_cartesian(xlim = x_limits, ylim = y_limits)
  
  n_groups <- length(unique(sample_data(ps_clean)[[groups_info]]))
  n_points <- nrow(scores(ordinate(ps_clean, method = "NMDS", distance = nmds_methods[[method]]$dist)))
  
  width_plot <- max(8, n_groups * 0.8)         
  height_plot <- max(8, ceiling(n_points / 10))
  
  ggsave(file.path(nmds_folder, paste0("nmds_", method, ".png")), plot = p,
         width = width_plot, height = height_plot, dpi = 300)
  ggsave(file.path(nmds_folder, paste0("nmds_", method, ".pdf")), plot = p,
         width = width_plot, height = height_plot)
}

#Export combined plot
n_methods <- length(nmds_plots)
nrow_plot <- ceiling(n_methods / 2)
n_groups <- max(sapply(nmds_plots, function(p) length(unique(p$data[[groups_info]]))))
combined_width <- max(16, 2 * n_groups * 0.5)
combined_height <- max(nrow_plot * 6, nrow_plot * 4)

nmds_all_plot <- ggarrange(plotlist = nmds_plots, ncol = 2, nrow = 2, common.legend = TRUE, legend = "bottom")
ggsave(file.path(nmds_folder, "nmds_all_methods.png"), plot = nmds_all_plot, width = combined_width, height = combined_height, dpi = 300)
ggsave(file.path(nmds_folder, "nmds_all_methods.pdf"), plot = nmds_all_plot, width = combined_width, height = combined_height)

# -------------------------------
# PERMANOVA && PAIRWISE PERMANOVA
# -------------------------------
group <- meta_ps[[cond_test]] 

distances <- list(
  bray = phyloseq::distance(ps_clean, method = "bray"),
  jaccard = phyloseq::distance(ps_clean, method = "jaccard"))

if (use_unifrac) {
  distances$unifrac          <- phyloseq::distance(ps_clean, method = "unifrac")
  distances$unifrac_weighted <- phyloseq::distance(ps_clean, method = "unifrac", weighted = TRUE)
}

for (method in names(distances)) {
  d <- distances[[method]]
  
  # PERMANOVA
  tryCatch({
    set.seed(100)
    permanova <- adonis2(d ~ group)
    capture.output(permanova, file = file.path(permanova_folder, paste0("permanova_", method, ".txt")))
  }, error = function(e) {
    message("Error in PERMANOVA for method ", method, ": ", e$message)
  })
  
  # Pairwise PERMANOVA
  tryCatch({
    pairwise <- pairwise.adonis(d, factors = group)
    capture.output(pairwise, file = file.path(permanova_folder, paste0("permanova_pairwise", method, ".txt")))
  }, error = function(e) {
    message("Error in Pairwise PERMANOVA for method ", method, ": ", e$message)
  })
}

# -------------------------------
# BETA DISPERSION
# -------------------------------
all_betadisp_plots <- list()

for (method in names(distances)) {
  d <- distances[[method]]
  n_groups <- length(unique(group))
  width_plot <- max(8, n_groups * 0.5)
  height_plot <- max(6, n_groups * 0.5)
  
  # Beta Dispersion
  tryCatch({
    betadisp_result <- betadisper(d, group)
    
    df <- data.frame(
      Distance = betadisp_result$distances,
      Group = betadisp_result$group
    )
    
    # Adjust size of the plot based on number of groups
    label_cex <- ifelse(n_groups <= 5, 12,
                        ifelse(n_groups <= 10, 10,
                               ifelse(n_groups <= 20, 8, 6)))
    p <- ggplot(df, aes(x = Group, y = Distance, fill = Group)) +
      geom_boxplot() +
      scale_fill_manual(values = group_cols) +
      labs(title = paste("Beta dispersion -", nice_names[method]), x = "", y = "Distance") +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = label_cex),
            legend.position = "none")
    
    # Export plots
    ggsave(file.path(beta_disp_folder, paste0("beta_dispersion_boxplot_", method, ".png")),
           plot = p, width = width_plot, height = height_plot, dpi = 300)
    ggsave(file.path(beta_disp_folder, paste0("beta_dispersion_boxplot_", method, ".pdf")),
           plot = p, width = width_plot, height = height_plot)
    
    #Combined plot
    dist_df <- data.frame(
      DistanceToCentroid = betadisp_result$distances,
      Group = group,
      Method = method
    )
    
    p <- ggboxplot(dist_df, x = "Group", y = "DistanceToCentroid",
                   fill = "Group", palette = group_cols,
                   legend = "none") +
      labs(title = nice_names[method], x = "", y = "Distance to centroid") +
      theme_bw() +
      theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
    
    all_betadisp_plots[[method]] <- p
    
    # ANOVA for Beta Dispersion
    #betadisp_anova <- aov(betadisp_result)
    #capture.output(summary(betadisp_anova), file = file.path(beta_disp_folder, paste0("beta_dispersion_anova_", method, ".txt")))
    betadisp_anova <- anova(betadisp_result)
    capture.output(betadisp_anova, file = file.path(beta_disp_folder, paste0("beta_dispersion_anova_", method, ".txt")))
    
    
  }, error = function(e) {
    message("Error in Beta Dispersion ANOVA for method ", method, ": ", e$message)
  })
}

if (length(all_betadisp_plots) > 0) {
  combined_plot <- ggarrange(plotlist = all_betadisp_plots, ncol = 2, nrow = ceiling(length(all_betadisp_plots)/2))
  
  ggsave(file.path(beta_disp_folder, "beta_dispersion_all_methods.png"),
         plot = combined_plot, width = 16, height = 10, dpi = 300)
  
  ggsave(file.path(beta_disp_folder, "beta_dispersion_all_methods.pdf"),
         plot = combined_plot, width = 16, height = 10)
}
