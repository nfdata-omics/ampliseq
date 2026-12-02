#!/usr/bin/env Rscript

# -------------------------------
# Rarefaction Analysis 
# Written by Karla Ruiz and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------

#######BiocManager::install("microbiome")
#devtools::install_github("microsud/microbiomeutilities")

# ----- Load libraries -----
suppressMessages(library(phyloseq))
suppressMessages(library(microbiome))
suppressMessages(library(microbiomeutilities))
suppressMessages(library(tidyverse))
suppressMessages(library(viridis))
suppressMessages(library(optparse))
suppressMessages(library(RColorBrewer))

#----- Input files -----
# Parse the command-line arguments
parser <- OptionParser(usage = "%prog [options] phyloseq condition_column",
                      option_list = list(
                        make_option("--multiregion", action = "store_true", default = FALSE,
                                     help = "Data from ampliseq --multiregion (SIDLE): features are reference sequences, not ASVs")),
                       description = "-----------------------------------------------------------
  Description: This script performs rarefaction.
  Required input:
     1. physeq.RDS: Phyloseq object.
     2. Condition column: the name of the column in the metadata file that contains the condition to be tested.
                        -----------------------------------------------------------")

arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)
multiregion <- arguments$options$multiregion
feature_label <- if (multiregion) "Observed features" else "Observed ASVs"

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

tax_levels <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
groups_info <- cond_test
groups_names <- unique(ps@sam_data[[cond_test]])
ps@sam_data$Group<- ps@sam_data[[cond_test]]

group_levels <- levels(as.factor(sample_data(ps)[[groups_info]]))
group_cols <- setNames(viridis(length(group_levels), option = "D"), group_levels)
sample_data(ps)[[groups_info]] <- factor(sample_data(ps)[[groups_info]],
                                             levels = names(group_cols))

# ---- A N A L Y S E S -----
# Output folder
#rar_folder <- "./nfdata/rarefaction"
#dir.create(rar_folder, recursive = TRUE, showWarnings = FALSE)

# Rarefaction depth (10th percentile)
sample_depths <- sample_sums(ps)

if (length(sample_depths) == 0 || all(is.na(sample_depths))) {
  stop("No valid sample depths found.")
}

rarefaction_depth <- floor(quantile(sample_depths, 0.1, na.rm = TRUE))
cat("Rarefaction depth (10th percentile):", rarefaction_depth, "\n")

# Rarefaction
set.seed(2021)
ps_rar <- tryCatch({
  rarefy_even_depth(ps, sample.size = rarefaction_depth, rngseed = 2021, verbose = FALSE)
}, error = function(e) {
  stop("Rarefaction error: ", e$message)
})

# If sample loss > 20%
initial_n <- nsamples(ps)
final_n <- nsamples(ps_rar)
loss_pct <- 100 * (initial_n - final_n) / initial_n

cat("Samples before rarefaction:", initial_n, "\n")
cat("Samples after rarefaction:", final_n, "\n")

if (loss_pct > 20) {
  warning(sprintf("More than 20%% of samples were lost during rarefaction (%.1f%% loss)", loss_pct))
}

# Estimate alpha diversity (before & after)
alpha_pre <- estimate_richness(ps, measures = "Observed")
alpha_post <- estimate_richness(ps_rar, measures = "Observed")

# Match samples between pre- and post-rarefaction
common_samples <- intersect(rownames(alpha_pre), rownames(alpha_post))

if (length(common_samples) < 2) {
  stop("Not enough shared samples for comparison.")
}

alpha_pre_filtered <- alpha_pre[common_samples, , drop = FALSE]
alpha_post_filtered <- alpha_post[common_samples, , drop = FALSE]

alpha_comp <- data.frame(
  Sample = common_samples,
  Observed_Pre = alpha_pre_filtered$Observed,
  Observed_Post = alpha_post_filtered$Observed
)

write.csv(alpha_comp, "alpha_pre_post_rarefaction.csv", row.names = FALSE)

# Test type: paired or unpaired Wilcoxon
paired_test <- identical(sort(rownames(alpha_pre_filtered)), sort(rownames(alpha_post_filtered)))

wilcoxon_result <- if (paired_test) {
  cat("Performing paired Wilcoxon test...\n")
  wilcox.test(alpha_comp$Observed_Pre, alpha_comp$Observed_Post, paired = TRUE, exact = FALSE, correct = TRUE)
} else {
  cat("Samples not matched: using unpaired (Mann-Whitney) Wilcoxon test...\n")
  wilcox.test(alpha_comp$Observed_Pre, alpha_comp$Observed_Post, paired = FALSE, exact = FALSE, correct = TRUE)
}

p_value <- wilcoxon_result$p.value
cat("Wilcoxon p-value:", format(p_value, digits = 4), "\n")

# Rarefaction curve plot
depth_seq <- seq(1, rarefaction_depth, by = round(rarefaction_depth / 5))
rar_plot <- plot_alpha_rcurve(ps_rar,
                              index = "observed",
                              subsamples = depth_seq,
                              lower.conf = 0.025,
                              upper.conf = 0.975,
                              group = groups_info,
                              label.color = "red",
                              label.size = 3,
                              label.min = TRUE
                              ) +
  labs(y = feature_label, x = "Sequencing depth") 

ggsave("rarefaction.png", plot = rar_plot, width = 20, height = 8, dpi = 300)
ggsave("rarefaction.pdf", plot = rar_plot, width = 20, height = 8)

# Richness comparison boxplot
alpha_comp_long <- alpha_comp %>%
  pivot_longer(cols = c("Observed_Pre", "Observed_Post"),
               names_to = "Sites", values_to = "Richness") %>%
  mutate(Sites = recode(Sites,
                        "Observed_Pre" = "Pre-rarefaction",
                        "Observed_Post" = "Post-rarefaction"),
         Sites = factor(Sites, levels = c("Pre-rarefaction", "Post-rarefaction")))

boxplot_rar <- ggplot(alpha_comp_long, aes(x = Sites, y = Richness, fill = Sites)) +
  geom_boxplot(alpha = 0.8) +
  scale_fill_manual(values = c("#1f77b4", "#ff7f0e")) +
  theme_classic() +
  labs(title = paste("Richness Comparison\n(Wilcoxon p-value:", format(p_value, digits = 3), ")"),
       y = feature_label, x = "") +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))

ggsave("richness_comparison_boxplot.png", plot = boxplot_rar, width = 8, height = 6, dpi = 300)
ggsave("richness_comparison_boxplot.pdf", plot = boxplot_rar, width = 8, height = 6)

# Save rarefied object
saveRDS(ps_rar, "rarefied_physeq.RDS")

