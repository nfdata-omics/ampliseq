#!/usr/bin/env Rscript

# -------------------------------
# Taxonomic Composition Analysis
# Written by Karla Ruiz and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------

######
#BiocManager::install("microbiome")
#BiocManager::install("viridis")
#devtools::install_github('erocoar/gghalves')
#devtools::install_github("microsud/microbiomeutilities")
#devtools::install_github("thomasp85/patchwork")

# ----- Load libraries -----
suppressMessages(library(phyloseq))
suppressMessages(library(microbiomeutilities))
suppressMessages(library(microbiome))
suppressMessages(library(tidyverse))
suppressMessages(library(viridis))
suppressPackageStartupMessages(library(MicrobiotaProcess))
suppressMessages(library(optparse))
suppressMessages(library(ape))
suppressMessages(library(RColorBrewer))

#----- Input files -----
# Parse the command-line arguments
parser <- OptionParser(usage = "%prog [options] asv asv_tax metadata condition_column tree",
                       prog = "micro_utilities",
                       option_list = list(
                         make_option("--multiregion", action = "store_true", default = FALSE,
                                     help = "SIDLE input: reconstructed_feature-table.tsv and reconstructed_taxonomy.tsv")),
                       description = "-----------------------------------------------------------
  Description: This script performs taxonomic composition.
  Required input:
     1. ASV/OTUs table
     2. ASV_tax_species.silva_138 file
     3. Metadata file: input file with sample metadata, including a column for the condition to be tested.
     4. Condition column: the name of the column in the metadata file that contains the condition to be tested.
     5. QIIME2 tree
                        -----------------------------------------------------------")

arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)
multiregion <- arguments$options$multiregion

# Check if required arguments are provided
if (length(arguments$args) < 5) {
  stop("Error: ASV/OTUs table, ASV_tax_species.silva_138, QIIME2 tree, Metadata file and column name from the metadata file are required.")
}

# Use the arguments
otu_data<- arguments$args[1]
tax_data<- arguments$args[2]
meta_data<- arguments$args[3]
cond_test<- arguments$args[4]
tree_file <- arguments$args[5]

cat("Creating output directories...\n")
tax_comp_folder <- "./relative_abundance"
rel_abund_folder <- "./prevalence"
dir.create(tax_comp_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(rel_abund_folder, recursive = TRUE, showWarnings = FALSE)

#---- Importing data ----
#ps <- readRDS(phylo_obj)
#Import data
#OTU.table <- read.table(otu_data, sep="\t" , header = T, row.names=1)
#taxonomy <- read.table(tax_data,  sep="\t" , row.names=1, head = T)
metadata <- read.table(meta_data, header=T, sep= "\t", stringsAsFactors=F)
colnames(metadata)[1] <- "sample"

if (multiregion) {
  # biom TSV: line 1 is a comment, line 2 the header ("#OTU ID", samples)
  OTU.table <- read.table(otu_data, sep = "\t", header = TRUE, row.names = 1,
                          skip = 1, comment.char = "", check.names = FALSE)
  # SIDLE taxonomy: ID + one "D_0__...;D_1__..." string; split into ranks
  tax_raw <- read.delim(tax_data, check.names = FALSE)
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  taxonomy <- t(vapply(strsplit(tax_raw$Taxon, ";"), function(x) {
    x <- gsub("(^|\\|)(D_[0-9]+|[a-z])__", "\\1", trimws(x))
    x[x == ""] <- NA
    length(x) <- length(ranks)
    x
  }, character(length(ranks))))
  dimnames(taxonomy) <- list(tax_raw$ID, ranks)
} else {
  OTU.table <- read.table(otu_data, sep="\t" , header = T, row.names=1)
  taxonomy <- read.table(tax_data,  sep="\t" , row.names=1, head = T)
}

missing_meta <- setdiff(colnames(OTU.table), metadata$sample)
if (length(missing_meta)) stop("Samples without metadata: ", paste(missing_meta, collapse = ", "))

#----- Create phyloseq object -----
OTU <- otu_table(OTU.table, taxa_are_rows = TRUE)

# Keep features that have no row in the taxonomy, as Kingdom "Unassigned"
no_tax <- setdiff(rownames(OTU.table), rownames(taxonomy))
if (length(no_tax)) {
  add <- matrix(NA, length(no_tax), ncol(taxonomy), dimnames = list(no_tax, colnames(taxonomy)))
  add[, 1] <- "Unassigned"
  taxonomy <- rbind(as.matrix(taxonomy), add)
}
TAX <- phyloseq::tax_table(as.matrix(taxonomy))
physeq <- phyloseq(OTU, TAX)

#metadata arrange
sampledata2 <- sample_data(metadata)
row.names(sampledata2) <- sampledata2$sample

#Create a random phylogenetic tree
#set.seed(2021)
#random_tree <- ape::rtree(ntaxa(physeq), rooted=TRUE, tip.label=taxa_names(physeq))

#Load tree
tree_txt <- paste(readLines(tree_file, warn = FALSE), collapse = "")
m <- gregexpr("[^(),:;]{500,}", tree_txt, perl = TRUE)
long_labels <- regmatches(tree_txt, m)[[1]]
short_labels <- paste0("long_label_", seq_along(long_labels))
regmatches(tree_txt, m) <- list(short_labels)
tree <- ape::read.tree(text = tree_txt)
if (length(long_labels)) tree$tip.label[match(short_labels, tree$tip.label)] <- long_labels

# Keep only the tips that are in the table
missing_tree <- setdiff(taxa_names(physeq), tree$tip.label)
if (length(missing_tree)) stop(length(missing_tree), " features are not in the tree, e.g. ", missing_tree[1])
tree <- ape::keep.tip(tree, taxa_names(physeq))
ps <- phyloseq(OTU, TAX, sampledata2, tree)

#Create phyloseq object
#ps <- phyloseq(OTU, TAX, sampledata2, random_tree)

#Check all samples are present:
all(metadata$sample %in% row.names(ps@sam_data))

# Remove empty taxas
ps_clean <- subset_taxa(ps, !apply(is.na(phyloseq::tax_table(ps)) | phyloseq::tax_table(ps) == "", 1, all))

# remove empty samples
if (any(sample_sums(ps_clean) == 0)) {
  removed <- sample_names(ps_clean)[sample_sums(ps_clean) == 0]
  cat("Empty samples were removed:", removed, "\n")
  
  ps_clean <- prune_samples(sample_sums(ps_clean) > 0, ps_clean)
}
sum(sample_sums(ps_clean) == 0)
ps <- ps_clean

# Names that are not a taxon: dropped before aggregating at each rank
exclude_names <- c("", "uncharacterized", "unknown", "Unknow", "Unknown", "Other", "Other ", "Unknown ")
placeholder   <- "^(uncultured|unidentified|metagenome|ambiguous_taxa)"  # SILVA; adjust for other databases
keep_name <- function(x) !is.na(x) & !x %in% exclude_names &
  !(multiregion & grepl(placeholder, x, ignore.case = TRUE))

#define variables
tax_levels <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
# Drop ranks with no usable name at all (SILVA 128 in SIDLE has no Species)
tax_levels <- tax_levels[sapply(tax_levels, function(l) any(keep_name(phyloseq::tax_table(ps)[, l])))]

groups_info <- cond_test
groups_names <- unique(ps@sam_data[[cond_test]])
ps@sam_data$Group<- ps@sam_data[[cond_test]]
group_cols <- viridis(length(groups_names))
#group_cols <- colorRampPalette(brewer.pal(8, "Set3"))(length(groups_names))

saveRDS(ps, "phyloseq.RDS")

#taxo_folder <- ("./nfdata/taxonomic_composition")
#dir.create(taxo_folder, recursive = TRUE, showWarnings = FALSE)

#-----reads distribution plot ----- 
tax_comp_folder <- "./relative_abundance"
#dir.create(tax_comp_folder, recursive = TRUE, showWarnings = FALSE)

reads_dist_plot <- plot_read_distribution(ps, groups = groups_info, plot.type = "density") + 
  theme_biome_utils() + ggtitle("Reads distribution")

ggsave("reads_distrib_plot.png", plot = reads_dist_plot, width = 10, height = 8, dpi = 300)
ggsave("reads_distrib_plot.pdf", plot = reads_dist_plot, width = 10, height = 8)

#----- Taxonomy plots-----
ps_rel_list <- list()
for (tax in tax_levels) {
  
  tax_folder <- file.path(tax_comp_folder, tax)
  dir.create(tax_folder, recursive = TRUE, showWarnings = FALSE)
  
  #ps_cleaned <- subset_taxa(ps, !is.na(phyloseq::tax_table(ps)[, tax]) & !phyloseq::tax_table(ps)[, tax] %in% c("", "uncharacterized", "unknown", "Unknow", "Unknown", "Other", "Other "))
  ps_cleaned <- subset_taxa(ps, keep_name(phyloseq::tax_table(ps)[, tax]))
  
  # Filter data present >1% of samples with more than 1 read
  ps_filtered <- filter_taxa(ps_cleaned, function(x) sum(x > 1) > (0.01 * length(x)), TRUE)
  ps_tax <- microbiome::aggregate_taxa(ps_filtered, tax)
  
  #relative abundance
  ps_rel <- microbiome::transform(ps_tax, "compositional")
  ps_rel_list[[tax]] <- ps_rel
  write.csv(otu_table(ps_rel), file.path(tax_folder, paste0("Relative_abundance_", tolower(tax), ".csv")))
  
  # Top 15
  top_taxa <- names(sort(taxa_sums(ps_rel), decreasing = TRUE)[1:15])
  ps_top <- prune_taxa(top_taxa, ps_rel)
  ps_top_melted <- psmelt(ps_top)
  #cols<- hue_pal()(length(unique(ps_top_melted[[tax]])))
  cols<- colorRampPalette(brewer.pal(8, "Set3"))(length(unique(ps_top_melted[[tax]])))
  
  # Plot
  n_samples <- length(unique(ps_top_melted$sample))
  n_groups <- length(unique(ps_top_melted$Group))
  
  # Adjust plot size based on number of samples and groups
  width_plot  <- max(8, min(20, n_samples * 0.5))
  height_plot <- max(6, min(12, length(unique(ps_top_melted$Group)) * 2))
  
  strip_text_size <- max(10, min(18, 16 - n_groups * 0.5))
  
  barplot <- ggplot(ps_top_melted, aes(x = sample, y = Abundance, fill = get(tax))) +
    geom_bar(stat = "identity", position = "fill") +
    scale_fill_manual(values = cols) +
    facet_grid(~Group, scales = "free_x") +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      strip.text = element_text(size = strip_text_size, face = "bold"),
      legend.position = "right",
      legend.text = element_text(face = "italic"),
      legend.title = element_text(size = 18)) + ggtitle(paste("Relative Abundance -", tax)) +
    guides(fill = guide_legend(title = tax))
  
  ggsave(file.path(tax_folder, paste0("tax_", tolower(tax), ".png")), plot = barplot, width = width_plot, height = height_plot, dpi = 300)
  ggsave(file.path(tax_folder, paste0("tax_", tolower(tax), ".pdf")), plot = barplot, width = width_plot, height = height_plot)
  
  # Export different compositions
  if (tax != "Phylum") {
    for (topn in c(50, 100, 300)) {
      ps_topN <- aggregate_top_taxa2(ps_rel, tax, top = topn)
      ps_topN_rel <- microbiome::transform(ps_topN, "compositional")
      
      write.csv(otu_table(ps_topN_rel), file.path(tax_folder, paste0(tax, "_top", topn, ".csv")))
    }
  }
}

# Top taxes boxplots
for (tax in tax_levels) {
  tax_folder <- file.path(tax_comp_folder, tax)
  
  if (tax != "Species") {
    taxa_plot <- plot_taxa_boxplot(ps_rel_list[[tax]], taxonomic.level = tax, top.otu = 10, group = groups_info, add.violin = FALSE,
                                   title = paste0("Top ", tax), 
                                   keep.other = FALSE,
                                   group.order = groups_names,
                                   group.colors = group_cols,
                                   dot.size = 1) + theme_bw() +
      theme(strip.text = element_text(face = "italic"),
            legend.position = "none",
            axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
    
    ggsave(file.path(tax_folder, paste0("tax_", tolower(tax), "_boxplot.png")), plot = taxa_plot, width = 20, height = 10, dpi = 300)
    ggsave(file.path(tax_folder, paste0("tax_", tolower(tax), "_boxplot.pdf")), plot = taxa_plot, width = 20, height = 10)
    
  }
}

#----- Relative abundance prevalence -----
#Parameters per tax
detection_levels <- c(Phylum = 0.005, Class = 0.015, Order = 0.015, Family = 0.015, Genus = 0.015, Species = 0.010)
prevalence_levels <- c(Phylum = 0.1, Class = 0.1, Order = 0.25, Family = 0.4, Genus = 0.2, Species = 0.2)

rel_abund_folder <- "./prevalence"
#dir.create(rel_abund_folder, recursive = TRUE, showWarnings = FALSE)

for (tax in tax_levels) {
  tax_folder <- file.path(rel_abund_folder, tax)
  dir.create(tax_folder, recursive = TRUE, showWarnings = FALSE)
  
  # Transform data
  #ps_tax <- subset_taxa(ps, !is.na(phyloseq::tax_table(ps)[, tax]) & !phyloseq::tax_table(ps)[, tax] %in% c("", "uncharacterized", "Unknown", "Other", "Unknown ", "Other "))
  ps_tax <- subset_taxa(ps,keep_name(phyloseq::tax_table(ps)[, tax]))
  ps_agg <- microbiome::aggregate_taxa(ps_tax, level = tax)
  ps_rel <- microbiome::transform(ps_agg, "compositional")
  ps_rare <- aggregate_rare(ps_rel, level = tax,detection = detection_levels[[tax]],prevalence = prevalence_levels[[tax]])
  
  cols<- colorRampPalette(brewer.pal(8, "Set3"))(length(ps_rare@tax_table[, 2]))
  
  p <- plot_composition(ps_rare, average_by = "Group") +
    guides(fill = guide_legend(ncol = 1)) +
    scale_fill_manual(values = cols) +
    labs(x = "Group", y = "Relative abundance",
         title = "Relative abundance",
         subtitle = paste("Average", tax, round(prevalence_levels[[tax]] * 100), "% prevalence")) +
    theme_bw() +
    guides(fill = guide_legend(title = tax)) +
    theme(legend.text = element_text(face = "italic"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  
  ggsave(file.path(tax_folder, paste0(tax, "_prevalence.png")), plot = p, width = 12, height = 12, dpi = 300)
  ggsave(file.path(tax_folder, paste0(tax, "_prevalence.pdf")), plot = p, width = 12, height = 12)
}

