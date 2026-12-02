#!/usr/bin/env Rscript

# -------------------------------
# Phylogenetic trees with ASV taxonomy and abundance
# Written by Camilla Callierotti and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------

# ----- Load libraries -----
options(warn=-1) # Suppress warnings
suppressMessages(library(readr))
suppressMessages(library(tidyverse))
suppressMessages(library(plotly))
suppressMessages(library(data.table))
suppressMessages(library(ggtree))
suppressMessages(library(ape))
suppressMessages(library(optparse))
suppressMessages(library(htmlwidgets))
suppressMessages(library(Hmisc))
suppressMessages(library(RColorBrewer))

#----- Input files -----
parser <- OptionParser(usage = "%prog [options] asv_tax feature_table tree metadata condition contrast",
                       option_list = list(
                         make_option("--multiregion", action = "store_true", default = FALSE,
                                     help = "SIDLE input: reconstructed_taxonomy.tsv, reconstructed_feature-table.tsv and reconstructed_tree.nwk")),
                       description = "-----------------------------------------------------------
  Description: This script performs phylogenetic trees.
  Required input:
    1. asv_tax: Path to ASV-level taxonomy file from DADA2 (dada2/ASV_tax.{database_name}.tsv)
    2. Feature_table: Path to ASV-level feature abundance table from QIIME2 (qiime2/abundance_tables/feature-table.tsv)
    3. tree: Path to Newick tree file from QIIME2 (qiime2/phylogenetic_tree/tree.nwk)
    4. metadata: Path to metadata file with sample metadata
    5. condition: The name of the column in the metadata file that contains the condition to be tested
    6. contrast: String of format test:reference (e.g. 'treat:ctrl')
        where:
           - 'test' is the name of the factor level to be tested (e.g. treat). 
           - 'reference' is the name of the factor level to be used as reference (e.g. ctrl).
                        -----------------------------------------------------------")
arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)
multiregion <- arguments$options$multiregion

# Check if required arguments are provided
if (length(arguments$args) < 6) {
  stop("Error: taxonomy, abundance, tree, metadata, condition and contrasts are required.")
}

# Use the arguments
asv_tax_file <- arguments$args[1]
feature_file <- arguments$args[2]
tree_file <- arguments$args[3]
metadata_file <- arguments$args[4]
cond_test <- arguments$args[5]
contrast <- arguments$args[6]

print(paste("Contrast is:", contrast))

print(paste("Feature file is:", feature_file))

print(paste("ASV_tax is:", asv_tax_file))

#Contrast formatting
contrast<- tolower(contrast)
conditions <-unlist(strsplit(contrast, "[:/]"))

parts <- strsplit(contrast, ":")[[1]]
tests <- unlist(strsplit(parts[1], "/"))
controls <- unlist(strsplit(parts[2], "/"))
x <- sapply(1:length(tests), function(i) {
  if (i <= length(controls)) {
    paste0(tests[i], "-", controls[i])  
  } else {
    paste0(tests[i], "-")  
  }
})

#----- Prepare data -----
tax_levels <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
metadata <- fread(metadata_file)
colnames(metadata)[1] <- "sample"

#Search the contrast in the metadata file
col_name <- c()
for (condition in conditions) {
  found <- sapply(metadata, function(col) any(grepl(condition, tolower(col))))
  if (any(found)) {
    col_name <- names(metadata)[which(found)]
  }
}

feature <- fread(feature_file)
colnames(feature)[1] <- "ASV" # rename first column to match ASV IDs

### ---- tree ----
#tree <- read.tree(tree_file)
# ape::read.tree crashes on tip labels over ~1000 characters (e.g. SIDLE "|"-joined IDs):
# read labels of 500+ characters under a short name, then put the original back
tree_txt <- paste(readLines(tree_file, warn = FALSE), collapse = "")
m <- gregexpr("[^(),:;]{500,}", tree_txt, perl = TRUE)
long_labels <- regmatches(tree_txt, m)[[1]]
short_labels <- paste0("long_label_", seq_along(long_labels))
regmatches(tree_txt, m) <- list(short_labels)
tree <- read.tree(text = tree_txt)
if (length(long_labels)) tree$tip.label[match(short_labels, tree$tip.label)] <- long_labels

### ---- Taxonomy ----
#asv_species <- fread(asv_tax_file)

if (multiregion) {
  # SIDLE taxonomy: ID + one "D_0__...;D_1__..." string; split into ranks
  tax_raw <- fread(asv_tax_file)
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  tax_mat <- t(vapply(strsplit(tax_raw$Taxon, ";"), function(x) {
    x <- gsub("(^|\\|)(D_[0-9]+|[a-z])__", "\\1", trimws(x))
    x[x == ""] <- NA
    length(x) <- length(ranks)
    x
  }, character(length(ranks))))
  colnames(tax_mat) <- ranks
  asv_species <- data.table(ASV_ID = tax_raw$ID, tax_mat)
} else {
  asv_species <- fread(asv_tax_file)
}

# Test subset
#feature <- feature[1:500, ]
labels_to_keep <- feature$ASV
tree <- keep.tip(tree, labels_to_keep)
asv_species <- asv_species[asv_species$ASV_ID %in% feature$ASV]

# Remove ASVs with low confidence
if (!multiregion) asv_species <- asv_species[asv_species$confidence>=0.70]

# Remove ASVs with no taxonomy
asv_species <- asv_species[asv_species$Genus != ""]

# Parse taxonomy
asv_species$taxonomy <- apply(asv_species[, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")], 1, function(row) paste(na.omit(row), collapse = ";")) # create taxonomy string
asv_species$taxonomy <- str_replace(asv_species$taxonomy, ";+$","") # remove trailing semicolons from empty tax levels
if (!multiregion) asv_species <- asv_species[,-c("sequence", "confidence")] # keep only columns of interest

# Filter tree according to ASVs remaining
asvs_to_keep <- asv_species$ASV_ID
tree <- keep.tip(tree, asvs_to_keep)

# Create output folder
#phylo_tree_folder <- "./phylo_trees/"
#dir.create(phylo_tree_folder, recursive = TRUE, showWarnings = FALSE)

#----- Trees -----

tree_asv <- tree
tree_tax <- tree
tree_tax$ASV_ID <- tree_tax$tip.label
tree_tax$tip.label <- asv_species$taxonomy[match(tree_tax$tip.label, asv_species$ASV_ID)] 

#----- Tree 1: Basic tree with taxonomies -----
p1 <- ggtree(tree_asv, layout = "fan")

metat <- p1$data %>%
  inner_join(asv_species, by = c('label' = 'ASV_ID'))

p2 <- p1 +
  geom_point(data = metat,
             aes(x = x, y = y, colour = Phylum)) +
  #geom_tiplab(aes(label = label), size = 4, align = TRUE, linesize = 0.5) +  # ASV IDs as tip labels
  ggtitle("Phylogenetic Tree of ASVs") +
  theme(plot.title = element_text(hjust=0.5, size = 18, face = "bold")) +
  geom_treescale(x = 1, y = 0, width = 0.05, offset = 0.6, fontsize = 4,
                 label = "Substitutions per site", offset.label = -0.8) +
  guides(colour = guide_legend(title = "Phylum"))

# Dinamically set plot size based on number of tips
n_tips <- length(tree_asv$tip.label)
width_plot  <- max(8, min(20, sqrt(n_tips) * 0.6))
height_plot <- width_plot

ggsave("tree_phylo.png", plot = p2, width = width_plot, height = height_plot, dpi = 300)
ggsave("tree_phylo.pdf", plot = p2, width = width_plot, height = height_plot)

#----- Tree 2: tree with condition heatmap -----

# Create heatmap dataframe (from feature table using ASVs for join)
colnames(feature)[1] <- "otu"
feature_long <- melt(feature, id.vars = "otu", variable.name = "sample", value.name = "abundance") # reshape to long format
merged_feature <- merge(feature_long, metadata[, c("sample", cond_test), with = FALSE], by = "sample", all.x = TRUE) # merge with treatment
setDT(merged_feature)
merged_feature_mean <- merged_feature[, .(mean_abund = mean(abundance)), by = c("otu", cond_test)] # compute mean abundance for otu and treatment (not sample)
heatmap <- dcast(merged_feature_mean, formula = as.formula(paste("otu ~", cond_test)), value.var = "mean_abund", fill = 0)
#heatmap[otu %in% tree$tip.label] # check that all OTUs in the heatmap are in the tree and vice versa
heatmap_matrix <- as.matrix(heatmap[, -1])
rownames(heatmap_matrix) <- heatmap$otu

# Log-transform 
log_heatmap <- log2(heatmap_matrix + 1)

# Plot
p3 <- ggtree(tree_asv)

n_cols_heatmap <- ncol(log_heatmap)

# dinamic font size for heatmap (min 2, max 4)
heatmap_font <- max(2, min(4, 8 / sqrt(n_cols_heatmap)))

# dinamic width of heatmap (min 0.25, max 0.6)
heatmap_width <- max(0.25, min(0.6, n_cols_heatmap * 0.03))

# Add heatmap to the tree
suppressWarnings({
  p_heatmap <- gheatmap(p3, log_heatmap,
                        offset = 0.1, 
                        width = heatmap_width,  
                        colnames_angle = 90, 
                        font.size = heatmap_font,
                        colnames_position = "top",
                        colnames_offset_y = 0.25) +
    scale_fill_gradient2(low = "#1a42b1", mid = "white", high = "#b70848", 
                         midpoint = (range(log_heatmap)[2]-range(log_heatmap)[1])/2, 
                         name = "Abundance") +
    ggtitle(paste("Phylogenetic Tree with Abundance in", Hmisc::capitalize(cond_test))) +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 9),
          legend.position = "right",
          legend.spacing.y = unit(0.1, 'cm'))
})

metat2 <- p_heatmap$data %>%
  dplyr::inner_join(asv_species, by = c('label' = 'ASV_ID'))

# Create unique shapes for phylums (max 25 shapes available)
unique_phylums <- unique(metat2$Phylum)
n_phylums <- length(unique_phylums)
shape_values <- if(n_phylums <= 25) 1:n_phylums else rep(1:25, length.out = n_phylums)
names(shape_values) <- unique_phylums

if(n_phylums <= 12) {
  color_values <- brewer.pal(max(3, n_phylums), "Set3")[1:n_phylums]
} else {
  color_values <- rainbow(n_phylums)
}
names(color_values) <- unique_phylums  

suppressWarnings({
  p_final <- p_heatmap +
    geom_point(data = metat2,
               aes(x = x, y = y, shape = Phylum, color = Phylum),
               size = 2.5, alpha = 0.9) + 
    scale_shape_manual(values = shape_values, name = "Phylum") +
    scale_color_manual(values = color_values, name = "Phylum") +
    guides(
      shape = guide_legend(title = "Phylum", order = 1, 
                           override.aes = list(size = 4, alpha = 1)),
      color = "none",  
      fill = guide_colorbar(title = "Abundance", order = 2)
    ) +
    geom_treescale(x = 0.25, y = 0.05, width = 0.05, offset = 0.6,
                   fontsize = 3, label = "Substitutions per site", offset.label = -0.8)
})

# Convert to interactive plot
interactive_plot <- ggplotly(p_final, tooltip = "label")

# Save tree
saveWidget(interactive_plot, "tree_abundance.html", selfcontained = TRUE)
ggsave("tree_abundance.png", plot = p_final, width = 20, height = 20, dpi = 300)
ggsave("tree_abundance.pdf", plot = p_final, width = 20, height = 20)
