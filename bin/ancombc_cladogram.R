#!/usr/bin/env Rscript

# -------------------------------
# Ancombc cladogram
# Written by Camilla Callierotti and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------


# ----- Load libraries -----
suppressMessages(library(data.tree))
suppressMessages(library(ggtree))
suppressMessages(library(ggplot2))
suppressMessages(library(ape))
suppressMessages(library(tidyverse))
suppressMessages(library(stringr))
suppressMessages(library(readr))
suppressMessages(library(purrr))
suppressMessages(library(data.table))
suppressMessages(library(optparse))

#----- Input files -----
option_list <- list(
  make_option(c("--lfc"), action="store", type = "double", default = 1, help = "Log Fold Change cutoff (default: 1)"),
  make_option(c("--qval"), action="store", type = "double", default = 0.05, help = "Adjusted q-value cutoff (default: 0.05)")
)

# Parse the command-line arguments
parser <- OptionParser(usage = "%prog [options] ancombc_formula_diff_dir contrast",
                       prog = "Ancombc Cladogram", option_list = option_list,
                       description = "-----------------------------------------------------------
  Description: This script performs diversity cladograms using ANCOMBC-formula output.
  Required input:
     1. Path to ancombc_formula_diff_dir : a folder containing the output of ancombc_formula, 
        which should contain subfolders for each taxonomic level (e.g. level-2, level-3, etc.) 
        with files named lfc_slice.csv and q_val_slice.csv.
     2. contrast: is a string of format test:reference, with words separated by colon (:), where:
           - 'test' is the name of the factor level to be tested (e.g. treat). 
           - 'reference' is the name of the factor level to be used as reference (e.g. ctrl).
                        -----------------------------------------------------------")

arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)
opt <- arguments$options

# Check if required arguments are provided
if (length(arguments$args) < 2) {
  stop("Error: ancombc_formula differentials folder and contrast are required.")
}

# Use the arguments
parent_dir <- arguments$args[1]
contrast <- arguments$args[2]
#contrast <- "test:reference"
print(paste("Contrast is:", contrast))

# Optional arguments
LFC.cutoff <- opt$lfc
print(paste("LFC cutoff is:", LFC.cutoff))

qval.cutoff <- opt$qval
print(paste("Adjusted q-value cutoff is:", qval.cutoff))

contrast <- gsub("-", ".", contrast)
parts <- str_split(contrast, ":", simplify = TRUE)
formatted <- str_c(str_to_title(parts[1]), "vs", str_to_title(parts[2]), sep = " ")

#---- Importing data ----
# Create output directory for the condition
output_dir <- "./cladograms"
cond_outdir <- file.path(output_dir, parts[1])
sig_outdir <- file.path(cond_outdir, paste0("significant"))
full_outdir <- file.path(cond_outdir, paste0("full"))

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cond_outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(sig_outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(full_outdir, recursive = TRUE, showWarnings = FALSE)

taxon_folders <- list.dirs(parent_dir, recursive = FALSE)
taxon_folders <- taxon_folders[taxon_folders != file.path(parent_dir, "Category-Condition-ASV")] # exclude ASV folder

# Extract tax level name
taxon_map <- c(
  "level-2" = "Phylum",
  "level-3" = "Class",
  "level-4" = "Order",
  "level-5" = "Family",
  "level-6" = "Genus",
  "ASV"     = "ASV"
)
tax_levels <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
level_range <- 2:6  # Levels from Phylum (2) to Genus (6)

#---- Parse taxonomy into tree ----
get_taxonomy <- function(folder_path) {
  data_file <- file.path(folder_path, "lfc_slice.csv")  
  df <- read.csv(data_file, row.names = 1, check.names = FALSE)
  df["id"] <- rownames(df)
  taxonomy <- df %>%
    select(id) %>%
    distinct() %>%
    filter(str_detect(id, ";")) %>%  # Keep only properly formatted taxonomies
    separate(id, into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus"), sep = ";", fill = "right") %>%
    mutate(across(everything(), ~ ifelse(.x == "", NA, .x))) %>%
    filter(if_any(everything(), ~ !is.na(.))) %>%  # Drop rows with all NAs
    select(where(~ any(!is.na(.)))) %>%            # Drop columns with all NAs
    mutate(across(everything(),
                  ~ ifelse(is.na(.x), NA, paste0(.x, "__", tolower(substr(cur_column(), 1, 1)))))) %>%
    mutate(pathString = apply(., 1, function(x) paste(na.omit(x), collapse = "/")))
  return(taxonomy)
}

taxonomies <- lapply(taxon_folders, get_taxonomy)
names(taxonomies) <- taxon_folders

get_tree <- function(tax) {
  nodes <- as.Node(tax)
  tree <- as.phylo(nodes)
  return(tree)
}

phylo_trees <- lapply(taxonomies, get_tree)
names(phylo_trees) <- taxon_folders

make_tip_attributes <- function(folder_path) {
  taxon_level <- basename(folder_path)
  matched_key <- stringr::str_extract(taxon_level, "level-[2-6]|ASV")
  taxon_level_clean <- taxon_map[[matched_key]]
  message("Processing tax level: ", taxon_level_clean)
  
  lfc <- read.csv(file.path(folder_path, "lfc_slice.csv"), row.names = 1)
  qval <- read.csv(file.path(folder_path, "q_val_slice.csv"), row.names = 1)
  print(lfc)
  print(lfc)

  lfc_clean <- lfc %>% select(-matches("Intercept")) # remove intercept 
  qval_clean <- qval %>% select(-matches("Intercept")) # remove intercept 

  lfc_cond <- lfc_clean[, grepl(parts[1], names(lfc_clean), ignore.case=TRUE), drop=FALSE]
  qval_cond <- qval_clean[, grepl(parts[1], names(qval_clean), ignore.case=TRUE), drop=FALSE]
  print('names lfc_cond and qval_cond:')
  print(names(lfc_cond))
  print(names(qval_cond))

  df <- merge(lfc_cond, qval_cond, by = 0, suffixes = c("_lfc", "_qval"))
  colnames(df) <- c("id", "lfc", "qval")
  
  df_sep <- df %>%
    separate(id, into = tax_levels, sep = ";", fill = "right", remove = FALSE) %>%
    filter(if_any(all_of(tax_levels), ~ !is.na(.) & . != ""))
  
  tax_col_idx <- which(tax_levels == taxon_level_clean)
  
  df <- df_sep %>%
    mutate(
      tax_level = .data[[tax_levels[tax_col_idx]]],
      label = paste(tax_level, tolower(substr(taxon_level_clean, 1, 1)), sep = "__"),
      point_size = abs(lfc),
      lfc_color = case_when(
        lfc > LFC.cutoff ~ "Up",
        lfc < -LFC.cutoff ~ "Down",
        TRUE ~ "Neutral"
      ),
      lfc_color = factor(lfc_color, levels = c("Up", "Down", "Neutral")),
      sig_shape = ifelse(qval < 0.05, 17, 16)  # filled triangle if significant, else circle
    ) %>%
    filter(!is.na(label)) %>%
    select(label, tax_level, point_size, lfc_color, sig_shape, lfc, qval)
}

phylo_tree_tiplabels <- lapply(taxon_folders, make_tip_attributes)
names(phylo_tree_tiplabels) <- taxon_folders

#----- Plot cladograms -----
plot_cladograms <- function(tree, tips, level) {
  
  #dir.create(parts[1], recursive = TRUE, showWarnings = FALSE)
  
  message("Processing full tree level ", level)
  
  p_full <- ggtree(tree, layout = "circular", branch.length = "none")
  dtree <- as.data.table(p_full$data)
  merged <- merge(dtree, tips, by = "label", all.x = TRUE)
  merged[, label_clean := gsub("__.*", "", label)]
  p_full$data <- as_tibble(merged)
  
  p_full <- p_full +
    geom_point(aes(color = lfc_color, size = point_size, shape = factor(sig_shape)), na.rm = TRUE) +
    geom_tiplab(aes(label = label_clean), size = 2.8, hjust = -0.15) +
    geom_label2(
      data = subset(p_full$data, isTip == FALSE),
      aes(label = label_clean), 
      hjust = 0,
      size = 1.5,
      color = "darkgreen"
    ) +
    scale_size_continuous(
      range = c(2, 6),
      name = "Effect Size (LFC)"
    ) +  
    scale_color_manual(
      values = c("Up" = "red", "Down" = "blue", "Neutral" = "grey"),
      name = "Effect Size (LFC) Direction",
      na.translate = FALSE 
    ) +
    scale_shape_manual(
      values = c("16" = 16, "17" = 17),
      labels = c("Not significant", paste0("Significant (q < ", qval.cutoff,")")),
      name = "Significance",
      na.translate = FALSE 
    ) +
    labs(title = paste0("Enriched ", tax_levels[level]," in ", str_to_title(parts[1]))) +
    theme(legend.position = "right")
  
  ggsave(file.path(full_outdir,paste0("cladogram_full_", tax_levels[level], ".png")), plot = p_full, width = 20, height = 10, dpi = 300)
  ggsave(file.path(full_outdir,paste0("cladogram_full_", tax_levels[level], ".pdf")), plot = p_full, width = 20, height = 10)
  
  return(p_full)
}

cladogram_plots <- Map(plot_cladograms,
                       tree=phylo_trees,
                       tips=phylo_tree_tiplabels,
                       level = seq_along(phylo_trees)
)

#clean
#rm(dtree, df_tmp_dt, merged, p_plot)
#gc()

plot_cladograms_sig <- function(tax, tips, level) {
  # Significant organisms to be plotted refers to:
  # - Identify all significant organisms at the genus level, i.e. tips 
  # - For organisms significant only at higher taxonomic levels, identify all tips that belong to that phylum/class/order/family and include those in the pruned tree
  
  message("Processing significant tree level ", level)
  base_plot <- cladogram_plots[[level]]
  base_plot_sig <- base_plot$data %>%
    filter(sig_shape == unique(na.omit(base_plot$data$sig_shape)))  
  base_plot_sig_tax <- tax %>%
    filter(if_any(everything(), ~ . %in% base_plot_sig$label))
  base_plot_sig_tax_tree <- as.Node(base_plot_sig_tax)
  tree <- as.phylo(base_plot_sig_tax_tree)

  if (tree["Nnode"]$Nnode < 2) {
    message("Tree has fewer than 2 tips; skipping ggtree plot.")
    p_sig <- NULL
  } else {
    p_sig <- ggtree(tree, layout = "circular", branch.length = "none")
    dtree <- as.data.table(p_sig$data)
    merged <- merge(dtree, tips, by = "label", all.x = TRUE)
    merged[, label_clean := gsub("__.*", "", label)]
    p_sig$data <- as_tibble(merged)
    
    p_sig <- p_sig +
      geom_point(aes(color = lfc_color, size = point_size, shape = factor(sig_shape)), na.rm = TRUE) +
      geom_tiplab(aes(label = label_clean), size = 2.8, hjust = -0.15) +
      geom_label2(
        data = subset(p_sig$data, isTip == FALSE),
        aes(label = label_clean), 
        hjust = 0,
        size = 1.5,
        color = "darkgreen"
      ) +
      scale_size_continuous(
        range = c(2, 6),
        name = "Effect Size (LFC)"
      ) +  
      scale_color_manual(
        values = c("Up" = "red", "Down" = "blue", "Neutral" = "grey"),
        name = "Effect Size (LFC) Direction",
        na.translate = FALSE 
      ) +
      scale_shape_manual(
        values = c("16" = 16, "17" = 17),
        labels = c("Not significant", paste0("Significant (q < ", qval.cutoff,")")),
        name = "Significance",
        na.translate = FALSE 
      ) +
      labs(title = paste0("Significantly Enriched ", tax_levels[level]," in ", str_to_title(parts[1]))) +
      theme(legend.position = "right")
    
    ggsave(file.path(sig_outdir,paste0("cladogram_sig_", tax_levels[level], ".png")), plot = p_sig, width = 20, height = 10, dpi = 300)
    ggsave(file.path(sig_outdir,paste0("cladogram_sig_", tax_levels[level], ".pdf")), plot = p_sig, width = 20, height = 10)
    
  }
  
  return(p_sig)
}

cladogram_sig_plots <- Map(plot_cladograms_sig,
                           tax=taxonomies,
                           tips=phylo_tree_tiplabels,
                           level = seq_along(phylo_tree_tiplabels)
)
