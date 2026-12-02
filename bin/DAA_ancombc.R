#!/usr/bin/env Rscript

# -------------------------------
# Differential abundance analysis (DAA)
# Written by Karla Ruiz and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------

# ----- Load libraries -----
suppressMessages(library(tidyverse))
suppressMessages(library(openxlsx))
suppressMessages(library(EnhancedVolcano))
suppressMessages(library(viridis))
suppressMessages(library(gplots))
suppressMessages(library(optparse))

#----- Input files -----
option_list <- list(
make_option(c("--lfc"), action="store", type = "double", default = 1, help = "Log Fold Change cutoff (default: 0.5)"),
make_option(c("--qval"), action="store", type = "double", default = 0.05, help = "Adjusted p-value cutoff (default: 0.05)"))

# Parse the command-line arguments
parser <- OptionParser(usage = "%prog [options] ancombc_formula_differentials_dir rel_abundance_tables_dir metadata condition_column",
                       prog = "DAA", option_list = option_list,
                       description = "-----------------------------------------------------------
  Description: This script performs volcano plots and heatmaps using ANCOMBC output.
  Required input:
     1. Path to ancombc_formula differentials folder
     2. Path to rel_abundance_tables
     3. Metadata file: Path to metadata file, including a column for the condition to be tested.
     4. Condition column: Column name in the metadata file that contains the condition to be tested.
                        -----------------------------------------------------------")

arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)
opt <- arguments$options

# Check if required arguments are provided
if (length(arguments$args) < 4) {
  stop("Error: ancombc_formula differentials folder, rel_abundance_tables folder and Metadata are required.")
}

# Use the arguments
parent_dir<- arguments$args[1]
rel_abun_dir<- arguments$args[2]
metadata_file<- arguments$args[3]
cond_test<- arguments$args[4]

# Optional arguments
lfc_thresh <- opt$lfc
padj_thresh <- opt$qval

print(paste("LFC cutoff is:", lfc_thresh))
print(paste("Adjusted q-value cutoff is:", padj_thresh))

#---- Importing data ----
output_dir <- "./DAA"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

metadata<- read.csv(metadata_file, header=T, sep= "\t")
colnames(metadata)[1] <- "sample"
metadata[[cond_test]] <- gsub("-", ".", metadata[[cond_test]])
print(head(metadata))
print(paste("Condition column is:", cond_test))

taxon_folders <- list.dirs(parent_dir, recursive = FALSE)

# Extract tax level name
taxon_map <- c(
  "level-2" = "Phylum",
  "level-3" = "Class",
  "level-4" = "Order",
  "level-5" = "Family",
  "level-6" = "Genus",
  "ASV"     = "ASV"
)

#----- Analysis -----
all_results <- list()
for (taxon_folder in taxon_folders) {
  
  taxon_level <- basename(taxon_folder)
  taxon_level_numb <- tail(strsplit(taxon_level, "-")[[1]], 1)
  matched_key <- stringr::str_extract(taxon_level, "level-[2-6]|ASV")
  taxon_level_clean <- taxon_map[[matched_key]]
  print(taxon_level_clean)
  
  lfc <- read.csv(file.path(taxon_folder, "lfc_slice.csv"), row.names = 1)
  se  <- read.csv(file.path(taxon_folder, "se_slice.csv"),  row.names = 1)
  w   <- read.csv(file.path(taxon_folder, "w_slice.csv"),   row.names = 1)
  pval <- read.csv(file.path(taxon_folder, "p_val_slice.csv"), row.names = 1)
  qval <- read.csv(file.path(taxon_folder, "q_val_slice.csv"), row.names = 1)
  
  rel_abun <- read_delim(file.path(rel_abun_dir, paste0("rel-table-", taxon_level_numb, ".tsv")), 
                         delim = "\t", escape_double = FALSE, trim_ws = TRUE, skip = 1)
  rel_abun <- as.data.frame(rel_abun)
  rownames(rel_abun) <- rel_abun[[1]]
  rel_abun <- rel_abun[ , -1]
  rel_abun[] <- lapply(rel_abun, as.numeric)
  
  # remove intercept 
  qval_clean <- qval %>% select(-matches("Intercept"))
  contrast_names <- colnames(qval_clean)
  lfc_clean <- lfc %>% select(-matches("Intercept")) 
  contrast_names <- colnames(lfc_clean)
  
  all_results[[taxon_level_clean]] <- list()
  
  ## Heatmap
  lfc_clean$taxon <- rownames(lfc_clean)
  qval_clean$taxon <- rownames(qval_clean)
  
  qval_long <- qval_clean %>%
    pivot_longer(cols = -taxon, names_to = "contrast", values_to = "qval")
  
  print(head(qval_long))
  
  sig_taxa_global <- qval_long %>%
      filter(!is.na(qval) & qval < padj_thresh) %>%
      distinct(taxon)
  
  #Significant taxa
  lfc_sig <- lfc_clean %>% filter(taxon %in% sig_taxa_global$taxon)
  comparison_cols <- setdiff(colnames(lfc_sig), "taxon")
  
  df_fig_global <- lfc_sig %>%
    pivot_longer(cols = all_of(comparison_cols),
                 names_to = "group", values_to = "value") %>%
    mutate(value = round(value, 2),
           abs_value = abs(value),
           color = "black") %>%
    group_by(taxon) %>%
    summarise(total_change = sum(abs_value, na.rm = TRUE), .groups = "drop") %>%
    top_n(20, wt = total_change) %>%
    inner_join(lfc_sig, by = "taxon") %>%
    pivot_longer(cols = all_of(comparison_cols),
                 names_to = "group", values_to = "value") %>%
    mutate(value = round(value, 2),
           color = "black")
  
  df_fig_global$group <- factor(df_fig_global$group, levels = unique(df_fig_global$group))
  df_fig_global$taxon <- factor(df_fig_global$taxon, levels = rev(unique(df_fig_global$taxon)))
  
  lo <- floor(min(df_fig_global$value, na.rm = TRUE))
  up <- ceiling(max(df_fig_global$value, na.rm = TRUE))
  mid <- (lo + up) / 2
  
  if (!grepl("ASV", taxon_level, ignore.case = TRUE)) {
    df_fig_global$taxon <- sapply(strsplit(as.character(df_fig_global$taxon), ";"), function(x) {
      x <- trimws(x[x != "" & !is.na(x)])  # Remover elementos vacíos
      if (length(x) > 1) {
        paste(tail(x, 2), collapse = ";")
      } else if (length(x) == 1) {
        x
      } else {
        "Unknown"
      }
    })
  }
  
  # Adjust plot size based on number of groups and taxa
  n_groups <- length(unique(df_fig_global$group))
  n_taxa <- length(unique(df_fig_global$taxon))

# Set minimum and maximum dimensions
  width_plot <- max(6, n_groups * 0.7)
  height_plot <- max(6, n_taxa * 0.4)

# Adjust text size based on number of groups and taxa
  x_text_size <- ifelse(n_groups <= 5, 12,
                        ifelse(n_groups <= 10, 10,
                              ifelse(n_groups <= 20, 8, 6)))
  y_text_size <- ifelse(n_taxa <= 10, 12,
                        ifelse(n_taxa <= 20, 10,
                              ifelse(n_taxa <= 50, 8, 6)))
  
  text_size <- max(2, min(6, 20 / max(n_groups, n_taxa)))

  lfc_heatmap <- df_fig_global %>%
    ggplot(aes(x = group, y = taxon, fill = value)) + 
    geom_tile(color = "black") +
    scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                         na.value = "white", midpoint = mid, limit = c(lo, up),
                         name = NULL) +
    geom_text(aes(label = value), color = "black", , size = text_size) +
    labs(x = NULL, y = NULL, title = "Log fold changes for significant taxa") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1, size = x_text_size),
        axis.text.y = element_text(color = "black", size = y_text_size))
  
  taxon_outdir <- file.path(output_dir, taxon_level_clean)
  dir.create(taxon_outdir, recursive = TRUE, showWarnings = FALSE)
  
  ggsave(file.path(taxon_outdir, paste0("LFC_Heatmap", taxon_level_clean, ".png")), 
    lfc_heatmap, width = width_plot, height = height_plot, dpi = 300)
  ggsave(file.path(taxon_outdir, paste0("LFC_Heatmap", taxon_level_clean, ".pdf")), 
    lfc_heatmap, width = width_plot, height = height_plot)
  
  summary_lines <- character()
  
  for (contrast in contrast_names) {
    message(" - Contrast: ", contrast)
    
    combined_df <- data.frame(
      Taxa = lfc_clean$taxon,
      log2FoldChange = lfc_clean[[contrast]],
      lfcSE = se[[contrast]],
      W = w[[contrast]],
      pval = pval[[contrast]],
      padj = qval[[contrast]]
    )
    
    combined_df$regulation <- ifelse(
      combined_df$padj < padj_thresh & combined_df$log2FoldChange >= lfc_thresh, "up",
      ifelse(combined_df$padj < padj_thresh & combined_df$log2FoldChange <= -lfc_thresh, "down", "not significant")
    )
    
    all_results[[taxon_level_clean]][[contrast]] <- combined_df

    contrast_outdir <- file.path(taxon_outdir, contrast)
    dir.create(contrast_outdir, recursive = TRUE, showWarnings = FALSE)
    
    write.csv(combined_df, file.path(contrast_outdir, paste0("DAA_results_", contrast, ".csv")), row.names = FALSE)
    
    ## Volcano plot
    combined_df.vp<-combined_df
    
    if (!grepl("ASV", taxon_level, ignore.case = TRUE)) {
      combined_df.vp$Taxa <- sapply(strsplit(as.character(combined_df.vp$Taxa), ";"), function(x) {
        x <- trimws(x[x != "" & !is.na(x)])
        if (length(x) > 1) {
          paste(tail(x, 2), collapse = ";")
        } else if (length(x) == 1) {
          x
        } else {
          "Unknown"
        }
      })
    }
    n_points <- nrow(combined_df.vp)

    # Ajustar labSize y pointSize según cantidad de puntos
    lab_size <- max(2, min(6, 50 / n_points))
    point_size <- max(1, min(3, 10 / n_points))

    # Ajustar width y height de la figura
    fig_width <- max(8, min(12, n_points / 10))
    fig_height <- max(6, min(10, n_points / 15))
    p <- EnhancedVolcano(combined_df.vp,
                         lab = combined_df.vp$Taxa,
                         x = 'log2FoldChange',
                         y = 'padj',
                         title = paste0("DAA - ", taxon_level_clean, " - ", contrast),
                         pCutoff = padj_thresh,
                         FCcutoff = lfc_thresh,
                         pointSize = point_size,
                         labSize = lab_size,
                         colAlpha = 1,
                         legendPosition = 'right',
                         legendLabSize = 12,
                         legendIconSize = 4.0,
                         drawConnectors = TRUE,
                         widthConnectors = 0.5)
    
    ggsave(file.path(contrast_outdir, paste0("volcano_", contrast, ".png")), p, width = fig_width, height = fig_height, dpi = 300)
    ggsave(file.path(contrast_outdir, paste0("volcano_", contrast, ".pdf")), p, width = fig_width, height = fig_height)
    
    ## Summary
    summary_lines <- c(summary_lines,
        paste0("Differential abundance analysis summary for contrast: ", contrast, "\n"),
        paste0("Thresholds used: LFC.cutoff = ", lfc_thresh, " and padj.cutoff = ", padj_thresh, "\n\n"),
        paste0("Taxonomic level: ", taxon_level_clean, "\n"),
        paste0("Total taxa analyzed: ", nrow(combined_df), "\n"),
        paste0(" - Up-regulated: ", sum(combined_df$regulation == "up", na.rm = TRUE), "\n"),
        paste0(" - Down-regulated: ", sum(combined_df$regulation == "down", na.rm = TRUE), "\n"),
        paste0(" - Not significant: ", sum(combined_df$regulation == "not significant", na.rm = TRUE)), "\n")
     
    ## Abundance Heatmap
    sig_taxa <- combined_df %>% 
      filter(regulation != "not significant") %>% 
      arrange(desc(abs(log2FoldChange)))
    
    n_sig <- nrow(sig_taxa)
    sig_taxa <- sig_taxa %>% slice_head(n = min(20, n_sig))
    
    if (nrow(sig_taxa) > 2) {
      taxa_to_plot <- intersect(sig_taxa$Taxa, rownames(rel_abun))
      abund_plot <- rel_abun[taxa_to_plot, , drop = FALSE]
      
      sample_ids <- colnames(abund_plot)
      metadata_sub <- metadata %>% filter(sample %in% sample_ids)

      if (!cond_test %in% colnames(metadata_sub)) {
        warning(paste("Condition column", cond_test, "not found in metadata. Using first available column."))
        cond_test <- colnames(metadata_sub)[2]  # Use second column (first is sample)
      }

      ordered_metadata <- metadata_sub %>% arrange(cond_test)
      ordered_sample_ids <- ordered_metadata$sample
      ordered_sample_ids <- ordered_sample_ids[ordered_sample_ids %in% colnames(abund_plot)]
      abund_plot <- abund_plot[, ordered_sample_ids]
      
      # Select top 20 taxas
      top_n <- 20
      mean_abund <- rowMeans(abund_plot, na.rm = TRUE)
      top_taxa <- names(sort(mean_abund, decreasing = TRUE))[1:min(top_n, length(mean_abund))]
      abund_plot <- abund_plot[top_taxa, , drop = FALSE]
      
      conditions <- ordered_metadata[[cond_test]]
      unique_conds <- unique(conditions)
      cond_colors <- setNames(viridis(length(unique_conds)), unique_conds)
      col_side_colors <- cond_colors[conditions]
      condition_boundaries <- cumsum(table(conditions))
      colsep_positions <- condition_boundaries[-length(condition_boundaries)]
      
      if (!grepl("ASV", taxon_level, ignore.case = TRUE)) {
        rownames(abund_plot) <- sapply(strsplit(as.character(rownames(abund_plot)), ";"), function(x) {
          x <- trimws(x[x != "" & !is.na(x)])
          if (length(x) > 1) {
            paste(tail(x, 2), collapse = ";")
          } else if (length(x) == 1) {
            x
          } else {
            "Unknown"
          }
        })
      }
      
      n_rows <- nrow(abund_plot)
      n_cols <- ncol(abund_plot)

      # Adjust text size based on number of rows and columns
      cexRow_dynamic <- max(0.4, min(1.0, 10 / n_rows))
      cexCol_dynamic <- max(0.8, min(1.2, 8 / n_cols))

      col_labels <- colnames(abund_plot)

      max_rowname_length <- max(nchar(rownames(abund_plot)))
      margin_left <- max(20, min(40, max_rowname_length * 0.7))

      # Adjust plot size based on number of rows and columns
      width_plot  <- max(12, min(20, n_cols * 0.35 + 12))
      height_plot <- max(8, min(14, n_rows * 0.18 + 5))

      # Adjust scale factor based on number of columns
      scale_factor <- max(0.6, min(1.0, 15 / n_cols))

      # Adjust legend position based on number of columns
      legend_x_pos <- ifelse(n_cols > 40, 0.90, 0.88)

      # Adjust legend margin based on number of conditions
      legend_margin <- ifelse(length(cond_colors) > 6, 8, 6)

      # Adjust plot size based on number of rows and columns
      # width_plot  <- max(12, min(20, n_cols * 0.4 + 10))
      # height_plot <- max(8, min(14, n_rows * 0.2 + 4))
      
      # PNG
      png(file.path(contrast_outdir, paste0("heatmap_", contrast, ".png")), width = width_plot, height = height_plot, units = "in", res = 300)
      par(oma = c(0, 0, 0, legend_margin))
      heatmap.2(as.matrix(abund_plot),
                col = viridis(100),
                trace = "none",
                #scale = "row",
                margins = c(10, margin_left),
                cexRow = cexRow_dynamic,
                cexCol = cexCol_dynamic,
                labCol = col_labels,
                srtCol = 45,
                adjCol = c(1,1),
                key.title = "Relative Abundance",
                key.xlab = "Mean Abundance",
                density.info = "none",
                dendrogram = "both",
                ColSideColors = col_side_colors,
                colsep = colsep_positions,
                sepwidth = c(0.02, 0.02),
                lwid = c(scale_factor, 4), 
                lhei = c(scale_factor, 4),
                #key.par = list(cex = 0.8, cex.axis = 0.5, mar = c(2, 1, 2, 1))
                key.par = list(cex = 0.8, 
                        cex.axis = max(0.4, min(0.6, 6 / n_cols)), 
                        cex.lab = max(0.5, min(0.7, 8 / n_cols)), 
                        mar = c(2, 1, 2, 1)))
      par(xpd = NA)
      legend(x = grconvertX(legend_x_pos, "ndc", "user"), 
        y = grconvertY(0.9, "ndc", "user"), 
        legend = names(cond_colors), fill = cond_colors, 
        title = paste0(cond_test), border = NA, bty = "n", 
        cex = 0.7, x.intersp = 0.5, y.intersp = 0.8)  
      par(xpd = FALSE)
      dev.off()
      
      # PDF
      pdf(file.path(contrast_outdir, paste0("heatmap_", contrast, ".pdf")), width = width_plot, height = height_plot)
      par(oma = c(0, 0, 0, 6))
      heatmap.2(as.matrix(abund_plot),
                col = viridis(100),
                trace = "none",
                #scale = "row",
                margins = c(10, margin_left),
                cexRow = cexRow_dynamic,
                cexCol = cexCol_dynamic,
                labCol = col_labels,
                srtCol = 45,
                adjCol = c(1,1),
                key.title = "Relative Abundance",
                key.xlab = "Mean Abundance",
                density.info = "none",
                dendrogram = "both",
                ColSideColors = col_side_colors,
                colsep = colsep_positions,
                sepwidth = c(0.02, 0.02),
                lwid = c(scale_factor, 4), 
                lhei = c(scale_factor, 4),
                #key.par = list(cex = 0.8, cex.axis = 0.5, mar = c(2, 1, 2, 1))
                key.par = list(cex = 0.8, 
                        cex.axis = max(0.4, min(0.6, 6 / n_cols)), 
                        cex.lab = max(0.5, min(0.7, 8 / n_cols)), 
                        mar = c(2, 1, 2, 1)))
      par(xpd = NA)          
      legend(x = grconvertX(legend_x_pos, "ndc", "user"), 
        y = grconvertY(0.9, "ndc", "user"), 
        legend = names(cond_colors), fill = cond_colors, 
        title = paste0(cond_test), border = NA, bty = "n", 
        cex = 0.7, x.intersp = 0.5, y.intersp = 0.8)
      par(xpd = FALSE)
      dev.off()
    }
  } 
  summary_file <- file.path(taxon_outdir, paste0("DAA_summary_", taxon_level_clean, ".txt"))
  writeLines(summary_lines, con = summary_file)
}

# Export RDS
saveRDS(all_results, file = "all_daa_results.rds")