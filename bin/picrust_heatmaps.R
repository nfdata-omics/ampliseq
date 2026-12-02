#!/usr/bin/env Rscript

# -------------------------------
# Picrust heatmaps
# Written by Camilla Callierotti and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------

# ------ LIBRARIES ------ #
suppressMessages(library(KEGGREST))
suppressMessages(library(ComplexHeatmap))
#suppressMessages(library(InteractiveComplexHeatmap))
suppressMessages(library(circlize))
suppressMessages(library(dendextend))
suppressMessages(library(RColorBrewer))
#suppressMessages(library(htmltools))
#suppressMessages(library(htmlwidgets))
#suppressMessages(library(shiny))
#suppressMessages(library(shinyjs))
suppressMessages(library(magick))
#suppressMessages(library(shinyWidgets))
suppressMessages(library(gridtext))
suppressMessages(library(optparse))
ht_opt$message = FALSE 

# ------ COMMAND LINE ARGS ------ #
parser <- OptionParser(usage = "%prog [options] ko_data ec_data metadata condition_column",
             description = "-----------------------------------------------------------
  Description: This script performs heatmaps of picrust2 results.
  Required input:
   1. KEGG orthologs (KO) table: from picrust2, with KO IDs as row names and samples as columns.
   2. Enzyme Commission (EC) table: from picrust2, with EC IDs as row names and samples as columns.
   3. Metadata file: input file with sample metadata, including a column for the condition to be tested.
   4. Condition column: the name of the column in the metadata file that contains the condition to be tested.
   5. kegg_rds: Path to kegg_rds.
   6. ec_rds: Path to ec_rds.
   7. kegg_rds_out: Temporal path for kegg_rds.
   8. ec_rds_out: Temporal path for ec_rds.
            -----------------------------------------------------------")

arguments <- parse_args(parser, args <- commandArgs(trailingOnly = TRUE), positional_arguments = TRUE)

# Check if required arguments are provided
if (length(arguments$args) < 4) {
  stop("Error: KEGG orthologs, EC table, metadata file, contrast string, and condition column are required.")
}

# Use the arguments
ko_data <- arguments$args[1]
ec_data <- arguments$args[2]
metadata <- arguments$args[3]
condition_column <- arguments$args[4]
kegg_rds <- arguments$args[5]
ec_rds <- arguments$args[6]
#kegg_rds_out <- arguments$args[5]
#ec_rds_out<- arguments$args[6]

# ------ LOAD DATA ------ #
df_kegg <- read.csv(ko_data, sep="\t", row.names = 1)  
df_ec <- read.csv(ec_data, sep="\t", row.names = 1)  
metadata <- read.csv(metadata, sep="\t")  

# Ignore description col
mat_kegg <- as.matrix(df_kegg[-1])
mat_ec <- as.matrix(df_ec[-1])

# Convert to lowercase to match with retrieval api and intermediate file
rownames(mat_ec) <- tolower(rownames(mat_ec))

# Subset for test
# mat_kegg <- mat_kegg[1:100, ]  # KEGG subset
# mat_ec <- mat_ec[1:50, ]      # EC subset

# ------ KEGG MAPPING ------ #
print("processing KEGG data")
kegg_categories_mapping <- readRDS(kegg_rds)
missing_kos <- setdiff(rownames(mat_kegg), names(kegg_categories_mapping))  # Identify KOs not yet mapped
mapped_kos <- kegg_categories_mapping[intersect(rownames(mat_kegg), names(kegg_categories_mapping))]  # Already mapped KOs

# Initialize new_kegg_clean as empty named vector
new_kegg_clean <- setNames(character(0), character(0))

if (length(missing_kos) > 0) {
  # Chunk KOs for batch processing with KEGG API
  ko_chunks <- split(missing_kos, ceiling(seq_along(missing_kos) / 10))
  
  # Function to extract KEGG categories with better error handling
  extract_kegg_categories <- function(ko_chunks) {
    kegg_categories <- setNames(character(0), character(0))
    failed_kos <- c()
    
    for (chunk in ko_chunks) {
      if (length(chunk) == 0) next
      
      for (ko_num in chunk) {
        if (is.na(ko_num) || ko_num == "") next
        
        tryCatch({
          result <- keggGet(ko_num)
          if (length(result) > 0 && !is.null(result[[1]]$BRITE)) {
            brite_field <- result[[1]]$BRITE
            if (length(brite_field) >= 3) {
              kegg_categories[ko_num] <- brite_field[3]
            } else if (length(brite_field) >= 1) {
              kegg_categories[ko_num] <- brite_field[1]
            } else {
              kegg_categories[ko_num] <- "Unknown"
            }
          } else {
            kegg_categories[ko_num] <- "Unknown"
          }
          Sys.sleep(0.1)
        }, error = function(e) {
          failed_kos <<- c(failed_kos, ko_num)
          kegg_categories[ko_num] <<- "Unknown"
        })
      }
    }
    
    # Print failed KOs if any
    if (length(failed_kos) > 0) {
      message("Failed to retrieve KEGG categories for the following KOs: ", paste(failed_kos, collapse = ", "))
    }
    
    return(kegg_categories)
  }

  new_kegg_clean <- extract_kegg_categories(ko_chunks)
  
  # Apply the extraction function to chunks
#   new_kegg_list <- lapply(ko_chunks, extract_kegg_categories)
  
#   # Combine all results
#   if (length(new_kegg_list) > 0) {
#     new_kegg_clean <- do.call(c, new_kegg_list)
#   }
} else {
   message("No missing KOs to process")
 }

# Combine newly and already mapped KOs
kegg_data <- c(mapped_kos, new_kegg_clean)

# ------ EC MAPPING ------ #
print("processing EC data")
ec_class_mapping <- readRDS(ec_rds)
missing_ecs <- setdiff(tolower(rownames(mat_ec)), names(ec_class_mapping))
#mapped_ecs <- ec_class_mapping[tolower(rownames(mat_ec)) %in% names(ec_class_mapping)]
mapped_ecs <- ec_class_mapping[intersect(rownames(mat_ec), names(ec_class_mapping))]

# Initialize new_ec_clean as empty named vector
new_ec_clean <- setNames(character(0), character(0))

if (length(missing_ecs) > 0) {
  # Chunk ECs for batch processing with KEGG API
  ec_chunks <- split(missing_ecs, ceiling(seq_along(missing_ecs) / 10))
  
  # Function to extract EC categories with better error handling
  extract_ec_classes <- function(ec_chunks) {
    ec_classes <- setNames(character(0), character(0))
    failed_ecs <- c()
    
    for (chunk in ec_chunks) {
      if (length(chunk) == 0) next
      
      for (ec_num in chunk) {
        if (is.na(ec_num) || ec_num == "") next
        
        tryCatch({
          result <- keggGet(ec_num)
          if (length(result) > 0 && !is.null(result[[1]]$CLASS)) {
            class <- result[[1]]$CLASS
            if (length(class) >= 1) {
              ec_classes[ec_num] <- class[1]
            } else {
              ec_classes[ec_num] <- "Unknown"
            }
          } else {
            ec_classes[ec_num] <- "Unknown"
          }
          Sys.sleep(0.1)
        }, error = function(e) {
          failed_ecs <<- c(failed_ecs, ec_num)
          ec_classes[ec_num] <<- "Unknown"
        })
      }
    }
    
    # Print failed ECs if any
    if (length(failed_ecs) > 0) {
      message("Failed to retrieve EC classes for the following ECs: ", paste(failed_ecs, collapse = ", "))
    }
    
    return(ec_classes)
  }
  
  # Apply the extraction function to chunks
  new_ec_clean <- extract_ec_classes(ec_chunks)
  new_ec_clean <- gsub(";", "", new_ec_clean)
  #new_ec_list <- lapply(ec_chunks, extract_ec_classes)
  
  # # Combine all results
  # if (length(new_ec_list) > 0) {
  #   new_ec_clean <- do.call(c, new_ec_list)
  #   # Clean EC category names
  #   new_ec_clean <- gsub(";", "", new_ec_clean)
  # }
} else {
  message("No missing ECs to process")
}

# Combine newly and already mapped ECs
ec_data <- c(mapped_ecs, new_ec_clean)

# ------ PREPARE HEATMAP DATA ------ #
lookup_category <- function(mapping, ids) {
  vapply(ids, function(id) {
    x <- if (id %in% names(mapping)) mapping[[id]]
    if (length(x)) as.character(x[1]) else NA_character_
  }, character(1))
}

# KEGG
category_vec_kegg <- lookup_category(kegg_data, rownames(mat_kegg))
category_vec_kegg <- gsub("^\\s*\\d+\\.\\s*", "", category_vec_kegg)  # Clean category names
valid_rows_kegg <- !is.na(category_vec_kegg) & apply(mat_kegg, 1, sd) > 0  # zero-variance rows -> NaN z-scores
mat_kegg_clean <- mat_kegg[valid_rows_kegg, , drop = FALSE]
if (nrow(mat_kegg_clean) == 0) stop("No KOs matched a KEGG category: check IDs in ", ko_data, " vs ", kegg_rds)
category_vec_kegg_clean <- category_vec_kegg[valid_rows_kegg]
category_factor_kegg <- factor(category_vec_kegg_clean, levels = unique(category_vec_kegg_clean))
mat_kegg_ordered <- mat_kegg_clean[order(category_factor_kegg), , drop = FALSE]
row_split_kegg <- category_factor_kegg[order(category_factor_kegg)]
mat_kegg_scaled <- t(scale(t(mat_kegg_ordered)))

# EC
category_vec_ec <- lookup_category(ec_data, rownames(mat_ec))
valid_rows_ec <- !is.na(category_vec_ec) & apply(mat_ec, 1, sd) > 0  # zero-variance rows -> NaN z-scores
mat_ec_clean <- mat_ec[valid_rows_ec, , drop = FALSE]
if (nrow(mat_ec_clean) == 0) stop("No ECs matched an EC class: check IDs in ", ec_data, " vs ", ec_rds)
category_vec_ec_clean <- category_vec_ec[valid_rows_ec]
category_factor_ec <- factor(category_vec_ec_clean, levels = unique(category_vec_ec_clean))
mat_ec_ordered <- mat_ec_clean[order(category_factor_ec), , drop = FALSE]
row_split_ec <- category_factor_ec[order(category_factor_ec)]
mat_ec_scaled <- t(scale(t(mat_ec_ordered)))

# ------ PREPARE HEATMAP ANNOTATION ------ #
make_annotation <- function(metadata, condition_column) {
  metadata <- metadata[match(colnames(mat_kegg), metadata[[1]]), ]  # col 1 = sample ID
  if (anyNA(metadata[[1]])) stop("Samples missing in metadata: ", paste(colnames(mat_kegg)[is.na(metadata[[1]])], collapse = ", "))
  condition_values <- metadata[[condition_column]]
  unique_conditions <- unique(condition_values)
  
  # Generate colors based on the number of unique conditions
  condition_colors <- if (length(unique_conditions) == 1) {
    setNames("#64d5e1", unique_conditions)  # Default blue
  } else if (length(unique_conditions) == 2) {
    setNames(c("#64d5e1", "#f1988f"), unique_conditions)  # Blue and orange
  } else {
    palette <- colorRampPalette(brewer.pal(8, "Set2"))
    setNames(palette(length(unique_conditions)), unique_conditions)
  }
  
  # Return HeatmapAnnotation object
  HeatmapAnnotation(
    Condition = condition_values,
    col = list(Condition = condition_colors),
    annotation_label = gt_render("**Condition**", gp = gpar(fontsize = 12, fontface = "italic", col = "blue")),
    show_legend = TRUE
  )
}

ha <- make_annotation(metadata, condition_column)

# ------ CUSTOM COLOR PALETTES ------ #
make_custom_gradient_palette <- function(matrix, low_color = "#6c67b9", high_color = "#fe5657") {
  value_range <- range(matrix, na.rm = TRUE)
  colorRamp2(c(value_range[1], value_range[2]), c(low_color, high_color))
}

col_fun_kegg <- make_custom_gradient_palette(mat_kegg_scaled)
col_fun_ec <- make_custom_gradient_palette(mat_ec_scaled)

# ------ HEATMAP PLOTTING ------ #
make_heatmap <- function(mat, col_fun, row_split) {
  Heatmap(mat,
          name = "Abundance (Z-score)",
          col = col_fun,
          row_split = row_split,
          show_row_names = FALSE,
          row_title_rot = 0,
          row_title_side = "right",
          column_km = 3,
          column_km_repeats = 100,
          row_gap = unit(1, "mm"),
          column_gap = unit(0, "mm"),
          border = FALSE,
          use_raster = TRUE,
          raster_quality = 3,
          heatmap_width = unit(20, "cm"),
          heatmap_height = unit(25, "cm"),
          top_annotation = ha)
}

save_heatmap <- function(ht, prefix) {
  # Draw once on a null device to get the full size (body + row titles + legend)
  pdf(NULL)
  ht_drawn <- draw(ht, merge_legend = TRUE)
  w <- convertX(ComplexHeatmap:::width(ht_drawn), "inch", valueOnly = TRUE) + 3
  h <- convertY(ComplexHeatmap:::height(ht_drawn), "inch", valueOnly = TRUE) + 1
  dev.off()

  pdf(paste0(prefix, ".pdf"), width = w, height = h)
  draw(ht, merge_legend = TRUE)
  dev.off()

  png(paste0(prefix, ".png"), width = w, height = h, units = "in", res = 300)
  draw(ht, merge_legend = TRUE)
  dev.off()
}

set.seed(123)  # column_km uses k-means: fixes the column clusters between runs
save_heatmap(make_heatmap(mat_kegg_scaled, col_fun_kegg, row_split_kegg), "heatmap_kegg")
save_heatmap(make_heatmap(mat_ec_scaled, col_fun_ec, row_split_ec), "heatmap_ec")
