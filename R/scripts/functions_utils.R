# SECTION : LIBRARIES ---------------------------------------------

library(Seurat)
library(dplyr)
library(here)
library(stringr)

# SECTION 0 : INITIALIZE PROJECT ENVIRONMENT ---------------------------------------------

library(here)

#' Automatically initialize the project directory structure
#'
#' @description Checks for the existence of all required pipeline directories 
#' and creates them recursively if they are missing.
#' @return Invisible NULL. Prints status messages to the console.
#' @export
initialize_project_directories <- function() {
  
  cat("--- Initializing Project Directory Structure ---\n")
  
  # Define all required directories relative to the project root
  required_dirs <- list(
    data    = here::here("data"),
    objects = here::here("objects"),
    scripts = here::here("scripts"),
    figures = here::here("output", "figures"),
    tables  = here::here("output", "tables")
  )
  
  # Loop through each directory, check and create if missing
  for (dir_name in names(required_dirs)) {
    target_path <- required_dirs[[dir_name]]
    
    if (!dir.exists(target_path)) {
      # recursive = TRUE ensures that for output/figures, 'output' is created first automatically
      dir.create(target_path, recursive = TRUE)
      cat(sprintf("Created directory: [%s] -> %s\n", dir_name, target_path))
    } else {
      cat(sprintf("Directory already exists: [%s]\n", dir_name))
    }
  }
  
  cat("--- Directory Initialization Complete ---\n\n")
  return(invisible(NULL))
}

# SECTION 1 : IMPORT DATA  ---------------------------------------------
#' Identify and list scRNA-Seq sample directories with clean formatting
#'
#' @param data_dir The path to the main data directory
#' @return A character vector of sample names
#' @export
list_scrna_samples <- function(data_dir = here::here("data")) {
  # Check if the directory exists
  if (!dir.exists(data_dir)) {
    stop(sprintf("The directory '%s' does not exist. Please check the path.", data_dir))
  }
  
  # List directories (each folder represents a sample)
  sample_paths <- list.dirs(data_dir, full.names = TRUE, recursive = FALSE)
  sample_names <- basename(sample_paths)
  
  # Print the formatted output with horizontal lines
  cat("-------------------------------------\n")
  cat(sprintf("Number of samples imported from the directory (%s) : %d\n", 
              basename(data_dir), length(sample_names)))
  cat("-------------------------------------\n")
  
  # Print individual sample names
  if (length(sample_names) > 0) {
    cat("Samples found:\n")
    purrr::walk(sample_names, ~ cat(paste0("- ", .x, "\n")))
    cat("-------------------------------------\n")
  } else {
    warning("No sample directories found in the specified path.")
    cat("-------------------------------------\n")
  }
  
  return(sample_names)
}


# SECTION 2 : MERGE DATA INTO OBJECT FOR ANALYSIS -------------------------

#' Load 10X datasets and create a merged Seurat object without hardcoded filters
#'
#' @param data_dir Path to the main data directory.
#' @param sample_names Character vector: Names of the sample directories to import
#' @param project_name Name of the Seurat project
#' @return A merged Seurat object with basic custom metadata columns
#' @export
create_merged_seurat <- function(data_dir = here::here("data"), sample_names, project_name = "MCLB_scRNASeq") {
  
  seurat_list <- list()
  
  for (sample in sample_names) {
    sample_path <- file.path(data_dir, sample)
    counts <- Seurat::Read10X(data.dir = sample_path)
    
    # No min.cells/min.features here to allow raw custom QC later
    obj <- Seurat::CreateSeuratObject(
      counts = counts,
      project = project_name
    )
    
    # Custom metadata columns alignment
    obj$samples <- sample
    obj$cells_id <- colnames(obj)
    obj$condition <- ifelse(stringr::str_detect(sample, "Adj"), "Adjacent", "PDAC")
    
    obj <- Seurat::RenameCells(obj, add.cell.id = sample)
    seurat_list[[sample]] <- obj
  }
  
  merged_obj <- merge(
    x = seurat_list[[1]],
    y = seurat_list[-1],
    add.cell.ids = NULL
  )
  
  # Ensure the cell_id matches the new renamed barcodes
  merged_obj$cells_id <- colnames(merged_obj)
  
  cat(sprintf("Successfully merged %d samples into raw Seurat object.\n", length(sample_names)))
  return(merged_obj)
}


# SECTION 3: INITIAL QC ---------------------------------------------------

#' Filter Seurat object based on custom user-defined thresholds
#'
#' @param seurat_obj Seurat object.
#' @param min_features Numeric. Minimum number of features per cell.
#' @param max_features Numeric. Maximum number of features per cell.
#' @param max_mt Numeric. Maximum percentage of mitochondrial reads.
#' @return Filtered Seurat object with mandated metadata columns.
#' @export
apply_qc_filter <- function(seurat_obj, min_features, max_features, max_mt) {
  
  # 1. Calculate mitochondrial percentage if not already present
  if (!"percent.mt" %in% colnames(seurat_obj@meta.data)) {
    seurat_obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(seurat_obj, pattern = "^MT-")
  }
  
  # 2. Ensure all requested metadata slots exist (initialize with NA if missing)
  required_columns <- c("emptyDrops_FDR", "doublet_scores", "doublet_class")
  for (col in required_columns) {
    if (!col %in% colnames(seurat_obj@meta.data)) {
      seurat_obj@meta.data[[col]] <- NA
    }
  }
  
  # NEW: Print the pre-filtering summary requested by the user
  cat("-----------------------------------------------------\n")
  cat("-----------------------------------------------------\n")
  cat("\n---1. Total number of cells before QC filtering :", ncol(seurat_obj), "---\n")
  cat("--- 2. Cells per sample ---\n")
  
  pre_filter_counts <- table(seurat_obj$samples)
  # Loop through each sample to print its name and cell count
  for (sample_name in names(pre_filter_counts)) {
    cat(sprintf("%s : %d\n", sample_name, pre_filter_counts[sample_name]))
  }
  #cat("---------------------------\n")
  
  # 3. Apply the subsetting using user-defined values
  filtered_obj <- subset(
    x = seurat_obj,
    subset = nFeature_RNA > min_features & 
      nFeature_RNA < max_features & 
      percent.mt < max_mt
  )
  
  # 4. Keep only the exact metadata columns requested (plus standard ones)
  columns_to_keep <- c("orig.ident", "nCount_RNA", "nFeature_RNA", "percent.mt", 
                       "emptyDrops_FDR", "cells_id", "doublet_scores", "doublet_class", "samples", "condition")
  
  filtered_obj@meta.data <- filtered_obj@meta.data[, columns_to_keep, drop = FALSE]
  
  cat("\n--- 3. QC Filtering Report ---\n")
  cat(sprintf("Cells before filtering: %d\n", ncol(seurat_obj)))
  cat(sprintf("Cells after filtering:  %d\n", ncol(filtered_obj)))
  cat("-----------------------------------------------------\n")
  cat("-----------------------------------------------------\n")
  
  return(filtered_obj)
}


# SECTION 4 : QC PLOTS ----------------------------------------------------
library(Seurat)
library(ggplot2)

#' Generate QC Violin Plots for a specific sample
#'
#' @param seurat_obj Seurat object (raw or filtered)
#' @param target_sample The name of the sample to plot (e.g., "PDAC1")
#' @param stage_title A label to indicate the stage (e.g., "Pre-filter" or "Post-filter")
#' @return Generates and displays a combined ggplot object in RStudio
#' @export
plot_sample_qc <- function(seurat_obj, target_sample, stage_title) {
  
  # 1. Check if the requested sample exists in the object
  if (!target_sample %in% unique(seurat_obj$samples)) {
    stop(sprintf("Sample '%s' not found in this Seurat object.", target_sample))
  }
  
  # 2. Subset the object temporarily for the target sample
  sample_subset <- subset(x = seurat_obj, subset = samples == target_sample)
  
  # 3. Create individual violin plots with proper styling, titles, and units
  p1 <- Seurat::VlnPlot(sample_subset, features = "nFeature_RNA", pt.size = 0.1) +
    ggplot2::labs(
      title = "Detected Genes",
      x = "Sample ID",
      y = "Count (Genes per Cell)"
    ) +
    ggplot2::theme(legend.position = "none")
  
  p2 <- Seurat::VlnPlot(sample_subset, features = "nCount_RNA", pt.size = 0.1) +
    ggplot2::labs(
      title = "Total RNA Reads (UMIs)",
      x = "Sample ID",
      y = "Count (Transcripts per Cell)"
    ) +
    ggplot2::theme(legend.position = "none")
  
  p3 <- Seurat::VlnPlot(sample_subset, features = "percent.mt", pt.size = 0.1) +
    ggplot2::labs(
      title = "Mitochondrial Content",
      x = "Sample ID",
      y = "Percentage (%)"
    ) +
    ggplot2::theme(legend.position = "none")
  
  # 4. Combine the plots into a single row and add a main title
  combined_plot <- (p1 | p2 | p3) + 
    patchwork::plot_annotation(
      title = sprintf("Quality Control Metrics for Sample: %s (%s)", target_sample, stage_title),
      theme = ggplot2::theme(plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5))
    )
  
  # 5. Print/Display the plot in RStudio Plots pane
  print(combined_plot)
}


# SECTION 5: DOUBLET FILTER ----------------------------------------------------
library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)
library(dplyr)

#' Run scDblFinder and filter out doublet cells per sample with consolidated reporting
#'
#' @param seurat_obj Seurat object (usually after initial QC feature filtering)
#' @return Filtered Seurat object containing only singlets
#' @export
apply_doublet_filter <- function(seurat_obj) {
  
  # 1. Store counts before doublet filtering
  total_cells_qc <- ncol(seurat_obj)
  current_counts <- table(seurat_obj$samples)
  
  meta_results_list <- list()
  samples_list <- unique(seurat_obj$samples)
  
  # 2. Run computation silently to prevent intermediate console logs
  for (s in samples_list) {
    s_obj <- subset(seurat_obj, subset = samples == s)
    raw_counts <- Seurat::GetAssayData(s_obj, layer = "counts", assay = "RNA")
    
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = raw_counts))
    set.seed(42)  # Enforce reproducibility
    
    # Wrapped in suppressMessages to keep console clean for the consolidated report
    sce <- suppressMessages(scDblFinder::scDblFinder(sce))
    
    df_res <- data.frame(
      cell_barcode = colnames(s_obj),
      doublet_scores = sce$scDblFinder.score,
      doublet_class = as.character(sce$scDblFinder.class),
      stringsAsFactors = FALSE
    )
    
    meta_results_list[[s]] <- df_res
  }
  
  # Combine results and align with the main Seurat object
  master_meta <- do.call(rbind, meta_results_list)
  row_matching <- match(colnames(seurat_obj), master_meta$cell_barcode)
  
  seurat_obj$doublet_scores <- master_meta$doublet_scores[row_matching]
  seurat_obj$doublet_class <- master_meta$doublet_class[row_matching]
  
  # Filter to keep ONLY singlets
  filtered_obj <- subset(
    x = seurat_obj,
    subset = doublet_class == "singlet"
  )
  
  total_cells_after <- ncol(filtered_obj)
  
  # 3. Print the entire consolidated report together at the very end
  cat("\n----------------------------------------------------\n")
  cat("----------------------------------------------------\n")
  cat(sprintf("---1. Total number of cells after QC filtering: %d ---\n\n", total_cells_qc))
  
  cat("--- 2. Cells per sample after QC filtering:---\n")
  for (sample_name in names(current_counts)) {
    cat(sprintf("%s : %d\n", sample_name, current_counts[sample_name]))
  }
  cat("\n")
  
  cat("--- 3. Doublet Filtering Report ---\n")
  cat(sprintf("Cells before Doublet Filtering: %d\n", total_cells_qc))
  cat(sprintf("Cells after Doublet Filtering:  %d\n", total_cells_after))
  cat("----------------------------------------------------\n")
  cat("----------------------------------------------------\n")
  
  return(filtered_obj)
}

# SECTION 7 : PROCESSING --------------------------------------------------
library(Seurat)
library(harmony)
library(ggplot2)
library(patchwork)

#' Run integration, dimensionality reduction and multi-resolution clustering
#'
#' @param seurat_obj Clean singlet Seurat object
#' @param batch_var Metadata column for batch correction (default: "samples")
#' @param num_pcs Number of principal components to use (default: 20)
#' @param resolutions Numeric vector of clustering resolutions
#' @return The fully processed Seurat object (with reductions and clusters)
#' @export
run_preprocessing_pipeline <- function(seurat_obj, 
                                       batch_var = "samples", 
                                       num_pcs = 20, 
                                       resolutions = c(0.1, 0.2, 0.3, 0.4, 0.5)) {
  
  # 1. Standard Seurat Workflow (Seurat v5 compliant)
  cat("--- Normalizing and Finding Variable Features ---\n")
  seurat_obj <- Seurat::NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
  seurat_obj <- Seurat::FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
  
  cat("--- Scaling Data and Running PCA ---\n")
  seurat_obj <- Seurat::ScaleData(seurat_obj)
  set.seed(42) # Enforce reproducibility in PCA initialization
  seurat_obj <- Seurat::RunPCA(seurat_obj, npcs = num_pcs, verbose = FALSE)
  
  # 2. Display Elbow Plot (Plots section)
  cat("--- Generating Elbow Plot ---\n")
  elbow_p <- Seurat::ElbowPlot(seurat_obj, ndims = num_pcs, reduction = "pca") +
    ggplot2::ggtitle("PCA Elbow Plot (Variance Explained per PC)") +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 12))
  print(elbow_p)
  
  # 3. Batch Effect Correction via Harmony
  cat(sprintf("--- Running Harmony integration by %s ---\n", batch_var))
  set.seed(42) # Enforce reproducibility in Harmony
  seurat_obj <- harmony::RunHarmony(
    object = seurat_obj, 
    group.by.vars = batch_var, 
    dims.use = 1:num_pcs,
    verbose = FALSE
  )
  
  # 4. Dimensionality Reduction & Graph Construction (based on Harmony)
  cat("--- Running UMAP and Embedding Graphs ---\n")
  set.seed(42) # Enforce reproducibility in UMAP
  seurat_obj <- Seurat::RunUMAP(seurat_obj, reduction = "harmony", dims = 1:num_pcs, verbose = FALSE)
  seurat_obj <- Seurat::FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:num_pcs, verbose = FALSE)
  
  # 5. Multi-resolution Clustering
  cat("--- Finding Clusters across multiple resolutions ---\n")
  set.seed(42) # Enforce reproducibility in Louvain algorithm
  seurat_obj <- Seurat::FindClusters(seurat_obj, resolution = resolutions, verbose = FALSE)
  
  # 6. Automated DimPlots Generation
  active_assay <- Seurat::DefaultAssay(seurat_obj)
  plot_list <- list()
  
  for (res in resolutions) {
    res_column <- paste0(active_assay, "_snn_res.", res)
    
    p <- Seurat::DimPlot(
      object = seurat_obj, 
      reduction = "umap", 
      group.by = res_column, 
      label = TRUE, 
      repel = TRUE, 
      label.size = 3
    ) + 
      ggplot2::ggtitle(paste("Resolution", res)) +
      ggplot2::labs(x = "UMAP_1", y = "UMAP_2") + 
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 11),
        legend.text = ggplot2::element_text(size = 7),
        legend.key.size = ggplot2::unit(0.3, "cm"),
        axis.title = ggplot2::element_text(size = 9)
      )
    
    plot_list[[as.character(res)]] <- p
  }
  
  # Combine plots using patchwork
  combined_plots <- patchwork::wrap_plots(plot_list, ncol = 2) + 
    patchwork::plot_annotation(
      title = "Comparison of Clustering Resolutions (Harmony Integrated)",
      theme = ggplot2::theme(plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5))
    )
  
  # Display the resolution plot in RStudio
  print(combined_plots)
  
  # Return the Seurat object
  return(seurat_obj)
}


# SECTION 8 :  ------------------------------------------------------------

plot_custom_umap <- function(seurat_obj, group_by_var, plot_title = "UMAP Plot") {
  library(Seurat)
  library(ggplot2)
  
  p <- DimPlot(seurat_obj, 
               reduction = "umap", 
               group.by = group_by_var, 
               #label = TRUE, 
               #repel = TRUE, 
               label.size = 3) + 
    ggtitle(plot_title) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12), 
      legend.text = element_text(size = 8),    
      legend.title = element_text(size = 9),   
      legend.key.size = unit(0.4, "cm")        
    )
  
  return(p)
}


# SECTION 9.1 : SingleR ANNOTATION FOR PANCREAS ------------------------------------------
library(Seurat)
library(SingleR)
library(celldex)
library(Azimuth)
library(HGNChelper)

#' Run SingleR Annotation (Cluster-based)
#' @param seurat_obj A Seurat object
#' @param cluster_col The metadata column containing the clusters (default: "RNA_snn_res.0.3")
#' @return Seurat object with 'singleR_labels' in meta.data
annotate_with_singler <- function(seurat_obj, cluster_col = "RNA_snn_res.0.3") {
  # Set seed
  set.seed(42)
  
  seurat_obj[["RNA"]] <- as(seurat_obj[["RNA"]], Class = "Assay")
  
  # 1. Loading the reference dataset
  ref_data <- celldex::HumanPrimaryCellAtlasData()
  
  # 2. Convert to SingleCellExperiment
  sce_obj <- Seurat::as.SingleCellExperiment(seurat_obj, assay = "RNA")
  
  # 3. SingleR Execution Based on CLUSTERS
  predictions <- SingleR::SingleR(
    test = sce_obj, 
    ref = ref_data, 
    labels = ref_data$label.main,
    clusters = seurat_obj@meta.data[[cluster_col]]
  )
  
  # 4. Create a data frame with the results by cluster
  singleR_results <- data.frame(
    cluster = rownames(predictions),
    predicted_cell_type = predictions$labels,
    stringsAsFactors = FALSE
  )
  
  # 5. Mapping of labels to cells
  current_clusters <- as.character(seurat_obj@meta.data[[cluster_col]])
  matched_indices <- match(current_clusters, singleR_results$cluster)
  seurat_obj$singleR_labels <- singleR_results$predicted_cell_type[matched_indices]
  
  return(seurat_obj)
}

# SECTION 9.2 : AZIMUTH ANNOTATION FOR PANCREAS ------------------------------------------

#' Run Azimuth Label Transfer
#' @param seurat_obj A Seurat object
#' @param cluster_col Optional metadata column containing the clusters (default: "RNA_snn_res.0.3")
#' @return Seurat object with 'azimuth_labels' in meta.data
annotate_with_azimuth <- function(seurat_obj, cluster_col = "RNA_snn_res.0.2") {
  # Set seed
  set.seed(42)
  
  # Performing an Azimuth scan using the reference for the pancreas
  seurat_obj <- Azimuth::RunAzimuth(seurat_obj, reference = "pancreasref")
  
  # Check for the 'predicted.annotation.l1' column (specific to the Pancreas reference)
  if ("predicted.annotation.l1" %in% colnames(seurat_obj@meta.data)) {
    seurat_obj$azimuth_labels <- seurat_obj$predicted.annotation.l1
  } else {
    seurat_obj$azimuth_labels <- NA
    warning("Azimuth did not produce the expected 'predicted.annotation.l1' column. Please check metadata columns")
  }
  
  return(seurat_obj)
}


# SECTION 10 : OVERVIEW METADATA ------------------------------------------

# Description: Prints metadata columns, total number of cells and 
#             number of cells per cluster and cell type 
# Arguments:
#   - seurat_obj: Seurat object to check
#   - cluster_col: col name of clustering ("seurat_clusters" or "RNA_snn_res").
#   - annot_col: col name of annotation ("azimuth_L2" or "final_annotation").

object_metadata_overview <- function(seurat_obj, cluster_col = "seurat_clusters", annot_col = "azimuth_L2") {
  
  cat("\n==================================================\n")
  cat("        SEURAT OBJECT METADATA OVERVIEW           \n")
  cat("==================================================\n\n")
  
  # 1.Print metadata columns
  cat("--- 1. Metadata Columns (colnames) ---\n")
  print(colnames(seurat_obj@meta.data))
  cat("\n--------------------------------------------------\n")
  
  # 2. Total number of cells
  total_cells <- ncol(seurat_obj)
  cat(paste("--- 2. Total cells in object:", total_cells, "---\n\n"))
  
  # Number of cells per cluster
  if (cluster_col %in% colnames(seurat_obj@meta.data)) {
    cat(paste("Number of cells per cluster (Column:", cluster_col, "):\n"))
    print(table(seurat_obj@meta.data[[cluster_col]]))
  } else {
    warning(paste("Column", cluster_col, "not found in metadata!"))
  }
  cat("\n--------------------------------------------------\n")
  
  # 3. Number of cells per cell type
  if (annot_col %in% colnames(seurat_obj@meta.data)) {
    cat(paste("--- 3. Cell Types List (Column:", annot_col, "): ---\n"))
    print(table(seurat_obj@meta.data[[annot_col]]))
  } else {
    warning(paste("Column", annot_col, "not found in metadata!"))
  }
  cat("\n==================================================\n\n")
}


# SECTION 10: COMPARE ANNOTATION RESULTS  -------------------------------------------------------------
#' Compare Annotations Across Clusters
#' @param seurat_obj A Seurat object
#' @param cluster_col The metadata column containing the clusters
#' @return Prints cross-tabulation tables for SingleR and Azimuth
compare_annotations <- function(seurat_obj, cluster_col) {
  message("--- SingleR Annotation per Cluster ---")
  singler_table <- table(seurat_obj@meta.data[[cluster_col]], seurat_obj$singleR_labels)
  print(singler_table)
  
  message("\n--- Azimuth Annotation per Cluster ---")
  azimuth_table <- table(seurat_obj@meta.data[[cluster_col]], seurat_obj$azimuth_labels)
  print(azimuth_table)
}


# SECTION 11 : SUBSET RE PREPROCESSING ------------------------------------

#' Re-preprocess Isolated Fibroblasts Subset
#' @param subset_obj A subsetted Seurat object (fibroblasts only)
#' @param n_features Number of highly variable genes to detect (default: 2000)
#' @return Preprocessed Seurat object with new HVGs, PCA, and UMAP
re_preprocess_fibroblasts <- function(subset_obj, batch_col = "samples", n_features = 2000) {
  # 1. Set the seed
  set.seed(42)
  
  message("--- Starting Re-preprocessing for Fibroblasts Subset ---")
  
  # 2. Find HVGs in the new environment of Fibroblasts
  message("Finding new Highly Variable Features...")
  subset_obj <- Seurat::FindVariableFeatures(
    subset_obj, 
    selection.method = "vst", 
    nfeatures = n_features,
    verbose = FALSE
  )
  
  # 3. Scaling on new HVGs
  message("Scaling data...")
  subset_obj <- Seurat::ScaleData(subset_obj, verbose = FALSE)
  
  # 4. Run PCA on new HVGs
  message("Running PCA...")
  subset_obj <- Seurat::RunPCA(subset_obj, npcs = 30, seed.use = 42, verbose = FALSE)
  
  # 5. New Harmony to correct the batch effect 
  message("Running Harmony integration...")
  subset_obj <- harmony::RunHarmony(
    object = subset_obj,
    group.by.vars = batch_col,
    reduction.use = "pca",
    assay.use = "RNA",
    dims.use = 1:20,
    max_iter = 20,
    verbose = FALSE
  )
  
  # 5. New UMAP based on Harmony embdeddings for the subset
  message("Running UMAP...")
  message("Running UMAP on Harmony embeddings...")
  subset_obj <- Seurat::RunUMAP(
    subset_obj, 
    reduction = "harmony", 
    dims = 1:20, 
    seed.use = 42, 
    verbose = FALSE
  )
  
  message("--- Re-preprocessing Completed Successfully ---")
  return(subset_obj)
}


# SECTION 12 : EXPORT THE CSV ---------------------------------------------
#' Export Preprocessed Fibroblasts to CSV for Machine Learning (Cluster-based Target)
#' @param seurat_obj Preprocessed Seurat object
#' @param output_path Path where the CSV file will be saved
#' @return Matrix data frame that was written to CSV
export_fibroblasts_to_csv <- function(seurat_obj, output_path = "data/fibroblasts_ml_input.csv") {
  message("--- Preparing Matrix for Machine Learning Export ---")
  
  # 1. Filter the dataset to keep ONLY clusters 2 and 9
  # (This ensures that only the target cells are included in the ML matrix)
  current_clusters <- Seurat::Idents(seurat_obj)
  cells_to_keep <- current_clusters %in% c("2", "9")
  
  if(sum(cells_to_keep) == 0) {
    stop("No cells found in clusters 2 or 9. Make sure identity classes are set correctly.")
  }
  
  seurat_filtered <- subset(seurat_obj, cells = names(current_clusters[cells_to_keep]))
  
  # 2. Identification of the 2,000 Highly Variable Genes (HVGs)
  hvgs <- Seurat::VariableFeatures(seurat_filtered)
  if(length(hvgs) == 0) {
    stop("No Variable Features found in the object. Please run FindVariableFeatures first.")
  }
  
  # 3. Export the log-normalized expression data for HVGs only
  expression_matrix <- as.matrix(Seurat::GetAssayData(seurat_filtered, assay = "RNA", layer = "data")[hvgs, ])
  expression_df <- as.data.frame(t(expression_matrix))
  
  # 4. Creating Metadata columns 
  meta_df <- data.frame(
    Cell_ID    = rownames(expression_df),
    Patient_ID = seurat_filtered$samples,
    Tissue     = seurat_filtered$condition, 
    Target     = ifelse(Seurat::Idents(seurat_filtered) == "2", 1, 0), # 1 for Activated (Cluster 2), 0 for Quiescent (Cluster 9)
    stringsAsFactors = FALSE
  )
  
  # Merging Metadata with Gene Features
  final_ml_dataset <- cbind(meta_df, expression_df)
  
  # 6. Create a folder if it doesn't exist and export to CSV
  if(!dir.exists(dirname(output_path))) {
    dir.create(dirname(output_path), recursive = TRUE)
  }
  
  message("Writing dataset to: ", output_path)
  utils::write.csv(final_ml_dataset, file = output_path, row.names = FALSE)
  
  message("--- Export Completed Successfully ---")
  message("Total Cells Exported: ", nrow(final_ml_dataset))
  message("Activated (1): ", sum(final_ml_dataset$Target == 1), " | Quiescent (0): ", sum(final_ml_dataset$Target == 0))
  
  return(final_ml_dataset)
}