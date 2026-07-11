# 1. Load Libraries
library(Seurat)
library(dplyr)
library(here)
library(stringr)

source(here::here("scripts", "functions_utils.R"))
set.seed(42)


# SECTION 0: INITIALIZE PROJECT ENVIRONMENT --------------------------------
# 1. Preparation of all necessary directories (data, objects, figures, etc.))
initialize_project_directories()

# 2. BiocManager Installation 
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

#BiocManager::install(c("DropletUtils", "scDblFinder", "SingleCellExperiment"))


# SECTION 1: IMPORT DATA --------------------------------------------------
# Call the function pointing to data directory 
samples <- list_scrna_samples(data_dir = here::here("data"))


# SECTION 2 : MERGE DATA INTO OBJECT FOR ANALYSIS -------------------------
# The function directly returns the merged Seurat object
merged_seurat <- create_merged_seurat(sample_names = samples)

# Save the raw merged object
saveRDS(merged_seurat,file = here::here("objects", "merged_raw_seurat.rds"))

# SECTION 3: INITIAL QC ---------------------------------------------------
# 1. Choose the thresholds for each Quality control filter
MIN_FEATURES <- 200
MAX_FEATURES <- 6000
MAX_MITO_PCT <- 15.0  # e.g. 15%

# 2. Run the filtering function 
filtered_seurat <- apply_qc_filter(
  seurat_obj = merged_seurat,
  min_features = MIN_FEATURES,
  max_features = MAX_FEATURES,
  max_mt = MAX_MITO_PCT
)

# Verify the metadata columns 
print(colnames(filtered_seurat@meta.data))

# 3. QC plot generation for the filtered sample we want to inspect
plot_sample_qc(
  seurat_obj = filtered_seurat,
  target_sample = "PDAC6", # choose the desired sample
  stage_title = "Post-filter"
)
# Verify metadata
print(colnames(filtered_seurat@meta.data))

# Save the initial QC filtered object
saveRDS(filtered_seurat,file = here::here("objects", "qc_filtered_seurat.rds"))

# SECTION 5: SECOND QC ----------------------------------------------------
# Run the function
filtered_singlets_seurat <- apply_doublet_filter(seurat_obj = filtered_seurat)

# Verify that doublet_class is updated and check the final dimensions
print(table(filtered_singlets_seurat$doublet_class))

# Save the totally filtered object (clean object)
saveRDS(filtered_singlets_seurat,file = here::here("objects", "clean_seurat.rds"))

# SECTION 6: CONSOLIDATED CELL ATTRITION REPORT ---------------------------

# 1. Load objects to retrieve the number of cells per step of filtering process
raw_meta     <- readRDS(here::here("objects", "merged_raw_seurat.rds"))@meta.data
qc_meta      <- readRDS(here::here("objects", "qc_filtered_seurat.rds"))@meta.data
singlet_meta <- readRDS(here::here("objects", "clean_seurat.rds"))@meta.data

# 2. Calculation of number of cells per sample in each step
raw_counts     <- table(raw_meta$samples)
qc_counts      <- table(qc_meta$samples)
singlet_counts <- table(singlet_meta$samples)

# 3. Data Frame creation
attrition_df <- data.frame(
  Sample_ID       = names(raw_counts),
  Raw_Cells       = as.numeric(raw_counts),
  Post_QC_Cells   = as.numeric(qc_counts),
  Final_Singlets  = as.numeric(singlet_counts),
  Doublets_Removed = as.numeric(qc_counts) - as.numeric(singlet_counts),
  stringsAsFactors = FALSE
)

# 4. Print Summary report at the Console
cat("\n=========================================================================\n")
cat("===            CONSOLIDATED CELL QUALITY CONTROL REPORT               ===\n")
cat("=========================================================================\n\n")

print(attrition_df, row.names = FALSE)

cat("\n-------------------------------------------------------------------------\n")
cat(sprintf("TOTAL RAW CELLS IMPORTED : %d\n", sum(attrition_df$Raw_Cells)))
cat(sprintf("TOTAL CELLS AFTER INITIAL QC : %d (Lost %d cells)\n", 
            sum(attrition_df$Post_QC_Cells), sum(attrition_df$Raw_Cells) - sum(attrition_df$Post_QC_Cells)))
cat(sprintf("TOTAL FINAL CLEAN SINGLETS   : %d (Lost %d doublets)\n", 
            sum(attrition_df$Final_Singlets), sum(attrition_df$Doublets_Removed)))
cat("=========================================================================\n")


# SECTION 7 : PROCESSING --------------------------------------------------
# 1. Load the the filtered object 
clean_object <- readRDS(here::here("objects", "clean_seurat.rds"))


# 2. Overview objects details
print(dim(clean_object))
colnames(clean_object@meta.data)
unique(clean_object$samples)
unique(clean_object$condition)


# 3. Execute the pre-processing pipeline
integrated_obj <- run_preprocessing_pipeline(
  seurat_obj   = clean_object,
  batch_var    = "samples",
  num_pcs      = 20,
  resolutions  = c(0.1, 0.2, 0.3, 0.4, 0.5)
)

# 4. Plots
# 4.1 Resolutions
p_08 <- DimPlot(integrated_obj, group.by = "RNA_snn_res.0.1", label = TRUE) + ggtitle("Resolution 0.1")
p_10 <- DimPlot(integrated_obj, group.by = "RNA_snn_res.0.2", label = TRUE) + ggtitle("Resolution 0.2")
p_11 <- DimPlot(integrated_obj, group.by = "RNA_snn_res.0.3", label = TRUE) + ggtitle("Resolution 0.3")


p_08 
p_10
p_11

ggplot2::ggsave(
  filename = here::here("output", "figures", "Batch Check.png"),
  plot     = p_batch,
  width    = 7,
  height   = 5,
  dpi      = 150
)
# 4.2 Batch effect check
p_batch <- plot_custom_umap(integrated_obj, group_by_var = "samples", plot_title = "UMAP by Sample (Batch Check)")
p_batch

# 5. Clustree (to view how the cells are distributed in the clusters per resolution)
library(clustree)

# 5.1. Use the columns with the resolutions we need on the Clustree depiction
columns_to_plot <- integrated_obj@meta.data[, c("RNA_snn_res.0.1","RNA_snn_res.0.2", "RNA_snn_res.0.3","RNA_snn_res.0.4")]

# 5.2. Draw the clustree providing only the desired resolutions of step 2.1 
clustree(columns_to_plot, prefix = "RNA_snn_res.")

# 6. Select the desired resolution 
selected_res <- "RNA_snn_res.0.2"
Idents(integrated_obj) <- selected_res 
table(Idents(integrated_obj)) # check if the idents changed

# 7. Save
saveRDS(integrated_obj, file = "objects/integrated_seurat.rds")



# SECTION 8: SingleR & AZIMUTH ANNOTATION -------------------------------------------

# Call the object & choose the desired resolution
integrated_obj <- readRDS("objects/integrated_seurat.rds")
selected_res <- "RNA_snn_res.0.2"

#source(here::here("scripts", "functions_utils.R"))
# Check the meta.data columns
colnames(annotated_obj@meta.data)

# 1. Create the annotated_obj 
annotated_obj <- integrated_obj

# 2. SingleR Annotation for Pancreas
message("Running SingleR...")
annotated_obj <- annotate_with_singler(annotated_obj, cluster_col = "selected_res")

# 3. Azimuth Annotation for Pancreas
message("Running Azimuth...")
annotated_obj <- annotate_with_azimuth(annotated_obj, cluster_col = "selected_res")

# 4. Check how the annotation columns stored in meta.data
head(annotated_obj@meta.data[, c("singleR_labels", "azimuth_labels")])


# 5. Overview cell type composition

object_metadata_overview(
  seurat_obj = annotated_obj, 
  cluster_col = "RNA_snn_res.0.2", 
  annot_col = "azimuth_labels" 
)

object_metadata_overview(
  seurat_obj = annotated_obj, 
  cluster_col = "RNA_snn_res.0.2", 
  annot_col = "singleR_labels" 
)

# 6. Plot the results

DimPlot(annotated_obj, reduction = "umap", group.by = "RNA_snn_res.0.2", label = TRUE, 
        label.size = 2.5, repel = TRUE) + 
  theme(legend.position = "right") & 
  plot_annotation(title = 'PDAC Landscape (Clusters)', 
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))



DimPlot(annotated_obj, reduction = "umap", group.by = "singleR_labels", label = TRUE, 
        label.size = 2.5, repel = TRUE) + 
  theme(legend.position = "right") & 
  plot_annotation(title = 'PDAC Landscape (Annotated)', 
                  theme = theme(plot.title = element_text(hjust = 0.5, size =15 , face = "bold")))


DimPlot(annotated_obj, reduction = "umap", group.by = "azimuth_labels", label = TRUE, 
        label.size = 2.5, repel = TRUE) + 
  theme(legend.position = "right") & 
  plot_annotation(title = 'PDAC Landscape (Annotated)', 
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold")))


# 3. Save
saveRDS(annotated_obj, file = "objects/annotated_seurat.rds")
#annotated_obj <- readRDS("objects/annotated_seurat.rds")


# SECTION 9 : COMPARE ANNOTATION RESULTS ----------------------------------

# Ορισμός του resolution που χρησιμοποιούμε (0.2 βάσει του screenshot σας)
selected_res <- "RNA_snn_res.0.2"

# 1. Εκτέλεση της σύγκρισης των annotations
compare_annotations(annotated_obj, cluster_col = selected_res)
#  SECTION 9: CHECK MARKERS GENE EXPRESSION ----

message("Projecting marker genes...")

# 1. Assay preparation and level consolidation (Required for Seurat v5)
DefaultAssay(integrated_obj) <- "RNA"
integrated_obj <- JoinLayers(integrated_obj)

# 2. We set the Idents so that the calculations be correct and the labels are visible
#Idents(integrated_obj) <- "seurat_clusters"
Idents(annotated_obj) <- "RNA_snn_res.0.2"

# 3. We define the list of genes
# "ACTA2","COL1A1","POSTN" --> Activated stellate cells
# "PDGFRB","RBP1","DCN" --> Quiescent stellate cells
# "EPCAM", "KRT19","CDH1" --> Epithelial Ductal cells
# "PTPRC" --> CD45 Immune system cells

markers <- c("PTPRC")

# 4. Creating Feature Plots 
options(ggrepel.max.overlaps = Inf)

p_markers <- FeaturePlot(
  object = annotated_obj, 
  features = markers, 
  reduction = "umap", 
  min.cutoff = "q9",
  label = TRUE, 
  repel = TRUE, 
  label.size = 2, 
  combine = FALSE
)

# 5. Grid organization with patchwork and adding the Global Title
library(patchwork)

combined_markers_plot <- wrap_plots(p_markers, ncol = 2) & 
  theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        axis.title = element_text(size = 8))

# 6. Add a central title and display the final grid
final_plot <- combined_markers_plot + 
  plot_annotation(
    title = 'Immune system Cells Marker Expression', # ADD THE APPROPRIATE TITLE
    theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
  )

print(final_plot)


# SECTION 10 : DOTPLOT ----------------------------------------------------

# "ACTA2","COL1A1","POSTN" --> Activated stellate cells
# "PDGFRB","RBP1","DCN" --> Quiescent stellate cells
# "EPCAM", "KRT19","CDH1" --> Epithelial Ductal cells
# "PTPRC" --> CD45 Immune system cells

#Define canonical fibroblast markers for PDAC
markers <- c("PTPRC")

# DotPlot to inspect which clusters are truly fibroblasts
DotPlot(annotated_obj, features = markers, assay = "RNA") +
  RotatedAxis() +
  labs(title = "Expression of Immune system Marker across Clusters", x = "Genes", y = "Clusters") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  


# SECTION 11 : ISOLATE FIBROBLASTS ----------------------------------------

# 1. Check the annotated object 
input <- readRDS("objects/annotated_seurat.rds")
selected_res <- "RNA_snn_res.0.2"
Idents(input) <- selected_res 
table(Idents(input))

print(dim(input))
colnames(input@meta.data)
unique(input$samples)
unique(input$condition)

# 2. Create fibroblasts object 

# 2.1. Define clusters (based on Resolution 0.2)
fibro_clusters_num <- c("2", "9")

# 2. Create Fibroblasts Object
fibro_obj <- subset(input, subset = RNA_snn_res.0.2 %in% fibro_clusters_num)
# 3. Check meta.data
colnames(fibro_obj@meta.data)

# 4. Plots
p3 <- plot_custom_umap(fibro_obj, group_by_var = "RNA_snn_res.0.2", plot_title = "Fibroblasts clusters")
p3

p4 <- plot_custom_umap(fibro_obj, group_by_var = "azimuth_labels", plot_title = "Fibroblasts cell types by Azimuth")
p4

p5 <- plot_custom_umap(fibro_obj, group_by_var = "singleR_labels", plot_title = "Fibroblasts cell types by SingleR")
p5

saveRDS(fibro_obj, file = "objects/raw_fibro.rds")
fibro_obj <- readRDS("objects/raw_fibro.rds")

# 5. Dimensions and cell number 
print(dim(fibro_obj)) # dimensions of object
table(Idents(fibro_obj)) # number of cells per cluster


# SECTION 12 : RE PREPROCESSING -------------------------------------------

# 1.Re-preprocessing
fibro_processed <- re_preprocess_fibroblasts(
  subset_obj = fibro_obj, 
  batch_col = "samples", 
  n_features = 2000
)

# 2. Plot the New Topology (Using #hex colors)
plot_condition <- DimPlot(fibro_processed, reduction = "umap", group.by = "condition", pt.size = 0.6) +
  labs(title = "Fibroblasts by Tissue Origin (Condition)", x = "UMAP 1", y = "UMAP 2") +
  scale_color_manual(values = c("PDAC" = "#DE2D26", "Adjacent" = "#3182BD")) + 
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
plot_condition

plot_samples <- DimPlot(fibro_processed, reduction = "umap", group.by = "samples", pt.size = 0.6) +
  labs(title = "Fibroblasts by Patient Sample (Batch Check)", x = "UMAP 1", y = "UMAP 2") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
plot_samples

# 3. Save (This is the object from which we will create the csv for Stage 2)
saveRDS(fibro_processed, file = "objects/processed_fibro.rds")
fibro_processed <- readRDS("objects/processed_fibro.rds")


# SECTION 13 : EXPORT THE CSV  -----------------------------------------------
fibro_processed <- readRDS("objects/processed_fibro.rds")
# 1. Number of cells and genes of re preproccesed object
cat("--- Object Dimensions ---\n")
cat("Number of Genes (Total in Assay):", nrow(fibro_processed), "\n")
cat("Number of Cells (Total):", ncol(fibro_processed), "\n")
cat("Number of Highly Variable Genes selected for ML:", length(VariableFeatures(fibro_processed)), "\n\n")

# 2. Number of cells per Tissue Origin (Condition)
cat("--- Target Distribution (Tissue Origin) ---\n")
print(table(Condition = fibro_processed$condition))

# 3. Export csv under results directory
ml_data <- export_fibroblasts_to_csv(fibro_processed, output_path = "results/fibroblasts_ml_input.csv")
# Κλήση της συνάρτησης για την εξαγωγή του ML dataset


# --- LAST CHECK OF FIBROBLASTS SUBSET ---
fibro_processed <- readRDS("objects/processed_fibro.rds")

# 1. Number of cells before subsetting
cat("Total cells in input object:", ncol(input), "\n")

# 2. Number of cells per cluster in the initial PDAC object 
cat("\n--- Cell counts per cluster in INPUT object ---\n")
print(table(input[[selected_res]]))

# 3. Number of cells AFTER isolating Fibroblasts clusters 
cat("\n--- Cell counts in your fibro_obj subset ---\n")
print(table(fibro_obj[[selected_res]]))

# 4. Number of cells per Condition in Fibroblasts subset
cat("\n--- Target distribution in fibro_processed ---\n")
print(table(Condition = fibro_processed$condition))


# CHECK PERCENTAGE OF TISSUE PER CLUSTER ----------------------------------

library(ggplot2)

# Converting the data into a data frame for ggplot
df_prop <- as.data.frame(percentages)
colnames(df_prop) <- c("Cluster", "Condition", "Percentage")

# Plot
ggplot(df_prop, aes(x = Cluster, y = Percentage, fill = Condition)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("PDAC" = "#DE2D26", "Adjacent" = "#3182BD")) + #  Same hex colors as UMAP
  labs(title = "Proportion of Condition per Cluster", 
       x = "Fibroblast Cluster", 
       y = "Percentage (%)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))


# 1. Absolute cell counts
counts <- table(Idents(fibro_processed), fibro_processed$condition)
print(counts)

# 2. Calculating percentages by cluster 
percentages <- prop.table(counts, margin = 1) * 100 # margin=1 : the sum of each row (i.e., each cluster) will be 100%
print(round(percentages, 2))