# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# Build integrated Seurat object and assign cell type labels
# Early host epithelial response to CDI
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(SingleR)
  library(SingleCellExperiment)
  library(sctransform)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(UCell)
  library(BiocParallel)
})

options(future.globals.maxSize = 3e9)

############################################################
# 0. User-defined paths
############################################################

# Directory for output Seurat objects
OUTDIR <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# Smillie epithelial reference objects
SMILLIE_INFLAMED_REF <- file.path(PROJECT_ROOT, "References_celltype_annotation/Smillie_reference/smillie_inflamed_subset.rds")
SMILLIE_ALL_REF      <- file.path(PROJECT_ROOT, "References_celltype_annotation/Smillie_reference/Smillie_all_reference.rds")

# 10x raw_feature_bc_matrix directories
sample_info <- tibble::tribble(
  ~orig.ident,      ~data_dir,
  "Ctl_4h_exp3",   file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp3_1_Ctl_4h_counts/outs/raw_feature_bc_matrix"),
  "Ctl_15h_exp3",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp3_1_Ctl_15h_counts/outs/raw_feature_bc_matrix"),
  "Ctl_25h_exp3",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp3_1_Ctl_25h_counts/outs/raw_feature_bc_matrix"),
  "UK1_4h_exp3",   file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp3_1_UK1_4h_counts/outs/raw_feature_bc_matrix"),
  "UK1_15h_exp3",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp3_1_UK1_15h_counts/outs/raw_feature_bc_matrix"),
  "UK1_25h_exp3",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp3_1_UK1_25h_counts/outs/raw_feature_bc_matrix"),
  "Ctl_4h_exp4",   file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp4_Ctl_4h_counts/outs/raw_feature_bc_matrix"),
  "Ctl_15h_exp4",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp4_Ctl_15h_counts/outs/raw_feature_bc_matrix"),
  "Ctl_25h_exp4",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp4_Ctl_25h_counts/outs/raw_feature_bc_matrix"),
  "UK1_4h_exp4",   file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp4_UK1_4h_counts/outs/raw_feature_bc_matrix"),
  "UK1_15h_exp4",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp4_UK1_15h_counts/outs/raw_feature_bc_matrix"),
  "UK1_25h_exp4",  file.path(PROJECT_ROOT, "15hr/sra_data/fastq_files/Exp4_UK1_25h_counts/outs/raw_feature_bc_matrix")
)

############################################################
# 1. Load 10x matrices, filter cells, and SCTransform each sample
############################################################

make_seurat_sample <- function(orig_id, data_dir, min_features = 76) {
  message("Reading sample: ", orig_id)
  counts <- Read10X(data.dir = data_dir)
  obj <- CreateSeuratObject(counts = counts, project = orig_id)
  obj <- RenameCells(obj, add.cell.id = orig_id)
  obj <- subset(obj, subset = nFeature_RNA >= min_features)
  obj <- SCTransform(
    obj,
    variable.features.n = NULL,
    variable.features.rv.th = 1.3,
    ncells = 400000,
    verbose = FALSE
  )
  DefaultAssay(obj) <- "SCT"
  obj
}

sample_objects <- setNames(
  lapply(seq_len(nrow(sample_info)), function(i) {
    make_seurat_sample(sample_info$orig.ident[i], sample_info$data_dir[i])
  }),
  sample_info$orig.ident
)

# Optional: save individual filtered/SCT-normalized sample objects
invisible(lapply(names(sample_objects), function(nm) {
  saveRDS(sample_objects[[nm]], file.path(OUTDIR, paste0(nm, "_filtered_SCT_seurat.rds")))
}))

############################################################
# 2. Merge samples and add corrected sample metadata
############################################################

merged_seurat <- merge(
  x = sample_objects[[1]],
  y = sample_objects[-1],
  project = "CDI_host_response"
)

# Add corrected sample labels.
# NOTE: Two 25 h samples were relabeled because sample identities were swapped:
#   Ctl_25h_exp4  -> CDI_25h_1
#   UK1_25h_exp4  -> Mock_25h_1
sample_label_map <- c(
  "Ctl_4h_exp4"  = "Mock_4h_1",
  "Ctl_4h_exp3"  = "Mock_4h_2",
  "Ctl_15h_exp4" = "Mock_15h_1",
  "Ctl_15h_exp3" = "Mock_15h_2",
  "Ctl_25h_exp4" = "CDI_25h_1",
  "Ctl_25h_exp3" = "Mock_25h_2",
  "UK1_4h_exp4"  = "CDI_4h_1",
  "UK1_4h_exp3"  = "CDI_4h_2",
  "UK1_15h_exp4" = "CDI_15h_1",
  "UK1_15h_exp3" = "CDI_15h_2",
  "UK1_25h_exp4" = "Mock_25h_1",
  "UK1_25h_exp3" = "CDI_25h_2"
)

merged_seurat$colonoid_sample <- unname(sample_label_map[as.character(merged_seurat$orig.ident)])
merged_seurat$colonoid_sample <- factor(
  merged_seurat$colonoid_sample,
  levels = c(
    "Mock_4h_1", "Mock_4h_2", "CDI_4h_1", "CDI_4h_2",
    "Mock_15h_1", "Mock_15h_2", "CDI_15h_1", "CDI_15h_2",
    "Mock_25h_1", "Mock_25h_2", "CDI_25h_1", "CDI_25h_2"
  )
)

merged_seurat$Status <- ifelse(grepl("^Mock", merged_seurat$colonoid_sample), "Mock", "CDI")
merged_seurat$Status <- factor(merged_seurat$Status, levels = c("Mock", "CDI"))

merged_seurat$timepoint <- case_when(
  grepl("_4h_",  merged_seurat$colonoid_sample) ~ "4h",
  grepl("_15h_", merged_seurat$colonoid_sample) ~ "15h",
  grepl("_25h_", merged_seurat$colonoid_sample) ~ "25h",
  TRUE ~ NA_character_
)
merged_seurat$timepoint <- factor(merged_seurat$timepoint, levels = c("4h", "15h", "25h"))

merged_seurat$Replicate <- case_when(
  grepl("_1$", merged_seurat$colonoid_sample) ~ "Replicate 1",
  grepl("_2$", merged_seurat$colonoid_sample) ~ "Replicate 2",
  TRUE ~ NA_character_
)
merged_seurat$Replicate <- factor(merged_seurat$Replicate, levels = c("Replicate 1", "Replicate 2"))

merged_seurat$timepoint_status <- factor(
  paste(merged_seurat$timepoint, merged_seurat$Status, sep = "_"),
  levels = c("4h_Mock", "4h_CDI", "15h_Mock", "15h_CDI", "25h_Mock", "25h_CDI")
)

merged_seurat$mitoRatio <- PercentageFeatureSet(merged_seurat, pattern = "^MT-") / 100
merged_seurat$percent.mt <- PercentageFeatureSet(merged_seurat, pattern = "^MT-")

merged_seurat$detected_genes <- case_when(
  merged_seurat$nFeature_RNA < 100 ~ "Decascript",
  merged_seurat$nFeature_RNA >= 100 & merged_seurat$nFeature_RNA < 1000 ~ "Hectoscript",
  merged_seurat$nFeature_RNA >= 1000 ~ "Kiloscript",
  TRUE ~ "Other"
)
merged_seurat$detected_genes <- factor(
  merged_seurat$detected_genes,
  levels = c("Decascript", "Hectoscript", "Kiloscript", "Other")
)

############################################################
# 3. Normalize RNA assay, PCA, Harmony integration, clustering, UMAP
############################################################

DefaultAssay(merged_seurat) <- "RNA"

# Seurat v5 layer handling: split RNA assay by corrected sample identity before integration
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  merged_seurat <- JoinLayers(merged_seurat)
}
merged_seurat[["RNA"]] <- split(merged_seurat[["RNA"]], f = merged_seurat$colonoid_sample)

merged_seurat <- NormalizeData(merged_seurat, verbose = FALSE)
merged_seurat <- FindVariableFeatures(merged_seurat, verbose = FALSE)
merged_seurat <- ScaleData(merged_seurat, verbose = FALSE)
merged_seurat <- RunPCA(merged_seurat, npcs = 30, verbose = FALSE)

seurat_integrated <- IntegrateLayers(
  object = merged_seurat,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  normalization.method = "SCT",
  verbose = FALSE
)

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seurat_integrated <- JoinLayers(seurat_integrated)
}

seurat_integrated <- FindNeighbors(seurat_integrated, dims = 1:10, reduction = "harmony")
seurat_integrated <- FindClusters(
  seurat_integrated,
  graph.name = "RNA_snn",
  resolution = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2)
)
seurat_integrated <- RunUMAP(
  seurat_integrated,
  reduction = "harmony",
  dims = 1:10,
  reduction.name = "umap.harmony"
)

saveRDS(
  seurat_integrated,
  file.path(OUTDIR, "CDI_host_response_Harmony_integrated_clustered_seurat.rds")
)

############################################################
# 4. SingleR annotation using Smillie epithelial references
############################################################

DefaultAssay(seurat_integrated) <- "RNA"

# Inflamed IBD reference used for epithelial subtype labels
smillie_inflamed <- readRDS(SMILLIE_INFLAMED_REF)
DefaultAssay(smillie_inflamed) <- "RNA"
Idents(smillie_inflamed) <- "Cluster"

singler_inflamed <- SingleR(
  test = as.SingleCellExperiment(seurat_integrated),
  ref = as.SingleCellExperiment(smillie_inflamed),
  labels = smillie_inflamed@meta.data$Cluster
)

saveRDS(
  singler_inflamed,
  file.path(OUTDIR, "SingleR_Smillie_inflamed_results.rds")
)

seurat_integrated <- AddMetaData(
  seurat_integrated,
  metadata = singler_inflamed$pruned.labels,
  col.name = "Smillie_inflamed_singler.labels"
)

# Combined healthy/non-inflamed/inflamed reference used to classify reference context
smillie_all <- readRDS(SMILLIE_ALL_REF)
DefaultAssay(smillie_all) <- "RNA"
Idents(smillie_all) <- "Health_Cluster"

singler_all <- SingleR(
  test = as.SingleCellExperiment(seurat_integrated),
  ref = as.SingleCellExperiment(smillie_all),
  labels = smillie_all@meta.data$Health_Cluster
)

saveRDS(
  singler_all,
  file.path(OUTDIR, "SingleR_Smillie_all_results.rds")
)

seurat_integrated <- AddMetaData(
  seurat_integrated,
  metadata = singler_all$pruned.labels,
  col.name = "Smillie_all_singler.labels"
)

############################################################
# 5. Curate annotation labels used in downstream figures
############################################################

seurat_integrated$Smillie_Label_Health_IBD <- case_when(
  grepl("Healthy",      seurat_integrated$Smillie_all_singler.labels) ~ "Healthy",
  grepl("Non-inflamed", seurat_integrated$Smillie_all_singler.labels) ~ "Non-inflamed IBD",
  grepl("Inflamed",     seurat_integrated$Smillie_all_singler.labels) ~ "Inflamed IBD",
  TRUE ~ "Not Labeled"
)
seurat_integrated$Smillie_Label_Health_IBD <- factor(
  seurat_integrated$Smillie_Label_Health_IBD,
  levels = c("Healthy", "Non-inflamed IBD", "Inflamed IBD", "Not Labeled")
)

seurat_integrated$inflamed_celltype <- case_when(
  grepl("Immature Enterocytes 2", seurat_integrated$Smillie_inflamed_singler.labels) ~ "Immature Colonocyte 2",
  grepl("Immature Enterocytes 1", seurat_integrated$Smillie_inflamed_singler.labels) ~ "Immature Colonocyte 1",
  grepl("Progenitor",             seurat_integrated$Smillie_inflamed_singler.labels) ~ "Colonocyte Progenitor",
  grepl("Best4",                  seurat_integrated$Smillie_inflamed_singler.labels) ~ "BEST4+ Colonocyte",
  grepl("Cycling TA",             seurat_integrated$Smillie_inflamed_singler.labels) ~ "Cycling TA",
  grepl("Enteroendocrine",        seurat_integrated$Smillie_inflamed_singler.labels) ~ "Enteroendocrine",
  grepl("Immature Goblet",        seurat_integrated$Smillie_inflamed_singler.labels) ~ "Immature Goblet",
  grepl("Goblet",                 seurat_integrated$Smillie_inflamed_singler.labels) ~ "Goblet",
  grepl("M cells",                seurat_integrated$Smillie_inflamed_singler.labels) ~ "Microfold",
  grepl("Enterocytes",            seurat_integrated$Smillie_inflamed_singler.labels) ~ "Colonocyte",
  grepl("Secretory TA",           seurat_integrated$Smillie_inflamed_singler.labels) ~ "Secretory TA",
  grepl("TA 1",                   seurat_integrated$Smillie_inflamed_singler.labels) ~ "TA 1",
  grepl("TA 2",                   seurat_integrated$Smillie_inflamed_singler.labels) ~ "TA 2",
  grepl("Stem",                   seurat_integrated$Smillie_inflamed_singler.labels) ~ "Stem",
  grepl("Tuft",                   seurat_integrated$Smillie_inflamed_singler.labels) ~ "Tuft",
  TRUE ~ "Other"
)

seurat_integrated$inflamed_celltype <- factor(
  seurat_integrated$inflamed_celltype,
  levels = c(
    "Colonocyte", "Immature Colonocyte 2", "Immature Colonocyte 1",
    "Goblet", "Colonocyte Progenitor", "BEST4+ Colonocyte",
    "Immature Goblet", "Microfold", "Tuft", "Secretory TA",
    "Stem", "Cycling TA", "TA 2", "TA 1", "Enteroendocrine", "Other"
  )
)

seurat_integrated$celltype_timepoint_status <- paste(
  seurat_integrated$inflamed_celltype,
  seurat_integrated$timepoint_status,
  sep = "_"
)

seurat_integrated$sample_detected_genes <- paste(
  seurat_integrated$colonoid_sample,
  seurat_integrated$detected_genes,
  sep = "_"
)

############################################################
# 6. Add final cluster-state labels used for trajectory figures
############################################################

# Resolution 0.4 cluster-to-state mapping used in final figure set
cluster_state_map <- c(
  "0" = "Tuft-associated low-transcript state",
  "7" = "M-like intermediate",
  "6" = "Regenerative progenitor (stem/TA)",
  "4" = "Secretory-leaning transition",
  "5" = "Mature colonocyte (high transcript)",
  "1" = "Colonocyte-biased state I",
  "2" = "Colonocyte-biased state II",
  "3" = "Colonocyte-biased state III"
)

state_levels_full <- c(
  "Regenerative progenitor (stem/TA)",
  "M-like intermediate",
  "Secretory-leaning transition",
  "Colonocyte-biased state I",
  "Colonocyte-biased state II",
  "Colonocyte-biased state III",
  "Mature colonocyte (high transcript)",
  "Tuft-associated low-transcript state"
)

seurat_integrated$cluster_state <- unname(
  cluster_state_map[as.character(seurat_integrated$RNA_snn_res.0.4)]
)
seurat_integrated$cluster_state <- factor(seurat_integrated$cluster_state, levels = state_levels_full)

label_map_fig <- c(
  "Regenerative progenitor (stem/TA)"    = "Reg Prog",
  "M-like intermediate"                  = "M-like",
  "Secretory-leaning transition"         = "Secretory",
  "Colonocyte-biased state I"            = "Col I",
  "Colonocyte-biased state II"           = "Col II",
  "Colonocyte-biased state III"          = "Col III",
  "Mature colonocyte (high transcript)"  = "Mature Col",
  "Tuft-associated low-transcript state" = "Tuft-like"
)

seurat_integrated$cluster_state_fig3 <- factor(
  unname(label_map_fig[as.character(seurat_integrated$cluster_state)]),
  levels = c("Reg Prog", "M-like", "Secretory", "Col I", "Col II", "Col III", "Mature Col", "Tuft-like")
)

############################################################
# 7. Add crypt-axis UCell score
############################################################

crypt_axis <- list(c(
  "SELENOP", "CEACAM7", "PLAC8", "CEACAM1", "TSPAN1",
  "CEACAM5", "CEACAM6", "IFI27", "DHRS9", "KRT20",
  "PKIB", "HPGD", "LYPD8", "RHOC"
))

seurat_integrated <- AddModuleScore_UCell(
  seurat_integrated,
  features = crypt_axis,
  name = "crypt_axis",
  maxRank = 500,
  BPPARAM = BiocParallel::SerialParam()
)

############################################################
# 8. Save final object and session information
############################################################

FINAL_RDS <- file.path(
  OUTDIR,
  "CDI_host_response_final_integrated_annotated_seurat.rds"
)

saveRDS(seurat_integrated, FINAL_RDS)

writeLines(capture.output(sessionInfo()), file.path(OUTDIR, "sessionInfo_build_integrated_object.txt"))

message("Saved final integrated annotated object: ", FINAL_RDS)
message("Done.")
