# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# CytoTRACE2 analysis for CDI host response scRNA-seq
# Runs CytoTRACE2 separately by replicate, then merges,
# re-integrates with Harmony, reclusters, and generates UMAP.
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(CytoTRACE2)
  library(dplyr)
  library(stringr)
})

# ==========================================================
# 0) INPUTS / OUTPUTS
# ==========================================================

INPUT_RDS <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/exp3_exp4_4_15_25_timepoints_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_seurat_27December2025.rds")

OUT_DIR <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_REP1_RDS <- file.path(
  OUT_DIR,
  "exp3_exp4_4_15_25_timepoints_Rep_1_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_seurat_27December2025.rds"
)

OUT_REP2_RDS <- file.path(
  OUT_DIR,
  "exp3_exp4_4_15_25_timepoints_Rep_2_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_seurat_27December2025.rds"
)

OUT_MERGED_RDS <- file.path(
  OUT_DIR,
  "exp3_exp4_4_15_25_timepoints_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_rpt_seurat_27December2025.rds"
)

# ==========================================================
# 1) SETTINGS
# ==========================================================

COL_REPLICATE <- "Replicate"
COL_SAMPLE    <- "colonoid_sample"

CYTOTRACE_SPECIES <- "human"
CYTOTRACE_SEED <- 123
CYTOTRACE_BATCH_SIZE <- 10000
CYTOTRACE_SMOOTH_BATCH_SIZE <- 1000

HARMONY_DIMS <- 1:10
HARMONY_THETA <- 3
N_PCS <- 50

CLUSTER_RESOLUTIONS <- c(
  0.1, 0.2, 0.3, 0.4, 0.5,
  0.6, 0.7, 0.8, 0.9, 1.0, 1.2
)

# ==========================================================
# 2) LOAD SEURAT OBJECT
# ==========================================================

seu <- readRDS(INPUT_RDS)

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- JoinLayers(seu)
}

DefaultAssay(seu) <- "RNA"

required_cols <- c(COL_REPLICATE, COL_SAMPLE)
missing_cols <- setdiff(required_cols, colnames(seu@meta.data))
if (length(missing_cols) > 0) {
  stop("Missing required metadata column(s): ", paste(missing_cols, collapse = ", "))
}

# ==========================================================
# 3) SPLIT BY REPLICATE
# ==========================================================

Idents(seu) <- COL_REPLICATE

seu_rep1 <- subset(seu, idents = "Replicate 1")
seu_rep2 <- subset(seu, idents = "Replicate 2")

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu_rep1 <- JoinLayers(seu_rep1)
  seu_rep2 <- JoinLayers(seu_rep2)
}

# ==========================================================
# 4) RUN CYTOTRACE2 SEPARATELY BY REPLICATE
# ==========================================================

seu_rep1 <- cytotrace2(
  seu_rep1,
  species = CYTOTRACE_SPECIES,
  is_seurat = TRUE,
  batch_size = CYTOTRACE_BATCH_SIZE,
  smooth_batch_size = CYTOTRACE_SMOOTH_BATCH_SIZE,
  parallelize_models = TRUE,
  parallelize_smoothing = TRUE,
  ncores = NULL,
  seed = CYTOTRACE_SEED
)

seu_rep2 <- cytotrace2(
  seu_rep2,
  species = CYTOTRACE_SPECIES,
  is_seurat = TRUE,
  batch_size = CYTOTRACE_BATCH_SIZE,
  smooth_batch_size = CYTOTRACE_SMOOTH_BATCH_SIZE,
  parallelize_models = TRUE,
  parallelize_smoothing = TRUE,
  ncores = NULL,
  seed = CYTOTRACE_SEED
)

saveRDS(seu_rep1, OUT_REP1_RDS)
saveRDS(seu_rep2, OUT_REP2_RDS)

# ==========================================================
# 5) MERGE REPLICATES AFTER CYTOTRACE2 SCORING
# ==========================================================

merged_seu <- merge(
  x = seu_rep1,
  y = list(seu_rep2)
)

DefaultAssay(merged_seu) <- "RNA"

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  merged_seu[["RNA"]] <- JoinLayers(merged_seu[["RNA"]])
}

# Split RNA assay layers by sample before normalization/integration
merged_seu[["RNA"]] <- split(
  merged_seu[["RNA"]],
  f = merged_seu@meta.data[[COL_SAMPLE]]
)

# ==========================================================
# 6) RE-NORMALIZE, RE-INTEGRATE WITH HARMONY, CLUSTER, UMAP
# ==========================================================

merged_seu <- NormalizeData(merged_seu)
merged_seu <- FindVariableFeatures(merged_seu)
merged_seu <- ScaleData(merged_seu)
merged_seu <- RunPCA(merged_seu, npcs = N_PCS)

merged_seu <- IntegrateLayers(
  object = merged_seu,
  method = HarmonyIntegration,
  orig.reduction = "pca",
  new.reduction = "harmony",
  normalization.method = "SCT",
  theta = HARMONY_THETA,
  verbose = TRUE
)

merged_seu <- FindNeighbors(
  merged_seu,
  dims = HARMONY_DIMS,
  reduction = "harmony"
)

merged_seu <- FindClusters(
  merged_seu,
  graph.name = "RNA_snn",
  resolution = CLUSTER_RESOLUTIONS
)

merged_seu <- RunUMAP(
  merged_seu,
  reduction = "harmony",
  dims = HARMONY_DIMS,
  reduction.name = "umap.harmony"
)

# ==========================================================
# 7) SAVE FINAL OBJECT
# ==========================================================

saveRDS(merged_seu, OUT_MERGED_RDS)

message("CytoTRACE2 analysis complete.")
message("Replicate 1 object: ", OUT_REP1_RDS)
message("Replicate 2 object: ", OUT_REP2_RDS)
message("Merged/reintegrated object: ", OUT_MERGED_RDS)

# ==========================================================
# 8) OPTIONAL SESSION INFO FOR REPRODUCIBILITY
# ==========================================================

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "CytoTRACE2_sessionInfo.txt")
)
