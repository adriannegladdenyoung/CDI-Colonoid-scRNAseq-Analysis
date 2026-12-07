# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# RNA velocity analysis — Mock colonoids
#
# Purpose:
#   Estimate RNA velocity in mock-treated colonoid cells using
#   velocyto loom files and project velocity vectors onto the
#   Harmony UMAP embedding used for downstream trajectory analysis.
#
# Inputs:
#   1. Integrated Seurat object containing metadata and UMAP embedding
#   2. Per-sample velocyto .loom files generated from Cell Ranger BAM files
#
# Outputs:
#   1. Mock-only Seurat object with spliced/unspliced assays and velocity results
#   2. RNA velocity plot projected onto umap.harmony
#   3. Barcode whitelists used for velocyto filtering
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(velocyto.R)
  library(Matrix)
  library(dplyr)
  library(stringr)
  library(tibble)
})

# ==========================================================
# 0) PATHS AND SETTINGS
# ==========================================================

SEURAT_RDS <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/exp3_exp4_4_15_25_timepoints_deca_hecto_kiloscript_Crypt_Axis_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_rpt_seurat_February2026_5.rds")

LOOM_BASE_DIR <- file.path(PROJECT_ROOT, "15hr/sra_data/velocyto_out")

OUT_DIR <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/RNA_velocity_mock")
BARCODE_OUT_DIR <- file.path(PROJECT_ROOT, "15hr/sra_data/velocyto_whitelists")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(BARCODE_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

COL_STATUS <- "Status"
COL_SAMPLE <- "colonoid_sample"
REDU_USE   <- "umap.harmony"

MOCK_SAMPLES <- c(
  "Mock_4h_1", "Mock_4h_2",
  "Mock_15h_1", "Mock_15h_2",
  "Mock_25h_1", "Mock_25h_2"
)

# Velocity parameters
VELOCITY_DELTAT <- 1
VELOCITY_KCELLS <- 25
VELOCITY_FIT_QUANTILE <- 0.02
VELOCITY_REDUCTION <- "pca"

# ==========================================================
# 1) LOAD SEURAT OBJECT
# ==========================================================

seu <- readRDS(SEURAT_RDS)

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- JoinLayers(seu)
}

DefaultAssay(seu) <- "RNA"

required_meta <- c(COL_STATUS, COL_SAMPLE)
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing required metadata columns: ", paste(missing_meta, collapse = ", "))
}

if (!REDU_USE %in% names(seu@reductions)) {
  stop("Reduction '", REDU_USE, "' not found. Available reductions: ",
       paste(names(seu@reductions), collapse = ", "))
}

# ==========================================================
# 2) EXPORT FILTERED BARCODES FOR VELOCYTO
# ==========================================================

# Seurat cell names include sample prefixes; velocyto requires 10x barcodes.
to_10x_barcode <- function(x) {
  sub("^.*_", "", x)
}

cells_by_sample <- split(colnames(seu), seu@meta.data[[COL_SAMPLE]])

for (sample_name in names(cells_by_sample)) {
  barcodes <- to_10x_barcode(cells_by_sample[[sample_name]])
  writeLines(barcodes, file.path(BARCODE_OUT_DIR, paste0(sample_name, "_barcodes.tsv")))
}

# Velocyto loom files were generated externally from Cell Ranger BAM files using
# velocyto with the matching barcode whitelist, repeat-mask GTF, and GENCODE GTF.
# Example command used per sample:
# velocyto run \
#   --bcfile <sample_barcodes.tsv> \
#   -o <sample_velocyto_output_dir> \
#   -m <hg38_repeat_mask.gtf> \
#   <possorted_genome_bam.bam> \
#   <gencode_annotation.gtf>

# ==========================================================
# 3) LOCATE VELOCYTO LOOM FILES
# ==========================================================

find_single_loom <- function(sample_id, base_dir) {
  sample_dir <- file.path(base_dir, sample_id)
  if (!dir.exists(sample_dir)) {
    stop("Sample loom folder does not exist: ", sample_dir)
  }
  looms <- list.files(sample_dir, pattern = "\\.loom$", full.names = TRUE)
  if (length(looms) == 0) {
    stop("No .loom files found in: ", sample_dir)
  }
  if (length(looms) > 1) {
    stop("Multiple .loom files found in ", sample_dir,
         ". Retain one loom file or specify manually:\n",
         paste(looms, collapse = "\n"))
  }
  looms[[1]]
}

loom_paths <- setNames(
  vapply(MOCK_SAMPLES, find_single_loom, FUN.VALUE = character(1), base_dir = LOOM_BASE_DIR),
  MOCK_SAMPLES
)

write.csv(
  data.frame(sample = names(loom_paths), loom_path = unname(loom_paths)),
  file.path(OUT_DIR, "RNA_velocity_mock_loom_paths.csv"),
  row.names = FALSE
)

# ==========================================================
# 4) SUBSET MOCK CELLS
# ==========================================================

cells_keep <- rownames(seu@meta.data)[
  as.character(seu@meta.data[[COL_STATUS]]) == "Mock" &
    as.character(seu@meta.data[[COL_SAMPLE]]) %in% MOCK_SAMPLES
]

if (length(cells_keep) == 0) {
  stop("No Mock cells found for requested samples.")
}

seu_mock <- subset(seu, cells = cells_keep)

# ==========================================================
# 5) READ LOOM FILES AND MATCH BARCODES TO SEURAT CELLS
# ==========================================================

extract_barcode <- function(x) {
  sub("^.*[_:-]", "", x)
}

spliced_list <- list()
unspliced_list <- list()
barcode_match_summary <- list()

for (sample_id in MOCK_SAMPLES) {
  message("Reading loom for ", sample_id)
  loom_data <- SeuratWrappers::ReadVelocity(file = loom_paths[[sample_id]], verbose = TRUE)
  
  if (!all(c("spliced", "unspliced") %in% names(loom_data))) {
    stop("Loom file for ", sample_id, " does not contain spliced and unspliced matrices.")
  }
  
  spliced <- loom_data$spliced
  unspliced <- loom_data$unspliced
  
  loom_barcodes <- colnames(spliced)
  seurat_cells <- rownames(seu_mock@meta.data)[
    as.character(seu_mock@meta.data[[COL_SAMPLE]]) == sample_id
  ]
  
  if (length(seurat_cells) == 0) {
    stop("No Seurat cells found for sample: ", sample_id)
  }
  
  seurat_barcodes <- extract_barcode(seurat_cells)
  match_idx <- match(loom_barcodes, seurat_barcodes)
  keep_cols <- which(!is.na(match_idx))
  
  if (length(keep_cols) == 0) {
    stop("No matching barcodes between loom and Seurat object for sample: ", sample_id)
  }
  
  spliced_mat <- spliced[, keep_cols, drop = FALSE]
  unspliced_mat <- unspliced[, keep_cols, drop = FALSE]
  
  colnames(spliced_mat) <- seurat_cells[match_idx[keep_cols]]
  colnames(unspliced_mat) <- seurat_cells[match_idx[keep_cols]]
  
  spliced_list[[sample_id]] <- spliced_mat
  unspliced_list[[sample_id]] <- unspliced_mat
  
  barcode_match_summary[[sample_id]] <- data.frame(
    sample = sample_id,
    n_seurat_cells = length(seurat_cells),
    n_loom_cells = length(loom_barcodes),
    n_matched_cells = length(keep_cols)
  )
}

barcode_match_summary <- bind_rows(barcode_match_summary)
write.csv(
  barcode_match_summary,
  file.path(OUT_DIR, "RNA_velocity_mock_barcode_match_summary.csv"),
  row.names = FALSE
)

# Combine velocity matrices across samples.
spliced_all <- do.call(Matrix::cBind, spliced_list)
unspliced_all <- do.call(Matrix::cBind, unspliced_list)

common_cells <- intersect(colnames(seu_mock), colnames(spliced_all))
if (length(common_cells) == 0) {
  stop("No common cells between Seurat object and velocity matrices.")
}

seu_mock <- subset(seu_mock, cells = common_cells)
spliced_all <- spliced_all[, common_cells, drop = FALSE]
unspliced_all <- unspliced_all[, common_cells, drop = FALSE]

common_genes <- intersect(rownames(seu_mock[["RNA"]]), rownames(spliced_all))
if (length(common_genes) < 5000) {
  warning("Only ", length(common_genes), " genes overlap between Seurat RNA assay and loom matrices.")
}

spliced_all <- spliced_all[common_genes, , drop = FALSE]
unspliced_all <- unspliced_all[common_genes, , drop = FALSE]

seu_mock[["spliced"]] <- CreateAssayObject(counts = spliced_all)
seu_mock[["unspliced"]] <- CreateAssayObject(counts = unspliced_all)

# ==========================================================
# 6) RUN RNA VELOCITY
# ==========================================================

DefaultAssay(seu_mock) <- "RNA"

if (length(VariableFeatures(seu_mock)) < 200) {
  seu_mock <- FindVariableFeatures(
    seu_mock,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
}

if (!"pca" %in% names(seu_mock@reductions)) {
  seu_mock <- ScaleData(seu_mock, features = VariableFeatures(seu_mock), verbose = FALSE)
  seu_mock <- RunPCA(seu_mock, features = VariableFeatures(seu_mock), verbose = FALSE)
}

seu_mock <- SeuratWrappers::RunVelocity(
  object = seu_mock,
  deltaT = VELOCITY_DELTAT,
  kCells = VELOCITY_KCELLS,
  fit.quantile = VELOCITY_FIT_QUANTILE,
  reduction = VELOCITY_REDUCTION
)

# ==========================================================
# 7) PLOT VELOCITY ON HARMONY UMAP
# ==========================================================

if ("VelocityPlot" %in% getNamespaceExports("SeuratWrappers")) {
  p_velocity <- SeuratWrappers::VelocityPlot(
    object = seu_mock,
    reduction = REDU_USE,
    n = 200,
    point.size = 0.25,
    arrow.scale = 1
  )
  
  ggsave(
    file.path(OUT_DIR, "RNA_velocity_Mock_umap_harmony.pdf"),
    p_velocity,
    width = 6.5,
    height = 6,
    units = "in",
    useDingbats = FALSE
  )
  
  ggsave(
    file.path(OUT_DIR, "RNA_velocity_Mock_umap_harmony.png"),
    p_velocity,
    width = 6.5,
    height = 6,
    units = "in",
    dpi = 600,
    bg = "white"
  )
} else {
  emb <- Embeddings(seu_mock, REDU_USE)
  rv <- seu_mock@tools$RunVelocity
  
  if (is.null(rv)) {
    stop("No RunVelocity result found in seu_mock@tools.")
  }
  
  vel_emb <- NULL
  if (!is.null(rv$velocity.umap) && nrow(rv$velocity.umap) == nrow(emb)) {
    vel_emb <- rv$velocity.umap
  }
  if (is.null(vel_emb) && !is.null(rv$velocity.embedding) && nrow(rv$velocity.embedding) == nrow(emb)) {
    vel_emb <- rv$velocity.embedding
  }
  if (is.null(vel_emb)) {
    stop("Could not identify embedding-projected velocity matrix in RunVelocity output.")
  }
  
  pdf(file.path(OUT_DIR, "RNA_velocity_Mock_umap_harmony.pdf"), width = 6.5, height = 6)
  velocyto.R::show.velocity.on.embedding.cor(
    emb = emb,
    vel = vel_emb,
    n = 200,
    scale = "sqrt",
    cell.colors = rep("grey70", nrow(emb)),
    cex = 0.4,
    arrow.scale = 1,
    show.grid.flow = TRUE,
    min.grid.cell.mass = 0.5,
    grid.n = 40,
    do.par = FALSE
  )
  title("RNA velocity streamlines (Mock)")
  dev.off()
}

# ==========================================================
# 8) SAVE OBJECT AND QC SUMMARY
# ==========================================================

qc_summary <- data.frame(
  n_cells = ncol(seu_mock),
  n_genes_spliced = nrow(seu_mock[["spliced"]]),
  n_genes_unspliced = nrow(seu_mock[["unspliced"]]),
  reductions = paste(names(seu_mock@reductions), collapse = ";"),
  tools = paste(names(seu_mock@tools), collapse = ";")
)

write.csv(
  qc_summary,
  file.path(OUT_DIR, "RNA_velocity_Mock_QC_summary.csv"),
  row.names = FALSE
)

saveRDS(
  seu_mock,
  file.path(OUT_DIR, "seu_Mock_RNA_velocity.rds")
)

message("RNA velocity analysis complete. Outputs saved to: ", OUT_DIR)
