# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# Figure 3 and Figure S3
# Early host epithelial response to CDI
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratWrappers)
  library(SingleCellExperiment)
  library(slingshot)
  library(S4Vectors)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(cowplot)
  library(viridis)
  library(purrr)
  library(grid)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

############################################################
# 0. Paths and global settings
############################################################

RDS_PATH <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/exp3_exp4_4_15_25_timepoints_deca_hecto_kiloscript_Crypt_Axis_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_rpt_seurat_February2026_5.rds")

OUTDIR_FIG3 <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/Figure3")
OUTDIR_S3   <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/Figure_S3")
dir.create(OUTDIR_FIG3, showWarnings = FALSE, recursive = TRUE)
dir.create(OUTDIR_S3,   showWarnings = FALSE, recursive = TRUE)

COL_CLUSTER    <- "RNA_snn_res.0.4"
COL_STATE_FULL <- "cluster_state"
COL_STATE_FIG3 <- "cluster_state_fig3"
COL_STATUS     <- "Status"
COL_TIME       <- "timepoint"
COL_SAMPLE     <- "colonoid_sample"
COL_CYTO       <- "CytoTRACE2_Score"
COL_CRYPT      <- "signature_1crypt_axis"
REDU_USE       <- "umap.harmony"

TIME_LEVELS   <- c("4h", "15h", "25h")
STATUS_LEVELS <- c("Mock", "CDI")

ROOT_FIG3 <- "Col I"
ROOTS_S3  <- c("Col I", "Col III", "Reg Prog")

GENES_F <- c("CXCL8", "TNF", "IL1B", "IL15", "CCL20")

############################################################
# 1. Load object and define Figure 3 cluster-state labels
############################################################

seu <- readRDS(RDS_PATH)
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- JoinLayers(seu)
}
DefaultAssay(seu) <- "RNA"

final_map <- c(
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

if (!COL_STATE_FULL %in% colnames(seu@meta.data)) {
  cl <- as.character(seu@meta.data[[COL_CLUSTER]])
  cluster_state_vec <- final_map[cl]
  names(cluster_state_vec) <- rownames(seu@meta.data)
  seu <- AddMetaData(seu, metadata = cluster_state_vec, col.name = COL_STATE_FULL)
}

seu@meta.data[[COL_STATE_FULL]] <- factor(
  as.character(seu@meta.data[[COL_STATE_FULL]]),
  levels = state_levels_full
)

label_map_fig3 <- c(
  "Regenerative progenitor (stem/TA)"    = "Reg Prog",
  "M-like intermediate"                  = "M-like",
  "Secretory-leaning transition"         = "Secretory",
  "Colonocyte-biased state I"            = "Col I",
  "Colonocyte-biased state II"           = "Col II",
  "Colonocyte-biased state III"          = "Col III",
  "Mature colonocyte (high transcript)"  = "Mature Col",
  "Tuft-associated low-transcript state" = "Tuft-like"
)

state_order_fig3 <- c(
  "Reg Prog", "M-like", "Secretory",
  "Col I", "Col II", "Col III",
  "Mature Col", "Tuft-like"
)

seu@meta.data[[COL_STATE_FIG3]] <- factor(
  unname(label_map_fig3[as.character(seu@meta.data[[COL_STATE_FULL]])]),
  levels = state_order_fig3
)

seu@meta.data[[COL_STATUS]] <- factor(as.character(seu@meta.data[[COL_STATUS]]), levels = STATUS_LEVELS)
seu@meta.data[[COL_TIME]]   <- factor(as.character(seu@meta.data[[COL_TIME]]),   levels = TIME_LEVELS)
Idents(seu) <- COL_STATE_FIG3

pal_state <- c(
  "Reg Prog"   = "#3B6EA8",
  "M-like"     = "#2E7D32",
  "Secretory"  = "#9A9A9A",
  "Col I"      = "#D8B365",
  "Col II"     = "#C9973F",
  "Col III"    = "#B07D2C",
  "Mature Col" = "#A7CAE7",
  "Tuft-like"  = "#9B4AA0"
)

pal_status <- c(
  "Mock" = "grey78",
  "CDI"  = "#330066"
)

if (!REDU_USE %in% names(seu@reductions)) stop("Reduction not found: ", REDU_USE)
if (!COL_CRYPT %in% colnames(seu@meta.data)) stop("Crypt-axis column not found: ", COL_CRYPT)
if (!COL_CYTO %in% colnames(seu@meta.data))  stop("CytoTRACE2 column not found: ", COL_CYTO)

umap_mat <- Embeddings(seu, REDU_USE)[, 1:2, drop = FALSE]

df_meta <- seu@meta.data %>%
  rownames_to_column("cell") %>%
  mutate(
    cluster_state_full = factor(as.character(.data[[COL_STATE_FULL]]), levels = state_levels_full),
    cluster_state_fig3 = factor(as.character(.data[[COL_STATE_FIG3]]), levels = state_order_fig3),
    Status             = factor(as.character(.data[[COL_STATUS]]), levels = STATUS_LEVELS),
    timepoint          = factor(as.character(.data[[COL_TIME]]), levels = TIME_LEVELS),
    colonoid_sample    = as.character(.data[[COL_SAMPLE]]),
    CytoTRACE2_Score   = suppressWarnings(as.numeric(.data[[COL_CYTO]])),
    crypt_axis         = suppressWarnings(as.numeric(.data[[COL_CRYPT]]))
  ) %>%
  bind_cols(as.data.frame(umap_mat) %>% setNames(c("UMAP_1", "UMAP_2")))

xlims <- range(df_meta$UMAP_1, na.rm = TRUE)
ylims <- range(df_meta$UMAP_2, na.rm = TRUE)

############################################################
# 2. Shared themes and helpers
############################################################

FS_STRIP   <- 22
FS_LEGEND  <- 22
FS_AXIS    <- 22
FS_AXISTXT <- 22
FS_TITLE   <- 22

scale01 <- function(x) {
  rng <- range(x[is.finite(x)], na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) return(rep(NA_real_, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

theme_umap <- function(base_size = 11) {
  theme_void(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black"),
      legend.title = element_blank(),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.35),
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    )
}

theme_fig <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black"),
      axis.title = element_text(face = "bold", color = "black"),
      axis.text = element_text(color = "black"),
      legend.title = element_text(face = "bold"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 0.35),
      plot.margin = margin(5.5, 5.5, 5.5, 5.5)
    )
}

############################################################
# Figure 3A. Cluster-state UMAP by condition and timepoint
############################################################

p3A <- ggplot(df_meta, aes(UMAP_1, UMAP_2, color = cluster_state_fig3)) +
  geom_point(size = 0.18, alpha = 0.90, stroke = 0) +
  facet_grid(Status ~ timepoint) +
  scale_color_manual(values = pal_state, drop = FALSE) +
  coord_equal(xlim = xlims, ylim = ylims, expand = FALSE) +
  labs(color = NULL) +
  theme_umap(base_size = 18) +
  theme(
    strip.text = element_text(size = 18, face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.key.size = unit(0.28, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 3, alpha = 1)))

############################################################
# Slingshot helper for Figure 3B/C and Figure S3B
############################################################

run_mock_slingshot <- function(seu_obj, root_state) {
  seu_mock <- subset(seu_obj, subset = Status == "Mock")
  counts_mat_mock <- Seurat::GetAssayData(seu_mock, assay = DefaultAssay(seu_mock), layer = "counts")
  sce_mock <- SingleCellExperiment(
    assays = list(counts = counts_mat_mock),
    colData = S4Vectors::DataFrame(seu_mock@meta.data)
  )
  reducedDims(sce_mock)$UMAP <- as.matrix(Embeddings(seu_mock, REDU_USE)[, 1:2])
  colData(sce_mock)$cluster_state_fig3 <- factor(
    as.character(seu_mock@meta.data[[COL_STATE_FIG3]]),
    levels = state_order_fig3
  )
  stopifnot(root_state %in% levels(colData(sce_mock)$cluster_state_fig3))
  sce_mock <- slingshot(
    sce_mock,
    clusterLabels = "cluster_state_fig3",
    reducedDim = "UMAP",
    start.clus = root_state,
    shrink = 0.10,
    reweight = TRUE,
    stretch = 2
  )
  list(
    seu_mock = seu_mock,
    sce_mock = sce_mock,
    pt = slingPseudotime(sce_mock, na = TRUE),
    curves = slingCurves(sce_mock),
    lineages = slingLineages(sce_mock)
  )
}

main_sling <- run_mock_slingshot(seu, ROOT_FIG3)
pt <- main_sling$pt
if (is.null(dim(pt))) stop("Slingshot did not return a pseudotime matrix.")
lineage_names <- colnames(pt)
if (is.null(lineage_names)) {
  lineage_names <- paste0("Lineage", seq_len(ncol(pt)))
  colnames(pt) <- lineage_names
}

pt_scaled <- apply(pt, 2, scale01)
pt_scaled <- as.data.frame(pt_scaled)
pt_scaled$cell <- rownames(pt_scaled)

mock_umap <- as.data.frame(reducedDims(main_sling$sce_mock)$UMAP)
colnames(mock_umap) <- c("UMAP_1", "UMAP_2")
mock_umap$cell <- rownames(mock_umap)

mock_meta <- main_sling$seu_mock@meta.data %>%
  rownames_to_column("cell") %>%
  transmute(
    cell = cell,
    cluster_state_fig3 = factor(as.character(.data[[COL_STATE_FIG3]]), levels = state_order_fig3)
  )

df_pt_umap <- mock_meta %>%
  left_join(mock_umap, by = "cell") %>%
  left_join(pt_scaled, by = "cell") %>%
  pivot_longer(
    cols = all_of(lineage_names),
    names_to = "lineage",
    values_to = "scaled_pseudotime"
  ) %>%
  filter(!is.na(scaled_pseudotime)) %>%
  mutate(lineage = recode(lineage, "Lineage1" = "Lineage 1", "Lineage2" = "Lineage 2", .default = lineage))

curve_df <- map2_dfr(main_sling$curves, seq_along(main_sling$curves), function(curve, i) {
  tibble(
    lineage = recode(lineage_names[i], "Lineage1" = "Lineage 1", "Lineage2" = "Lineage 2", .default = lineage_names[i]),
    UMAP_1 = curve$s[, 1],
    UMAP_2 = curve$s[, 2],
    ord = seq_len(nrow(curve$s))
  )
})

############################################################
# Figure 3B. Slingshot pseudotime UMAPs
############################################################

p3B <- ggplot(df_pt_umap, aes(UMAP_1, UMAP_2, color = scaled_pseudotime)) +
  geom_point(size = 0.12, alpha = 0.75) +
  geom_path(
    data = curve_df,
    aes(UMAP_1, UMAP_2, group = lineage),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.6,
    lineend = "round"
  ) +
  facet_wrap(~ lineage, nrow = 1) +
  scale_color_gradient(low = "grey90", high = "#08306B", limits = c(0, 1), oob = squish, name = "Scaled pseudotime\n(early → late)") +
  coord_equal(xlim = xlims, ylim = ylims, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_umap(base_size = 12) +
  theme(
    strip.text = element_text(size = 13, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key.width = unit(2.2, "cm"),
    legend.key.height = unit(0.25, "cm")
  )

############################################################
# Figure 3C. State occupancy across pseudotime
############################################################

n_bins <- 20

df3C <- df_pt_umap %>%
  mutate(
    pt_bin = cut(scaled_pseudotime, breaks = seq(0, 1, length.out = n_bins + 1), include.lowest = TRUE, labels = FALSE),
    cluster_state_fig3 = factor(cluster_state_fig3, levels = rev(state_order_fig3))
  ) %>%
  filter(!is.na(pt_bin)) %>%
  group_by(lineage, pt_bin, cluster_state_fig3) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(frac = n / sum(n)) %>%
  ungroup() %>%
  mutate(pt_bin = factor(pt_bin, levels = 1:n_bins))

p3C <- ggplot(df3C, aes(x = pt_bin, y = cluster_state_fig3, fill = frac)) +
  geom_tile(color = "white", linewidth = 0.15) +
  facet_wrap(~ lineage, ncol = 1) +
  scale_fill_gradient(low = "grey95", high = "#08306B", limits = c(0, 1), oob = squish, name = "Fraction") +
  scale_x_discrete(breaks = c("1", "10", "20"), labels = c("Early", "Mid", "Late")) +
  labs(x = "Scaled pseudotime", y = "Cluster state") +
  theme_fig(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0),
    strip.text = element_text(size = 13, face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11)
  )

############################################################
# Figure 3D/E. Crypt-axis and CytoTRACE2 score summaries
############################################################

df_metrics <- df_meta %>%
  filter(!is.na(cluster_state_fig3), !is.na(Status), !is.na(timepoint), !is.na(crypt_axis), !is.na(CytoTRACE2_Score)) %>%
  mutate(
    cluster_state_fig3 = factor(cluster_state_fig3, levels = state_order_fig3),
    Status = factor(Status, levels = STATUS_LEVELS),
    timepoint = factor(timepoint, levels = TIME_LEVELS)
  )

df_summary <- df_metrics %>%
  group_by(timepoint, Status, cluster_state_fig3) %>%
  summarise(
    median_crypt = median(crypt_axis, na.rm = TRUE),
    q25_crypt = quantile(crypt_axis, 0.25, na.rm = TRUE),
    q75_crypt = quantile(crypt_axis, 0.75, na.rm = TRUE),
    median_cyto = median(CytoTRACE2_Score, na.rm = TRUE),
    q25_cyto = quantile(CytoTRACE2_Score, 0.25, na.rm = TRUE),
    q75_cyto = quantile(CytoTRACE2_Score, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

theme_metric <- theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 14, margin = margin(l = 6)),
    strip.text.x = element_blank(),
    axis.title = element_text(face = "bold", size = 14),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12),
    panel.spacing.y = unit(0.12, "cm")
  )

pd_summary <- position_dodge(width = 0.55)

p3D <- ggplot(df_summary, aes(x = cluster_state_fig3, y = median_crypt, color = Status)) +
  geom_linerange(aes(ymin = q25_crypt, ymax = q75_crypt, group = interaction(cluster_state_fig3, Status)), position = pd_summary, linewidth = 0.8) +
  geom_point(aes(group = interaction(cluster_state_fig3, Status)), position = pd_summary, size = 2.4) +
  facet_grid(rows = vars(timepoint)) +
  scale_color_manual(values = pal_status, drop = FALSE) +
  scale_y_continuous(limits = c(0, 0.50), breaks = seq(0, 0.50, by = 0.10), expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = NULL, y = "Crypt-axis score\nmedian ± IQR", color = "Status") +
  theme_metric

p3E <- ggplot(df_summary, aes(x = cluster_state_fig3, y = median_cyto, color = Status)) +
  geom_linerange(aes(ymin = q25_cyto, ymax = q75_cyto, group = interaction(cluster_state_fig3, Status)), position = pd_summary, linewidth = 0.8) +
  geom_point(aes(group = interaction(cluster_state_fig3, Status)), position = pd_summary, size = 2.4) +
  facet_grid(rows = vars(timepoint)) +
  scale_color_manual(values = pal_status, drop = FALSE) +
  scale_y_continuous(limits = c(0.05, 0.13), breaks = seq(0.05, 0.13, by = 0.02), expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = NULL, y = "CytoTRACE2 score\nmedian ± IQR", color = "Status") +
  theme_metric

############################################################
# Figure 3F. Mock-only inflammatory marker dotplot
############################################################

genes_present <- GENES_F[GENES_F %in% rownames(seu)]
genes_missing <- setdiff(GENES_F, genes_present)
if (length(genes_present) == 0) stop("None of the Figure 3F genes were found in the Seurat object.")
if (length(genes_missing) > 0) message("Figure 3F genes missing and omitted: ", paste(genes_missing, collapse = ", "))

seu_mock_F <- subset(seu, subset = Status == "Mock")
expr_F <- FetchData(seu_mock_F, vars = c(genes_present, COL_STATE_FIG3, COL_TIME))

dfF_long <- expr_F %>%
  rownames_to_column("cell") %>%
  mutate(
    state = factor(as.character(.data[[COL_STATE_FIG3]]), levels = rev(state_order_fig3)),
    timepoint = factor(as.character(.data[[COL_TIME]]), levels = TIME_LEVELS)
  ) %>%
  pivot_longer(cols = all_of(genes_present), names_to = "gene", values_to = "expr") %>%
  mutate(gene = factor(gene, levels = genes_present), detected = expr > 0)

dfF_dot <- dfF_long %>%
  group_by(timepoint, state, gene) %>%
  summarise(
    pct_exp = mean(detected, na.rm = TRUE) * 100,
    avg_exp = mean(expr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(gene) %>%
  mutate(avg_exp_scaled = as.numeric(scale(avg_exp))) %>%
  ungroup() %>%
  mutate(avg_exp_scaled = pmax(pmin(avg_exp_scaled, 2), -1))

p3F <- ggplot(dfF_dot, aes(x = gene, y = state)) +
  geom_point(aes(size = pct_exp, color = avg_exp_scaled)) +
  facet_grid(rows = vars(timepoint)) +
  scale_size_continuous(name = "Percent Expressed", range = c(0.3, 5.0), breaks = c(10, 20, 30, 40)) +
  scale_color_gradient(name = "Average Expression", low = "grey90", high = "#003366", limits = c(-1, 2), oob = squish) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 14, margin = margin(l = 6)),
    strip.text.x = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, size = 11),
    axis.text.y = element_text(size = 11),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    panel.spacing.y = unit(0.12, "cm")
  ) +
  guides(
    size = guide_legend(order = 1, title.position = "top", nrow = 1, byrow = TRUE, override.aes = list(color = "black", alpha = 1)),
    color = guide_colorbar(order = 2, title.position = "top", title.hjust = 0.5, barwidth = unit(3.6, "cm"), barheight = unit(0.28, "cm"))
  )

############################################################
# Save Figure 3 panels
############################################################

ggsave(file.path(OUTDIR_FIG3, "Figure3A_cluster_state_umap.pdf"), p3A, width = 5.7, height = 5.6, units = "in", useDingbats = FALSE)
ggsave(file.path(OUTDIR_FIG3, "Figure3B_slingshot_pseudotime_umap.pdf"), p3B, width = 4.2, height = 2.5, units = "in", useDingbats = FALSE)
ggsave(file.path(OUTDIR_FIG3, "Figure3C_pseudotime_state_occupancy.pdf"), p3C, width = 4.3, height = 3.0, units = "in", useDingbats = FALSE)
ggsave(file.path(OUTDIR_FIG3, "Figure3D_crypt_axis_by_state.pdf"), p3D, width = 4.3, height = 5.0, units = "in", useDingbats = FALSE)
ggsave(file.path(OUTDIR_FIG3, "Figure3E_cytotrace_by_state.pdf"), p3E, width = 4.3, height = 5.0, units = "in", useDingbats = FALSE)
ggsave(file.path(OUTDIR_FIG3, "Figure3F_mock_inflammatory_dotplot.pdf"), p3F, width = 4.7, height = 5.1, units = "in", useDingbats = FALSE)

write.csv(df_summary, file.path(OUTDIR_FIG3, "Figure3D_E_metric_summary.csv"), row.names = FALSE)
write.csv(df_pt_umap, file.path(OUTDIR_FIG3, "Figure3B_pseudotime_cells.csv"), row.names = FALSE)
write.csv(df3C, file.path(OUTDIR_FIG3, "Figure3C_pseudotime_state_occupancy.csv"), row.names = FALSE)
write.csv(dfF_dot, file.path(OUTDIR_FIG3, "Figure3F_inflammatory_dotplot_data.csv"), row.names = FALSE)

############################################################
# Figure S3A. RNA velocity representative panels
#
# This section rebuilds the state-colored velocity PDFs from cached
# velocity RDS objects or computes velocity if cache is absent.
############################################################

suppressPackageStartupMessages({
  library(velocyto.R)
  library(Matrix)
})

IN_DIRS_RAW <- c(
  Mock = file.path(PROJECT_ROOT, "15hr/sra_data/velocyto_out/velocity_per_sample_mock"),
  CDI  = file.path(PROJECT_ROOT, "15hr/sra_data/velocyto_out/velocity_per_sample_CDI")
)
IN_DIRS <- normalizePath(IN_DIRS_RAW, mustWork = TRUE)
names(IN_DIRS) <- names(IN_DIRS_RAW)

KEEP_TAGS <- c("Mock_4h_2", "Mock_15h_1", "Mock_25h_1", "CDI_4h_2", "CDI_15h_1", "CDI_25h_1")
MAX_CELLS_PROCESS <- 10000
REDU_PREFERRED <- "umap.harmony"
REDU_FALLBACK  <- "pca"
DELTA_T <- 1
K_CELLS <- 25
FIT_Q   <- 0.02
RECOMPUTE_VELOCITY <- FALSE
PDF_WIDTH  <- 5.8
PDF_HEIGHT <- 5.2

get_counts <- function(obj, assay) {
  tryCatch(
    GetAssayData(obj, assay = assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = assay, slot = "counts")
  )
}

prep_velocity_input <- function(obj, reduction_use) {
  emb <- Embeddings(obj, reduction_use)
  if (ncol(emb) > 2) emb <- emb[, 1:2, drop = FALSE]
  emat <- get_counts(obj, "spliced")
  nmat <- get_counts(obj, "unspliced")
  common_cells <- Reduce(intersect, list(colnames(emat), colnames(nmat), rownames(emb)))
  if (length(common_cells) < 500) stop("Too few common cells: n = ", length(common_cells))
  if (length(common_cells) > MAX_CELLS_PROCESS) stop("Too many cells: n = ", length(common_cells), " > ", MAX_CELLS_PROCESS)
  list(
    emat = emat[, common_cells, drop = FALSE],
    nmat = nmat[, common_cells, drop = FALSE],
    emb  = emb[common_cells, , drop = FALSE]
  )
}

compute_or_load_velocity <- function(obj, tag, reduction_use, cache_file) {
  if (file.exists(cache_file) && !RECOMPUTE_VELOCITY) return(readRDS(cache_file))
  x <- prep_velocity_input(obj, reduction_use)
  rvel <- velocyto.R::gene.relative.velocity.estimates(
    emat = x$emat,
    nmat = x$nmat,
    deltaT = DELTA_T,
    kCells = K_CELLS,
    fit.quantile = FIT_Q
  )
  cache <- list(emb = x$emb, rvel = rvel, tag = tag, reduction_use = reduction_use, cells = rownames(x$emb))
  saveRDS(cache, cache_file)
  cache
}

get_cell_colors <- function(obj, emb) {
  if (!COL_STATE_FIG3 %in% colnames(obj@meta.data)) {
    if (!COL_STATE_FULL %in% colnames(obj@meta.data)) stop("Neither cluster_state_fig3 nor cluster_state found in velocity object metadata.")
    obj@meta.data[[COL_STATE_FIG3]] <- unname(label_map_fig3[as.character(obj@meta.data[[COL_STATE_FULL]])])
  }
  states <- as.character(obj@meta.data[rownames(emb), COL_STATE_FIG3])
  cell_cols <- pal_state[states]
  cell_cols[is.na(cell_cols)] <- "#BDBDBD"
  cell_cols
}

make_state_velocity_plot <- function(obj, cache, out_pdf) {
  emb <- cache$emb
  rvel <- cache$rvel
  cell_cols <- get_cell_colors(obj, emb)
  xlim_use <- range(emb[, 1], na.rm = TRUE)
  ylim_use <- range(emb[, 2], na.rm = TRUE)
  pdf(out_pdf, width = PDF_WIDTH, height = PDF_HEIGHT, bg = "white", useDingbats = FALSE)
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  plot(
    emb[, 1], emb[, 2],
    col = adjustcolor(cell_cols, alpha.f = 0.85),
    pch = 16,
    cex = 0.55,
    xlim = xlim_use,
    ylim = ylim_use,
    axes = FALSE,
    xlab = "",
    ylab = "",
    frame.plot = FALSE
  )
  par(new = TRUE)
  velocyto.R::show.velocity.on.embedding.cor(
    emb = emb,
    vel = rvel,
    n = min(1100, nrow(emb)),
    scale = "sqrt",
    cex = 0,
    arrow.scale = 1.10,
    show.grid.flow = TRUE,
    grid.n = 32,
    min.grid.cell.mass = 4,
    do.par = FALSE,
    cell.colors = rep(adjustcolor("black", alpha.f = 0), nrow(emb)),
    xlim = xlim_use,
    ylim = ylim_use
  )
  dev.off()
}

for (condition in names(IN_DIRS)) {
  IN_DIR <- IN_DIRS[[condition]]
  rds_files <- sort(list.files(IN_DIR, pattern = "^seu_velocity_.*\\.rds$", full.names = TRUE))
  for (f in rds_files) {
    tag <- sub("\\.rds$", "", sub("^seu_velocity_", "", basename(f)))
    if (!tag %in% KEEP_TAGS) next
    obj <- readRDS(f)
    if (!all(c("spliced", "unspliced") %in% names(obj@assays))) next
    reduction_use <- if (REDU_PREFERRED %in% names(obj@reductions)) REDU_PREFERRED else REDU_FALLBACK
    if (!reduction_use %in% names(obj@reductions)) next
    out_prefix <- file.path(OUTDIR_S3, paste0("FigureS3A_velocity_", tag, "_", reduction_use))
    cache <- compute_or_load_velocity(obj, tag, reduction_use, paste0(out_prefix, "_velocity_cache.rds"))
    make_state_velocity_plot(obj, cache, paste0(out_prefix, "_state_velocity.pdf"))
    rm(obj)
    gc()
  }
}

############################################################
# Figure S3B. Slingshot root sensitivity
############################################################

root_results <- map(ROOTS_S3, ~ run_mock_slingshot(seu, .x))
names(root_results) <- ROOTS_S3

root_plot_df <- map_dfr(names(root_results), function(root_name) {
  obj <- root_results[[root_name]]
  emb_root <- as.data.frame(reducedDims(obj$sce_mock)$UMAP)
  colnames(emb_root) <- c("UMAP_1", "UMAP_2")
  emb_root$cell <- rownames(emb_root)
  meta_root <- obj$seu_mock@meta.data %>%
    rownames_to_column("cell") %>%
    transmute(cell = cell, cluster_state_fig3 = factor(as.character(.data[[COL_STATE_FIG3]]), levels = state_order_fig3))
  left_join(meta_root, emb_root, by = "cell") %>% mutate(root = root_name)
}) %>%
  mutate(root = factor(root, levels = ROOTS_S3), root_label = paste0("Root: ", root))

root_curve_df <- map_dfr(names(root_results), function(root_name) {
  obj <- root_results[[root_name]]
  pt <- obj$pt
  lnames <- colnames(pt)
  if (is.null(lnames)) lnames <- paste0("Lineage", seq_len(ncol(pt)))
  map2_dfr(obj$curves, seq_along(obj$curves), function(curve, i) {
    tibble(root = root_name, lineage = lnames[i], UMAP_1 = curve$s[, 1], UMAP_2 = curve$s[, 2], ord = seq_len(nrow(curve$s)))
  })
}) %>%
  mutate(root = factor(root, levels = ROOTS_S3), root_label = paste0("Root: ", root))

root_arrow_df <- root_curve_df %>%
  group_by(root, lineage) %>%
  filter(ord == max(ord) - 8 | ord == max(ord)) %>%
  summarise(x = first(UMAP_1), y = first(UMAP_2), xend = last(UMAP_1), yend = last(UMAP_2), .groups = "drop") %>%
  mutate(root = factor(root, levels = ROOTS_S3), root_label = paste0("Root: ", root))

pS3B <- ggplot(root_plot_df, aes(UMAP_1, UMAP_2)) +
  geom_point(aes(color = cluster_state_fig3), size = 0.18, alpha = 0.55) +
  geom_path(data = root_curve_df, aes(UMAP_1, UMAP_2, group = interaction(root_label, lineage)), inherit.aes = FALSE, color = "black", linewidth = 0.45, lineend = "round") +
  geom_segment(data = root_arrow_df, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, linewidth = 0.45, color = "black", arrow = grid::arrow(type = "closed", length = unit(0.08, "inches"))) +
  facet_wrap(~ root_label, ncol = 1) +
  scale_color_manual(values = pal_state, name = NULL) +
  coord_equal(xlim = xlims, ylim = ylims, expand = FALSE) +
  theme_umap(base_size = 12) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 14)) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 3, alpha = 1)))

ggsave(file.path(OUTDIR_S3, "FigureS3B_root_sensitivity.pdf"), pS3B, width = 3.3, height = 6.5, units = "in", useDingbats = FALSE)

############################################################
# Figure S3C/D. Crypt-axis and CytoTRACE2 UMAP gradients
############################################################

pS3C <- ggplot(df_meta, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(aes(color = crypt_axis), size = 0.10, alpha = 0.80) +
  scale_color_viridis_c(option = "plasma", name = "Crypt-axis score", guide = guide_colorbar(title.position = "top", title.hjust = 0.5, barwidth = unit(4.0, "cm"), barheight = unit(0.25, "cm"))) +
  facet_grid(rows = vars(timepoint), cols = vars(Status)) +
  coord_equal(xlim = xlims, ylim = ylims, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(face = "bold", size = 14),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 14, margin = margin(l = 6)),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    panel.spacing.x = unit(0.08, "in"), panel.spacing.y = unit(0.10, "in")
  )

pS3D <- ggplot(df_meta, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(aes(color = CytoTRACE2_Score), size = 0.10, alpha = 0.80) +
  scale_color_viridis_c(option = "plasma", direction = -1, name = "CytoTRACE2 score", guide = guide_colorbar(title.position = "top", title.hjust = 0.5, barwidth = unit(4.0, "cm"), barheight = unit(0.25, "cm"))) +
  facet_grid(rows = vars(timepoint), cols = vars(Status)) +
  coord_equal(xlim = xlims, ylim = ylims, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(face = "bold", size = 14),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 14, margin = margin(l = 6)),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    panel.spacing.x = unit(0.08, "in"), panel.spacing.y = unit(0.10, "in")
  )

ggsave(file.path(OUTDIR_S3, "FigureS3C_crypt_axis_umap.pdf"), pS3C, width = 4.4, height = 5.2, units = "in", useDingbats = FALSE)
ggsave(file.path(OUTDIR_S3, "FigureS3D_cytotrace_umap.pdf"), pS3D, width = 4.4, height = 5.2, units = "in", useDingbats = FALSE)

############################################################
# Figure S3E. Mock-only marker GO enrichment by state/timepoint
############################################################

COL_REPLICATE <- "Replicate"
REP_COL <- COL_REPLICATE
if (!REP_COL %in% colnames(seu@meta.data)) {
  seu$Replicate <- sub(".*_(\\d+)$", "\\1", as.character(seu@meta.data[[COL_SAMPLE]]))
  REP_COL <- "Replicate"
}

rep_levels <- sort(unique(as.character(seu@meta.data[[REP_COL]])))
rep_levels <- rep_levels[!is.na(rep_levels)]
seu_mock <- subset(seu, subset = Status == "Mock")

mock_marker_de <- map_dfr(rep_levels, function(rep_i) {
  map_dfr(TIME_LEVELS, function(tp) {
    cells_use <- rownames(seu_mock@meta.data)[
      as.character(seu_mock@meta.data[[REP_COL]]) == rep_i &
        as.character(seu_mock@meta.data[[COL_TIME]]) == tp &
        !is.na(seu_mock@meta.data[[COL_STATE_FIG3]])
    ]
    if (length(cells_use) < 100) return(NULL)
    seu_sub <- subset(seu_mock, cells = cells_use)
    Idents(seu_sub) <- COL_STATE_FIG3
    state_counts <- table(Idents(seu_sub))
    valid_states <- names(state_counts)[state_counts >= 10]
    if (length(valid_states) < 2) return(NULL)
    map_dfr(valid_states, function(st) {
      out <- FindMarkers(
        seu_sub,
        ident.1 = st,
        ident.2 = NULL,
        assay = DefaultAssay(seu_sub),
        logfc.threshold = 0,
        min.pct = 0.05,
        test.use = "wilcox"
      )
      if (is.null(out) || nrow(out) == 0) return(NULL)
      out %>%
        rownames_to_column("gene") %>%
        mutate(replicate = rep_i, timepoint = tp, cluster = st, n_state = as.integer(state_counts[st]), n_total = ncol(seu_sub))
    })
  })
})

mock_markers_sig <- mock_marker_de %>%
  filter(p_val_adj < 0.05, avg_log2FC > 0.10)

mock_marker_overlap <- mock_markers_sig %>%
  group_by(cluster, timepoint, gene) %>%
  summarise(
    n_replicates = n_distinct(replicate),
    replicates = paste(sort(unique(replicate)), collapse = ";"),
    mean_log2FC = mean(avg_log2FC, na.rm = TRUE),
    min_padj = min(p_val_adj, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n_replicates >= 2)

run_go_one_group <- function(df_one) {
  genes <- unique(df_one$gene)
  if (length(genes) < 10) return(NULL)
  entrez <- suppressMessages(clusterProfiler::bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
  if (is.null(entrez) || nrow(entrez) < 10) return(NULL)
  ego <- clusterProfiler::enrichGO(
    gene = unique(entrez$ENTREZID),
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.10,
    qvalueCutoff = 0.25,
    readable = TRUE
  )
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  as.data.frame(ego)
}

go_mock_marker_overlap <- mock_marker_overlap %>%
  group_by(cluster, timepoint) %>%
  group_split() %>%
  map_dfr(function(df_one) {
    st <- unique(df_one$cluster)
    tp <- unique(df_one$timepoint)
    out <- run_go_one_group(df_one)
    if (is.null(out)) return(NULL)
    out$cluster <- st
    out$timepoint <- tp
    out$n_input_genes <- length(unique(df_one$gene))
    out
  })

go_category_map_s3e <- tribble(
  ~pattern, ~GO_category,
  "antibiotic|toxic substance|chemical|xenobiotic|drug|uv|ultraviolet|radiation|irradiation", "Response to antibiotic / toxic substance",
  "DNA damage|DNA repair|double-strand|genotoxic|damage response", "DNA damage / repair",
  "translation|transcription|ribosom|rRNA|mRNA|RNA processing|RNA splicing|ribosome biogenesis|ribonucleoprotein", "Transcription / translation",
  "mitochond|oxidative phosphorylation|electron transport|respiration|ATP synthesis|cellular respiration", "Mitochondrial metabolism",
  "inflamm|cytokine|chemokine", "Inflammation",
  "stem cell|stemness|epithelial to mesenchymal transition|EMT|embryonic|fetal|dedifferentiation", "Stemness",
  "wound|repair|regeneration|restitution|healing|morphogenesis", "Wound repair / regeneration"
)

category_order_s3e <- c(
  "Response to antibiotic / toxic substance",
  "DNA damage / repair",
  "Transcription / translation",
  "Mitochondrial metabolism",
  "Inflammation",
  "Stemness",
  "Wound repair / regeneration"
)

state_order_s3e <- c("Col I", "Col II", "Reg Prog", "Mature Col", "M-like", "Secretory", "Col III", "Tuft-like")


# all GO

go_mock_all_terms <- go_mock_marker_overlap %>%
  mutate(
    Description = as.character(Description),
    desc_lower = tolower(Description),
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    cluster = factor(as.character(cluster), levels = state_order_s3e),
    signed_log10p = pmin(-log10(p.adjust), 5)
  ) %>%
  rowwise() %>%
  mutate(
    GO_category = {
      hits <- go_category_map_s3e$GO_category[
        str_detect(desc_lower, regex(go_category_map_s3e$pattern, ignore_case = TRUE))
      ]
      if (length(hits) == 0) NA_character_ else hits[1]
    }
  ) %>%
  ungroup()

write.csv(
  go_mock_all_terms,
  file.path(OUTDIR_S3, "Table_S2_mock_only_GO_terms_unfiltered.csv"),
  row.names = FALSE
)


go_mock_grouped <- go_mock_marker_overlap %>%
  mutate(
    Description = as.character(Description),
    desc_lower = tolower(Description),
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    cluster = factor(as.character(cluster), levels = state_order_s3e),
    signed_log10p = pmin(-log10(p.adjust), 5)
  ) %>%
  rowwise() %>%
  mutate(
    GO_category = {
      hits <- go_category_map_s3e$GO_category[
        str_detect(desc_lower, regex(go_category_map_s3e$pattern, ignore_case = TRUE))
      ]
      if (length(hits) == 0) NA_character_ else hits[1]
    }
  ) %>%
  ungroup() %>%
  filter(!is.na(GO_category))

go_mock_grouped_best <- go_mock_grouped %>%
  group_by(timepoint, cluster, GO_category) %>%
  slice_max(order_by = signed_log10p, n = 1, with_ties = FALSE) %>%
  ungroup()

go_mock_plot <- expand_grid(
  timepoint = factor(TIME_LEVELS, levels = TIME_LEVELS),
  cluster = factor(state_order_s3e, levels = state_order_s3e),
  GO_category = factor(category_order_s3e, levels = rev(category_order_s3e))
) %>%
  left_join(
    go_mock_grouped_best %>%
      mutate(GO_category = factor(GO_category, levels = rev(category_order_s3e))) %>%
      dplyr::select(
        timepoint,
        cluster,
        GO_category,
        Description,
        signed_log10p,
        p.adjust,
        Count,
        geneID,
        n_input_genes
      ),
    by = c("timepoint", "cluster", "GO_category")
  )

pS3E <- ggplot(go_mock_plot, aes(x = cluster, y = GO_category)) +
  geom_tile(fill = "#FAFAFA", color = "white", linewidth = 0.35) +
  geom_point(aes(size = Count, fill = signed_log10p), shape = 21, color = "grey25", stroke = 0.35, alpha = 0.95, na.rm = TRUE) +
  facet_wrap(~ timepoint, nrow = 1) +
  scale_fill_gradient(low = "white", high = "#B22222", limits = c(0, 5), breaks = c(0, 1, 2, 3, 4, 5), oob = squish, na.value = "#FAFAFA", name = expression(-log[10]("adjusted p"))) +
  scale_size_continuous(range = c(1.5, 7), name = "Gene count") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 18) +
  theme(
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.45),
    strip.text.x = element_text(face = "bold", size = 12),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 12),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.6),
    panel.spacing.x = unit(0.14, "in"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    legend.key.width = unit(1.2, "cm"),
    legend.key.height = unit(0.30, "cm")
  ) +
  guides(
    fill = guide_colorbar(title.position = "top", title.hjust = 0.5, direction = "horizontal", barwidth = unit(3.8, "cm"), barheight = unit(0.30, "cm"), order = 1),
    size = guide_legend(title.position = "top", nrow = 1, order = 2)
  )

ggsave(file.path(OUTDIR_S3, "FigureS3E_mock_GO_category_dotplot.pdf"), pS3E, width = 8.5, height = 3.8, units = "in", useDingbats = FALSE)

write.csv(mock_marker_de, file.path(OUTDIR_S3, "FigureS3E_mock_state_markers_by_replicate_time.csv"), row.names = FALSE)
write.csv(mock_marker_overlap, file.path(OUTDIR_S3, "FigureS3E_recurrent_mock_state_markers.csv"), row.names = FALSE)
write.csv(go_mock_grouped_best, file.path(OUTDIR_S3, "FigureS3E_representative_GO_terms_by_category.csv"), row.names = FALSE)
write.csv(go_mock_plot, file.path(OUTDIR_S3, "FigureS3E_GO_plot_data.csv"), row.names = FALSE)

############################################################
# Save Figure S3 panel outputs that are ggplot objects
############################################################

ggsave(file.path(OUTDIR_S3, "FigureS3B_root_sensitivity.png"), pS3B, width = 3.3, height = 6.5, units = "in", dpi = 600, bg = "white")
ggsave(file.path(OUTDIR_S3, "FigureS3C_crypt_axis_umap.png"), pS3C, width = 4.4, height = 5.2, units = "in", dpi = 600, bg = "white")
ggsave(file.path(OUTDIR_S3, "FigureS3D_cytotrace_umap.png"), pS3D, width = 4.4, height = 5.2, units = "in", dpi = 600, bg = "white")
ggsave(file.path(OUTDIR_S3, "FigureS3E_mock_GO_category_dotplot.png"), pS3E, width = 8.5, height = 3.8, units = "in", dpi = 600, bg = "white")

############################################################
# Display objects
############################################################

p3A
p3B
p3C
p3D
p3E
p3F
pS3B
pS3C
pS3D
pS3E

############################################################
# End of script
############################################################
