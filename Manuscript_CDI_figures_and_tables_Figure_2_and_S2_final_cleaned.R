# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# Figure 2 + Figure S2
#
# Figure 2:
#   A) SingleR disease-state/reference mapping by sample/timepoint
#   B) Final epithelial state composition by sample/timepoint
#   C) Curated epithelial marker heatmap
#   D) Transcript-count class composition by epithelial state
#
# Figure S2:
#   A) Annotation schematic generated separately
#   B) External dataset reference-state matching
#   C) Colonoid UMAP colored by epithelial state
#   D) External dataset predicted epithelial cell type composition
#   E) External dataset transcript-count class by epithelial cell type
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(grid)
  library(Matrix)
  library(ComplexHeatmap)
  library(circlize)
  library(purrr)
  library(ggh4x)
  library(ggbreak)
})

############################################################
# Paths
############################################################

RDS_PATH <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/exp3_exp4_4_15_25_timepoints_deca_hecto_kiloscript_Crypt_Axis_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_rpt_seurat_February2026_4.rds")

OUTDIR_FIG2 <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/Figure2")
OUTDIR_S2   <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/Figure2_Supplement/FigureS2_external_validation")

META_DIR <- file.path(PROJECT_ROOT, "References_celltype_annotation/metadata_only_for_FigureS2")

dir.create(OUTDIR_FIG2, showWarnings = FALSE, recursive = TRUE)
dir.create(OUTDIR_S2, showWarnings = FALSE, recursive = TRUE)

############################################################
# Metadata columns
############################################################

COL_COND   <- "Status"
COL_TIME   <- "timepoint"
COL_SAMPLE <- "colonoid_sample"
COL_REF    <- "Smillie_Label_Health_IBD"
COL_STATE  <- "inflamed_celltype"
COL_DHK    <- "detected_genes"
UMAP_RED   <- "umap.harmony"

############################################################
# Orders and labels
############################################################

state_order <- c(
  "Colonocyte",
  "Immature Colonocyte_2",
  "Immature Colonocyte_1",
  "Colonocyte Progenitor",
  "Goblet",
  "Microfold",
  "BEST4+ Colonocyte",
  "Tuft",
  "Immature Goblet",
  "TA_1",
  "TA_2",
  "Cycling TA",
  "Stem",
  "Enteroendocrine",
  "Secretory TA"
)

state_order_heatmap <- c(
  "Stem",
  "TA_1",
  "TA_2",
  "Cycling TA",
  "Secretory TA",
  "Immature Goblet",
  "Goblet",
  "Microfold",
  "Colonocyte Progenitor",
  "Immature Colonocyte_2",
  "Immature Colonocyte_1",
  "Colonocyte",
  "BEST4+ Colonocyte",
  "Tuft",
  "Enteroendocrine"
)

state_labels <- c(
  "Stem"                  = "Stem",
  "TA_1"                  = "TA 1",
  "TA_2"                  = "TA 2",
  "Cycling TA"            = "Cycling TA",
  "Secretory TA"          = "Secretory TA",
  "Immature Goblet"       = "Imm Goblet",
  "Goblet"                = "Goblet",
  "Microfold"             = "Microfold",
  "Colonocyte Progenitor" = "Col Prog",
  "Immature Colonocyte_2" = "Imm Col 2",
  "Immature Colonocyte_1" = "Imm Col 1",
  "Colonocyte"            = "Colonocyte",
  "BEST4+ Colonocyte"     = "BEST4+ Col",
  "Tuft"                  = "Tuft",
  "Enteroendocrine"       = "EE",
  "Other"                 = "Other"
)

countclass_levels <- c("Decascript", "Hectoscript", "Kiloscript")
countclass_levels_external <- c("Hectoscript", "Kiloscript")

############################################################
# Palettes
############################################################

ref_colors <- c(
  "Healthy"          = "#D9D9D9",
  "Non-inflamed IBD" = "#8A8A8A",
  "Inflamed IBD"     = "#111111",
  "Not labeled"      = "#F2F2F2"
)

pal_state <- c(
  "Colonocyte"            = "#A7CAE7",
  "Immature Colonocyte_1" = "#D2A43C",
  "Immature Colonocyte_2" = "#C58F1A",
  "Colonocyte Progenitor" = "#3B6EA8",
  "Goblet"                = "#66A61E",
  "Immature Goblet"       = "#2FB7C8",
  "BEST4+ Colonocyte"     = "#5BC0A7",
  "Tuft"                  = "#990066",
  "Microfold"             = "#006633",
  "TA_1"                  = "#4EA3F1",
  "TA_2"                  = "#7AA6FF",
  "Cycling TA"            = "#9B7DE5",
  "Stem"                  = "#D46AE8",
  "Enteroendocrine"       = "#F06AC3",
  "Secretory TA"          = "#8C8C8C",
  "Other"                 = "#E5E5E5"
)

pal_countclass <- c(
  "Decascript"  = "#D9D9D9",
  "Hectoscript" = "#8F8F8F",
  "Kiloscript"  = "#222222"
)

pal_countclass_external <- c(
  "Hectoscript" = "#8F8F8F",
  "Kiloscript"  = "#222222"
)

############################################################
# Helper functions
############################################################

theme_cell <- function(base_size = 22) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.4, color = "black"),
      axis.ticks = element_line(linewidth = 0.4, color = "black"),
      axis.text = element_text(color = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      panel.border = element_blank()
    )
}

save_pdf_png <- function(plot_obj, stem, width, height, dpi_png = 600) {
  ggsave(
    filename = paste0(stem, ".pdf"),
    plot = plot_obj,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white",
    device = cairo_pdf
  )
  
  ggsave(
    filename = paste0(stem, ".png"),
    plot = plot_obj,
    width = width,
    height = height,
    units = "in",
    dpi = dpi_png,
    bg = "white"
  )
}

find_col <- function(md, candidates) {
  hit <- candidates[candidates %in% colnames(md)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

standardize_reference <- function(x) {
  x <- as.character(x)
  
  case_when(
    is.na(x) | x == "" | x == "NA" ~ "Not labeled",
    str_detect(x, regex("Healthy", ignore_case = TRUE)) ~ "Healthy",
    str_detect(x, regex("Non[-_ ]?inflamed|Noninflamed|noninflamed", ignore_case = TRUE)) ~ "Non-inflamed IBD",
    str_detect(x, regex("Inflamed|inflamed", ignore_case = TRUE)) ~ "Inflamed IBD",
    TRUE ~ "Not labeled"
  )
}

standardize_celltype <- function(x) {
  x <- as.character(x)
  
  case_when(
    grepl("Immature Enterocytes 2", x, ignore.case = TRUE) ~ "Immature Colonocyte_2",
    grepl("Immature Enterocytes 1", x, ignore.case = TRUE) ~ "Immature Colonocyte_1",
    grepl("Progenitor", x, ignore.case = TRUE) ~ "Colonocyte Progenitor",
    grepl("Best4", x, ignore.case = TRUE) ~ "BEST4+ Colonocyte",
    grepl("Cycling TA", x, ignore.case = TRUE) ~ "Cycling TA",
    grepl("Enteroendocrine", x, ignore.case = TRUE) ~ "Enteroendocrine",
    grepl("Immature Goblet", x, ignore.case = TRUE) ~ "Immature Goblet",
    grepl("Goblet", x, ignore.case = TRUE) ~ "Goblet",
    grepl("M cells", x, ignore.case = TRUE) ~ "Microfold",
    grepl("Enterocytes", x, ignore.case = TRUE) ~ "Colonocyte",
    grepl("Secretory TA", x, ignore.case = TRUE) ~ "Secretory TA",
    grepl("TA 1", x, ignore.case = TRUE) ~ "TA_1",
    grepl("TA 2", x, ignore.case = TRUE) ~ "TA_2",
    grepl("Stem", x, ignore.case = TRUE) ~ "Stem",
    grepl("Tuft", x, ignore.case = TRUE) ~ "Tuft",
    TRUE ~ "Other"
  )
}

standardize_condition <- function(md) {
  sample_col <- find_col(
    md,
    c("sample_file", "sample", "sample_id", "orig.ident", "sample_health", "Health", "Status")
  )
  
  if (is.na(sample_col)) {
    x <- rep("", nrow(md))
  } else {
    x <- as.character(md[[sample_col]])
  }
  
  dataset <- as.character(md$dataset)
  
  case_when(
    dataset == "Triana" & str_detect(x, regex("Mock", ignore_case = TRUE)) ~ "Mock",
    dataset == "Triana" & str_detect(x, regex("Infected|SARS|COVID|12h|24h", ignore_case = TRUE)) ~ "SARS-CoV-2",
    
    dataset == "Garrido-Trigo" & str_detect(x, regex("^HC", ignore_case = TRUE)) ~ "Healthy",
    dataset == "Garrido-Trigo" & str_detect(x, regex("^UC|^CD", ignore_case = TRUE)) ~ "Inflamed IBD",
    
    str_detect(x, regex("Healthy|HC|NIBD|non.?IBD|Healthy [0-9]", ignore_case = TRUE)) ~ "Healthy",
    str_detect(x, regex("Non[-_ ]?inflamed|noninflamed", ignore_case = TRUE)) ~ "Non-inflamed IBD",
    str_detect(x, regex("Inflamed|UC|Crohns|Crohn|CD_", ignore_case = TRUE)) ~ "Inflamed IBD",
    
    TRUE ~ ifelse(x == "", "Other", x)
  )
}

make_sample_display <- function(md) {
  sample_col <- find_col(
    md,
    c("sample_file", "sample", "sample_id", "orig.ident", "sample_health", "Health", "Status")
  )
  
  if (is.na(sample_col)) {
    md$dataset
  } else {
    as.character(md[[sample_col]])
  }
}

add_standard_columns <- function(md) {
  ref_col <- find_col(
    md,
    c(
      "Smillie_Label_Health_IBD",
      "reference_type",
      "Reference",
      "Smillie_all_singler.labels"
    )
  )
  
  cell_col <- find_col(
    md,
    c(
      "Smillie_celltype",
      "CellType",
      "cell_type",
      "celltype",
      "Smillie_inflamed_singler.labels",
      "Smillie_healthy_singler.labels"
    )
  )
  
  md$sample_display <- make_sample_display(md)
  md$condition <- standardize_condition(md)
  
  if (!is.na(ref_col)) {
    md$reference_state <- standardize_reference(md[[ref_col]])
  } else {
    md$reference_state <- "Not labeled"
  }
  
  if (!is.na(cell_col)) {
    md$celltype_std <- standardize_celltype(md[[cell_col]])
  } else {
    md$celltype_std <- "Other"
  }
  
  if (!"nFeature_RNA" %in% colnames(md)) {
    md$nFeature_RNA <- NA_real_
  }
  
  md$nFeature_RNA <- suppressWarnings(as.numeric(md$nFeature_RNA))
  
  md$transcript_class <- case_when(
    md$nFeature_RNA >= 100 & md$nFeature_RNA <= 999 ~ "Hectoscript",
    md$nFeature_RNA >= 1000 ~ "Kiloscript",
    TRUE ~ NA_character_
  )
  
  md
}

############################################################
# Load colonoid object
############################################################

seurat_integrated <- readRDS(RDS_PATH)

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seurat_integrated <- JoinLayers(seurat_integrated)
}

seu <- seurat_integrated
DefaultAssay(seu) <- "RNA"

############################################################
# Prepare colonoid metadata
############################################################

meta <- seu@meta.data %>%
  rownames_to_column("cell_id") %>%
  mutate(
    sample_short = case_when(
      .data[[COL_COND]] == "Mock" ~ paste0("M",  str_extract(.data[[COL_SAMPLE]], "(?<=_)\\d+$")),
      .data[[COL_COND]] == "CDI"  ~ paste0("CD", str_extract(.data[[COL_SAMPLE]], "(?<=_)\\d+$")),
      TRUE ~ as.character(.data[[COL_SAMPLE]])
    ),
    sample_short = factor(sample_short, levels = c("M1", "M2", "CD1", "CD2")),
    timepoint = factor(.data[[COL_TIME]], levels = c("4h", "15h", "25h"))
  )

meta[[COL_REF]] <- as.character(meta[[COL_REF]])

meta[[COL_REF]] <- case_when(
  is.na(meta[[COL_REF]]) ~ NA_character_,
  meta[[COL_REF]] %in% c("", "NA", "N/A") ~ NA_character_,
  str_detect(meta[[COL_REF]], regex("^healthy$|healthy", ignore_case = TRUE)) ~ "Healthy",
  str_detect(meta[[COL_REF]], regex("non[- ]?inflam", ignore_case = TRUE)) ~ "Non-inflamed IBD",
  str_detect(meta[[COL_REF]], regex("inflam", ignore_case = TRUE)) ~ "Inflamed IBD",
  TRUE ~ NA_character_
)

meta[[COL_REF]] <- factor(
  meta[[COL_REF]],
  levels = c("Healthy", "Non-inflamed IBD", "Inflamed IBD")
)

meta[[COL_STATE]] <- as.character(meta[[COL_STATE]])
meta[[COL_STATE]][is.na(meta[[COL_STATE]]) | meta[[COL_STATE]] == ""] <- NA

if (!COL_DHK %in% colnames(meta)) {
  stop("Metadata column 'detected_genes' not found.")
}

meta$count_class <- as.character(meta[[COL_DHK]])
meta$count_class[meta$count_class == "Other"] <- NA
meta$count_class <- factor(meta$count_class, levels = countclass_levels)

seu[[COL_REF]]   <- meta[[COL_REF]]
seu[[COL_STATE]] <- factor(meta[[COL_STATE]])
seu$sample_short <- meta$sample_short
seu[[COL_TIME]]  <- meta$timepoint
seu$count_class  <- meta$count_class

############################################################
# Figure 2A — SingleR disease-state/reference mapping
############################################################

df_2A <- meta %>%
  filter(!is.na(.data[[COL_REF]])) %>%
  count(timepoint, sample_short, .data[[COL_REF]], name = "n") %>%
  group_by(timepoint, sample_short) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup()

p2A <- ggplot(df_2A, aes(x = sample_short, y = frac, fill = .data[[COL_REF]])) +
  geom_col(width = 0.82, color = NA) +
  facet_grid(. ~ timepoint, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = ref_colors, drop = FALSE) +
  scale_y_continuous(labels = percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(
    x = NULL,
    y = "Colonoid cells\nmatched to reference (%)",
    fill = NULL
  ) +
  theme_cell(base_size = 28) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1),
    axis.title.y = element_text(lineheight = 0.95, margin = margin(r = 8)),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    panel.spacing.x = unit(0.5, "lines")
  )

save_pdf_png(
  p2A,
  file.path(OUTDIR_FIG2, "Fig2A_reference_mapping"),
  width = 11,
  height = 6
)

############################################################
# Figure 2B — epithelial state composition
############################################################

states_present <- unique(na.omit(as.character(meta[[COL_STATE]])))
state_order_present <- state_order[state_order %in% states_present]
state_order_present <- c(state_order_present, setdiff(states_present, state_order_present))

df_2B <- meta %>%
  filter(!is.na(.data[[COL_STATE]])) %>%
  mutate(
    epithelial_state = factor(.data[[COL_STATE]], levels = state_order_present)
  ) %>%
  count(timepoint, sample_short, epithelial_state, name = "n") %>%
  group_by(timepoint, sample_short) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup()

p2B <- ggplot(df_2B, aes(x = sample_short, y = frac, fill = epithelial_state)) +
  geom_col(width = 0.82, color = NA) +
  facet_grid(. ~ timepoint, scales = "free_x", space = "free_x") +
  scale_fill_manual(
    values = pal_state[state_order_present],
    breaks = state_order_present,
    labels = state_labels[state_order_present],
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = c(0, 0),
    breaks = c(0, 0.05, 0.10, 0.15, 0.25, 0.50, 0.75, 1.00)
  ) +
  ggbreak::scale_y_break(
    breaks = c(0.15, 0.22),
    scales = 0.4,
    space = 0.08
  ) +
  labs(
    x = NULL,
    y = "Cell Type (%)",
    fill = NULL
  ) +
  theme_cell(base_size = 28) +
  theme(
    axis.text.y.right = element_blank(),
    axis.ticks.y.right = element_blank(),
    axis.title.y.right = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.text = element_text(size = 15),
    legend.key.height = unit(0.38, "cm"),
    legend.key.width  = unit(0.38, "cm"),
    legend.spacing.x  = unit(0.14, "cm"),
    legend.margin     = margin(t = 10, r = 0, b = 0, l = 0),
    legend.box.margin = margin(0, 0, 0, 0)
  ) +
  guides(
    fill = guide_legend(
      nrow = 4,
      byrow = TRUE,
      title = NULL,
      override.aes = list(alpha = 1)
    )
  )

save_pdf_png(
  p2B,
  file.path(OUTDIR_FIG2, "Fig2B_epithelial_state_composition"),
  width = 11,
  height = 6
)

############################################################
# Shared labeled object for Figure 2C/2D
############################################################

state_vec <- as.character(seu[[COL_STATE]][, 1])
state_vec[state_vec == ""] <- NA

cells_use <- colnames(seu)[!is.na(state_vec)]

seu@graphs <- list()
seu@neighbors <- list()

seu2 <- subset(seu, cells = cells_use)

############################################################
# Figure 2C — curated epithelial marker heatmap
############################################################

states_present_heatmap <- unique(as.character(seu2[[COL_STATE]][, 1]))
state_order_heatmap_use <- state_order_heatmap[state_order_heatmap %in% states_present_heatmap]
state_order_heatmap_use <- c(
  state_order_heatmap_use,
  setdiff(states_present_heatmap, state_order_heatmap_use)
)

seu2[[COL_STATE]] <- factor(
  as.character(seu2[[COL_STATE]][, 1]),
  levels = state_order_heatmap_use
)

Idents(seu2) <- seu2[[COL_STATE]][, 1]

avg_expr <- AverageExpression(
  seu2,
  assays = "RNA",
  group.by = COL_STATE,
  slot = "data",
  verbose = FALSE
)$RNA

state_order_safe <- gsub("_", "-", state_order_heatmap_use)
state_order_safe_present <- state_order_safe[state_order_safe %in% colnames(avg_expr)]
state_order_heatmap_use <- state_order_heatmap_use[state_order_safe %in% colnames(avg_expr)]

avg_expr <- avg_expr[, state_order_safe_present, drop = FALSE]
colnames(avg_expr) <- state_order_heatmap_use

gene_groups_heatmap <- list(
  "EE"         = c("HES1", "PLCG2", "CHGB", "TAC1", "CHGA", "NEUROD1"),
  "Tuft"      = c("GFI1B", "POU2F3", "AVIL", "TRPM5"),
  "Repair"    = c("JUN", "GADD45B", "IER2", "KLF10", "PPP1R15A"),
  "Stem"      = c("ASCL2", "OLFM4", "LGR5"),
  "TA/Cycling"= c("HMGB2", "STMN1", "PCNA", "TOP2A", "MKI67", "UBE2C"),
  "Goblet"    = c("MUC2", "SPINK4", "FCGBP", "REG4", "TFF3"),
  "Microfold" = c("CRABP2", "TNFAIP2", "SORBS2", "PLAU", "LTB", "SPIB"),
  "Imm Col"   = c("KRT8", "TMSB10", "PHGR1", "S100A10", "KRT19"),
  "Colonocyte"= c("CA7", "FABP1", "CA1", "KRT20", "OTOP2", "MUC13",
                  "CD55", "CEACAM6", "GUCA2A", "GUCA2B", "BEST4")
)

all_curated_genes <- unique(unlist(gene_groups_heatmap))
genes_present_heatmap <- all_curated_genes[all_curated_genes %in% rownames(avg_expr)]

gene_groups_heatmap <- lapply(
  gene_groups_heatmap,
  function(x) x[x %in% genes_present_heatmap]
)

gene_groups_heatmap <- gene_groups_heatmap[lengths(gene_groups_heatmap) > 0]

ordered_genes <- c()
row_group_labels <- c()

for (grp in names(gene_groups_heatmap)) {
  g <- gene_groups_heatmap[[grp]]
  submat <- avg_expr[g, state_order_heatmap_use, drop = FALSE]
  
  peak_idx <- apply(submat, 1, which.max)
  peak_val <- apply(submat, 1, max)
  
  ord <- order(peak_idx, -peak_val, rownames(submat))
  g_ord <- rownames(submat)[ord]
  
  ordered_genes <- c(ordered_genes, g_ord)
  row_group_labels <- c(row_group_labels, rep(grp, length(g_ord)))
}

heatmat <- avg_expr[ordered_genes, state_order_heatmap_use, drop = FALSE]
heatmat_z <- t(scale(t(as.matrix(heatmat))))
heatmat_z[is.na(heatmat_z)] <- 0

zlim <- 2.2
heatmat_z[heatmat_z > zlim] <- zlim
heatmat_z[heatmat_z < -zlim] <- -zlim

row_split <- factor(row_group_labels, levels = names(gene_groups_heatmap))

top_ha <- HeatmapAnnotation(
  `Cell state` = state_order_heatmap_use,
  col = list(`Cell state` = pal_state[state_order_heatmap_use]),
  show_annotation_name = FALSE,
  simple_anno_size = unit(6, "mm"),
  show_legend = FALSE
)

col_fun <- colorRamp2(
  c(-zlim, 0, zlim),
  c("#3B4CC0", "white", "#B40426")
)

ht_2C <- Heatmap(
  heatmat_z,
  name = "Scaled\nexpression",
  col = col_fun,
  top_annotation = top_ha,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = row_split,
  row_gap = unit(1.8, "mm"),
  column_gap = unit(1.2, "mm"),
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 9),
  row_names_max_width = unit(5.2, "cm"),
  show_column_names = TRUE,
  column_labels = unname(state_labels[state_order_heatmap_use]),
  column_names_rot = 45,
  column_names_side = "bottom",
  column_names_centered = FALSE,
  column_names_gp = gpar(fontsize = 10),
  rect_gp = gpar(col = "white", lwd = 0.7),
  row_title_rot = 90,
  row_title_gp = gpar(fontsize = 9, fontface = "bold"),
  row_title_side = "left",
  heatmap_legend_param = list(
    title = "Scaled\nexpression",
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8),
    at = c(-2, -1, 0, 1, 2),
    direction = "horizontal",
    legend_width = unit(4.5, "cm")
  )
)

pdf(
  file.path(OUTDIR_FIG2, "Fig2C_curated_marker_heatmap.pdf"),
  width = 10.2,
  height = 9.2,
  useDingbats = FALSE
)

draw(
  ht_2C,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legends = FALSE
)

dev.off()

png(
  file.path(OUTDIR_FIG2, "Fig2C_curated_marker_heatmap.png"),
  width = 3000,
  height = 2700,
  res = 300
)

draw(
  ht_2C,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  merge_legends = FALSE
)

dev.off()

write.csv(
  data.frame(
    state_order = state_order_heatmap_use,
    display_label = unname(state_labels[state_order_heatmap_use]),
    state_index = seq_along(state_order_heatmap_use)
  ),
  file.path(OUTDIR_FIG2, "Fig2C_state_order.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(
    gene = ordered_genes,
    gene_group = row_group_labels
  ),
  file.path(OUTDIR_FIG2, "Fig2C_gene_order.csv"),
  row.names = FALSE
)

write.csv(
  heatmat,
  file.path(OUTDIR_FIG2, "Fig2C_average_expression_matrix.csv")
)

write.csv(
  heatmat_z,
  file.path(OUTDIR_FIG2, "Fig2C_scaled_expression_matrix.csv")
)

############################################################
# Figure 2D — transcript-count class by epithelial state
############################################################

states_present_D <- unique(as.character(seu2[[COL_STATE]][, 1]))
state_order_D <- state_order[state_order %in% states_present_D]
state_order_D <- c(state_order_D, setdiff(states_present_D, state_order_D))

meta_2D <- seu2@meta.data %>%
  rownames_to_column("cell_id") %>%
  mutate(
    epithelial_state = as.character(.data[[COL_STATE]]),
    count_class = as.character(.data[["count_class"]])
  ) %>%
  filter(!is.na(epithelial_state), !is.na(count_class)) %>%
  mutate(
    epithelial_state = factor(epithelial_state, levels = state_order_D),
    count_class = factor(count_class, levels = countclass_levels)
  )

df_2D <- meta_2D %>%
  count(epithelial_state, count_class, name = "n") %>%
  group_by(epithelial_state) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup()

p2D <- ggplot(df_2D, aes(x = epithelial_state, y = frac, fill = count_class)) +
  geom_col(width = 0.76, color = NA) +
  scale_fill_manual(
    values = pal_countclass,
    breaks = countclass_levels,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = c(0, 0),
    limits = c(0, 1)
  ) +
  scale_x_discrete(labels = state_labels[state_order_D]) +
  labs(
    x = NULL,
    y = "Transcript-count class (%)",
    fill = NULL
  ) +
  theme_cell(base_size = 24) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.title.y = element_text(margin = margin(r = 10)),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.text = element_text(size = 12),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.35, "cm"),
    legend.spacing.x  = unit(0.15, "cm")
  )

save_pdf_png(
  p2D,
  file.path(OUTDIR_FIG2, "Fig2D_transcript_count_class_by_state"),
  width = 10.8,
  height = 4.8
)

write.csv(
  df_2D,
  file.path(OUTDIR_FIG2, "Fig2D_transcript_count_class_by_state_data.csv"),
  row.names = FALSE
)

############################################################
# Optional Figure 2 ggplot-panel assembly
# Heatmap panel C is saved separately as ComplexHeatmap output.
############################################################

fig2_ggplot_panels <- (
  p2A /
    p2B /
    p2D
) +
  plot_layout(heights = c(1, 1, 0.9)) +
  plot_annotation(tag_levels = c("A")) &
  theme(plot.tag = element_text(face = "bold", size = 20))

save_pdf_png(
  fig2_ggplot_panels,
  file.path(OUTDIR_FIG2, "Figure2_ggplot_panels_A_B_D"),
  width = 11,
  height = 16
)

############################################################
# Figure S2
############################################################

############################################################
# Figure S2C — colonoid UMAP colored by epithelial state
# S2A is schematic generated separately.
############################################################

emb_state <- as.data.frame(Embeddings(seu, reduction = UMAP_RED))
colnames(emb_state)[1:2] <- c("UMAP_1", "UMAP_2")

emb_state$Status <- seu@meta.data[[COL_COND]]
emb_state$timepoint <- seu@meta.data[[COL_TIME]]
emb_state$inflamed_celltype <- seu@meta.data[[COL_STATE]]

emb_state <- emb_state %>%
  mutate(
    Status = factor(Status, levels = c("Mock", "CDI")),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    inflamed_celltype = factor(inflamed_celltype, levels = state_order)
  ) %>%
  filter(
    !is.na(Status),
    !is.na(timepoint),
    !is.na(inflamed_celltype),
    is.finite(UMAP_1),
    is.finite(UMAP_2)
  )

pad_x <- 0.05 * diff(range(emb_state$UMAP_1, na.rm = TRUE))
pad_y <- 0.05 * diff(range(emb_state$UMAP_2, na.rm = TRUE))

xlim_all <- range(emb_state$UMAP_1, na.rm = TRUE) + c(-pad_x, pad_x)
ylim_all <- range(emb_state$UMAP_2, na.rm = TRUE) + c(-pad_y, pad_y)

state_draw_order <- emb_state %>%
  count(inflamed_celltype, name = "n") %>%
  arrange(desc(n)) %>%
  pull(inflamed_celltype)

emb_state <- emb_state %>%
  mutate(
    inflamed_celltype = factor(inflamed_celltype, levels = state_draw_order)
  ) %>%
  arrange(inflamed_celltype)

pS2C <- ggplot(
  emb_state,
  aes(x = UMAP_1, y = UMAP_2, color = inflamed_celltype)
) +
  geom_point(size = 0.06, alpha = 0.75) +
  facet_grid(
    rows = vars(timepoint),
    cols = vars(Status)
  ) +
  scale_color_manual(
    values = pal_state,
    limits = state_order,
    labels = state_labels[state_order],
    drop = FALSE,
    name = NULL
  ) +
  coord_cartesian(xlim = xlim_all, ylim = ylim_all, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(face = "bold", size = 22),
    strip.text.y.right = element_text(
      angle = 0,
      face = "bold",
      size = 22,
      margin = margin(l = 6)
    ),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 22),
    legend.key.size = unit(0.35, "cm"),
    panel.spacing.x = unit(0.08, "in"),
    panel.spacing.y = unit(0.10, "in"),
    plot.margin = margin(5, 5, 14, 5)
  ) +
  guides(
    color = guide_legend(
      nrow = 5,
      byrow = TRUE,
      override.aes = list(size = 3, alpha = 1)
    )
  )

save_pdf_png(
  pS2C,
  file.path(OUTDIR_S2, "FigS2C_colonoid_UMAP_by_epithelial_state"),
  width = 7,
  height = 7.2
)

############################################################
# Load external metadata-only files for Figure S2B/S2D/S2E
############################################################

metadata_files <- tibble::tribble(
  ~dataset, ~path,
  "Triana", file.path(META_DIR, "Triana_metadata.rds"),
  "Parikh", file.path(META_DIR, "Parikh_metadata.rds")
)

meta_ext <- map2_dfr(
  metadata_files$path,
  metadata_files$dataset,
  function(path, dataset_name) {
    message("Reading metadata: ", path)
    md <- readRDS(path)
    md <- as.data.frame(md)
    
    if (!"dataset" %in% colnames(md)) {
      md$dataset <- dataset_name
    }
    
    add_standard_columns(md)
  }
)

parikh_text <- paste(
  as.character(meta_ext$sample_display),
  if ("Health" %in% colnames(meta_ext)) as.character(meta_ext$Health) else "",
  if ("orig.ident" %in% colnames(meta_ext)) as.character(meta_ext$orig.ident) else "",
  if ("Status" %in% colnames(meta_ext)) as.character(meta_ext$Status) else "",
  sep = " "
)

meta_ext <- meta_ext %>%
  mutate(
    dataset = factor(dataset, levels = c("Triana", "Parikh")),
    sample_display = as.character(sample_display),
    condition = as.character(condition),
    
    condition = case_when(
      dataset == "Triana" & str_detect(sample_display, regex("Mock", ignore_case = TRUE)) ~ "Mock",
      dataset == "Triana" & str_detect(sample_display, regex("Infected|SARS|COVID|12h|24h", ignore_case = TRUE)) ~ "SARS-CoV-2",
      
      dataset == "Parikh" & str_detect(parikh_text, regex("healthy", ignore_case = TRUE)) ~ "Healthy",
      dataset == "Parikh" & str_detect(parikh_text, regex("noninflamed|non[-_ ]?inflamed|non inflamed", ignore_case = TRUE)) ~ "Non-inflamed IBD",
      dataset == "Parikh" & str_detect(parikh_text, regex("inflamed", ignore_case = TRUE)) ~ "Inflamed IBD",
      
      is.na(condition) | condition %in% c("NA", "Other", "") ~ NA_character_,
      
      TRUE ~ condition
    ),
    
    condition = factor(
      condition,
      levels = c(
        "Healthy",
        "Non-inflamed IBD",
        "Inflamed IBD",
        "Mock",
        "SARS-CoV-2"
      )
    ),
    
    reference_state = factor(
      reference_state,
      levels = c("Healthy", "Non-inflamed IBD", "Inflamed IBD", "Not labeled")
    ),
    
    celltype_std = factor(
      celltype_std,
      levels = c(state_order, "Other")
    ),
    
    transcript_class = factor(
      transcript_class,
      levels = countclass_levels_external
    )
  ) %>%
  filter(!is.na(condition)) %>%
  mutate(
    sample_display = ifelse(
      is.na(sample_display) | sample_display %in% c("NA", "Other", ""),
      as.character(condition),
      sample_display
    )
  )

saveRDS(
  meta_ext,
  file.path(OUTDIR_S2, "FigureS2_external_metadata_combined_METADATA_ONLY.rds")
)

write.csv(
  meta_ext,
  file.path(OUTDIR_S2, "FigureS2_external_metadata_combined_METADATA_ONLY.csv"),
  row.names = FALSE
)

############################################################
# Figure S2B — external reference-state matching
############################################################

df_S2B <- meta_ext %>%
  count(dataset, condition, reference_state, name = "n") %>%
  group_by(dataset, condition) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup() %>%
  mutate(
    dataset = as.character(dataset),
    condition = as.character(condition),
    
    dataset_label = case_when(
      dataset == "Triana" ~ "Triana et al.\nantibiotic-treated\nhuman colonoid",
      dataset == "Parikh" ~ "Parikh et al.\nhuman colon\ntissue",
      TRUE ~ dataset
    ),
    dataset_label = factor(
      dataset_label,
      levels = c(
        "Triana et al.\nantibiotic-treated\nhuman colonoid",
        "Parikh et al.\nhuman colon\ntissue"
      )
    ),
    
    x_pos = case_when(
      dataset == "Triana" & condition == "Mock" ~ 1.23,
      dataset == "Triana" & condition == "SARS-CoV-2" ~ 1.68,
      dataset == "Parikh" & condition == "Healthy" ~ 1.00,
      dataset == "Parikh" & condition == "Non-inflamed IBD" ~ 1.45,
      dataset == "Parikh" & condition == "Inflamed IBD" ~ 1.90,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(x_pos))

pS2B <- ggplot(df_S2B, aes(x = x_pos, y = frac, fill = reference_state)) +
  geom_col(width = 0.34, color = "white", linewidth = 0.25) +
  facet_wrap(~ dataset_label, nrow = 1, scales = "free_x") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  ggh4x::facetted_pos_scales(
    x = list(
      dataset_label == "Triana et al.\nantibiotic-treated\nhuman colonoid" ~
        scale_x_continuous(
          limits = c(0.72, 2.18),
          breaks = c(1.23, 1.68),
          labels = c("Mock", "Infected")
        ),
      dataset_label == "Parikh et al.\nhuman colon\ntissue" ~
        scale_x_continuous(
          limits = c(0.72, 2.18),
          breaks = c(1.00, 1.45, 1.90),
          labels = c("Healthy", "Non-inflamed", "Inflamed")
        )
    )
  ) +
  scale_fill_manual(
    values = ref_colors,
    breaks = c("Healthy", "Non-inflamed IBD", "Inflamed IBD"),
    name = "Reference",
    drop = FALSE
  ) +
  labs(x = NULL, y = "% Cells matched\nto reference") +
  theme_cell(base_size = 22) +
  theme(
    strip.background = element_rect(fill = "white", color = "grey75", linewidth = 0),
    strip.text = element_text(face = "bold", size = 22, lineheight = 0.95),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    panel.spacing.x = unit(0.25, "in"),
    axis.text.x = element_text(size = 22),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 22),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_text(size = 22, face = "plain"),
    legend.text = element_text(size = 22),
    legend.key.size = unit(0.35, "cm"),
    legend.spacing.x = unit(0.02, "cm")
  ) +
  guides(
    fill = guide_legend(
      title = "Reference",
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      byrow = TRUE,
      keywidth = unit(0.35, "cm"),
      keyheight = unit(0.35, "cm")
    )
  )

save_pdf_png(
  pS2B,
  file.path(OUTDIR_S2, "FigS2B_external_reference_matching_Triana_Parikh"),
  width = 11,
  height = 5.8
)

write.csv(
  df_S2B,
  file.path(OUTDIR_S2, "FigS2B_external_reference_matching_data.csv"),
  row.names = FALSE
)

############################################################
# Figure S2D — external predicted epithelial cell type composition
############################################################

df_S2D <- meta_ext %>%
  filter(!is.na(celltype_std), celltype_std != "Other") %>%
  count(dataset, condition, celltype_std, name = "n") %>%
  group_by(dataset, condition) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup() %>%
  mutate(
    dataset = as.character(dataset),
    condition = as.character(condition),
    
    dataset_label = case_when(
      dataset == "Triana" ~ "Triana et al.\nantibiotic-treated\nhuman colonoid",
      dataset == "Parikh" ~ "Parikh et al.\nhuman colon\ntissue",
      TRUE ~ dataset
    ),
    dataset_label = factor(
      dataset_label,
      levels = c(
        "Triana et al.\nantibiotic-treated\nhuman colonoid",
        "Parikh et al.\nhuman colon\ntissue"
      )
    ),
    
    x_pos = case_when(
      dataset == "Triana" & condition == "Mock" ~ 1.23,
      dataset == "Triana" & condition == "SARS-CoV-2" ~ 1.68,
      dataset == "Parikh" & condition == "Healthy" ~ 1.00,
      dataset == "Parikh" & condition == "Non-inflamed IBD" ~ 1.45,
      dataset == "Parikh" & condition == "Inflamed IBD" ~ 1.90,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(x_pos))

pS2D <- ggplot(df_S2D, aes(x = x_pos, y = frac, fill = celltype_std)) +
  geom_col(width = 0.34, color = "white", linewidth = 0.15) +
  facet_wrap(~ dataset_label, nrow = 1, scales = "free_x") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  ggh4x::facetted_pos_scales(
    x = list(
      dataset_label == "Triana et al.\nantibiotic-treated\nhuman colonoid" ~
        scale_x_continuous(
          limits = c(0.72, 2.18),
          breaks = c(1.23, 1.68),
          labels = c("Mock", "Infected")
        ),
      dataset_label == "Parikh et al.\nhuman colon\ntissue" ~
        scale_x_continuous(
          limits = c(0.72, 2.18),
          breaks = c(1.00, 1.45, 1.90),
          labels = c("Healthy", "Non-inflamed", "Inflamed")
        )
    )
  ) +
  scale_fill_manual(
    values = pal_state,
    breaks = state_order,
    labels = state_labels[state_order],
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Predicted epithelial\ncell type (%)",
    fill = NULL
  ) +
  theme_cell(base_size = 22) +
  theme(
    strip.background = element_rect(fill = "white", color = "grey75", linewidth = 0),
    strip.text = element_text(face = "bold", size = 22, lineheight = 0.95),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    panel.spacing.x = unit(0.25, "in"),
    axis.text.x = element_text(size = 22),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 22),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.text = element_text(size = 16),
    legend.key.size = unit(0.35, "cm"),
    legend.spacing.x = unit(0.02, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  ) +
  guides(
    fill = guide_legend(
      nrow = 4,
      byrow = TRUE,
      title = NULL,
      keywidth = unit(0.35, "cm"),
      keyheight = unit(0.35, "cm")
    )
  )

save_pdf_png(
  pS2D,
  file.path(OUTDIR_S2, "FigS2D_external_celltype_composition_Triana_Parikh"),
  width = 11,
  height = 6.2
)

write.csv(
  df_S2D,
  file.path(OUTDIR_S2, "FigS2D_external_celltype_composition_data.csv"),
  row.names = FALSE
)

############################################################
# Figure S2E — external transcript-count class by epithelial cell type
############################################################

df_S2E <- meta_ext %>%
  filter(
    !is.na(transcript_class),
    !is.na(celltype_std),
    celltype_std != "Other"
  ) %>%
  count(dataset, condition, celltype_std, transcript_class, name = "n") %>%
  group_by(dataset, condition, celltype_std) %>%
  mutate(frac = n / sum(n)) %>%
  ungroup() %>%
  mutate(
    celltype_std = factor(celltype_std, levels = state_order),
    condition = as.character(condition)
  )

plot_tx_dataset <- function(df, dataset_name, title_text, cond_levels, cond_labels = cond_levels) {
  
  df_use <- df %>%
    filter(dataset == dataset_name) %>%
    mutate(
      condition = factor(condition, levels = cond_levels, labels = cond_labels)
    )
  
  ggplot(df_use, aes(x = celltype_std, y = frac, fill = transcript_class)) +
    geom_col(width = 0.76, color = "white", linewidth = 0.15) +
    facet_wrap(~ condition, ncol = 1) +
    scale_fill_manual(
      values = pal_countclass_external,
      breaks = countclass_levels_external,
      drop = FALSE
    ) +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      limits = c(0, 1),
      expand = c(0, 0)
    ) +
    scale_x_discrete(labels = state_labels[state_order]) +
    labs(
      title = title_text,
      x = NULL,
      y = "Transcript-count\nclass (%)",
      fill = NULL
    ) +
    theme_cell(base_size = 22) +
    theme(
      plot.title = element_text(face = "bold", size = 22, hjust = 0.5, lineheight = 0.95),
      strip.background = element_rect(fill = "white", color = "grey75", linewidth = 0),
      strip.text = element_text(face = "bold", size = 18),
      panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
      panel.spacing.y = unit(0.12, "in"),
      axis.text.x = element_text(size = 11, angle = 60, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 16),
      axis.title.y = element_text(size = 20, margin = margin(r = 8)),
      legend.position = "bottom",
      legend.text = element_text(size = 18),
      legend.key.size = unit(0.45, "cm")
    ) +
    guides(fill = guide_legend(nrow = 1, byrow = TRUE, title = NULL))
}

p_tx_triana <- plot_tx_dataset(
  df_S2E,
  dataset_name = "Triana",
  title_text = "Triana et al.\nantibiotic-treated\nhuman colonoid",
  cond_levels = c("Mock", "SARS-CoV-2"),
  cond_labels = c("Mock", "Infected")
)

p_tx_parikh <- plot_tx_dataset(
  df_S2E,
  dataset_name = "Parikh",
  title_text = "Parikh et al.\nhuman colon\ntissue",
  cond_levels = c("Healthy", "Non-inflamed IBD", "Inflamed IBD"),
  cond_labels = c("Healthy", "Non-inflamed", "Inflamed")
)

pS2E <- p_tx_triana + p_tx_parikh +
  plot_layout(guides = "collect", widths = c(1, 1.15)) &
  theme(legend.position = "bottom")

save_pdf_png(
  pS2E,
  file.path(OUTDIR_S2, "FigS2E_external_hecto_kilo_by_celltype_Triana_Parikh"),
  width = 13,
  height = 7.5
)

write.csv(
  df_S2E,
  file.path(OUTDIR_S2, "FigS2E_external_transcript_class_by_celltype_data.csv"),
  row.names = FALSE
)

############################################################
# Optional Figure S2 R-generated assembly
# Excludes schematic panel A.
############################################################

figS2_R_panels <- (
  pS2B /
    pS2C /
    pS2D /
    pS2E
) +
  plot_layout(heights = c(0.85, 1.15, 0.95, 1.15)) +
  plot_annotation(tag_levels = "B") &
  theme(plot.tag = element_text(face = "bold", size = 20))

save_pdf_png(
  figS2_R_panels,
  file.path(OUTDIR_S2, "FigureS2_R_generated_panels_B_to_E"),
  width = 14,
  height = 22
)

############################################################
# Finished
############################################################

cat("\nSaved Figure 2 outputs to:\n", OUTDIR_FIG2, "\n")
cat("\nSaved Figure S2 outputs to:\n", OUTDIR_S2, "\n")
cat("\nFigure 2C heatmap saved separately as ComplexHeatmap PDF/PNG.\n")
cat("Figure S2A schematic should be generated separately.\n")