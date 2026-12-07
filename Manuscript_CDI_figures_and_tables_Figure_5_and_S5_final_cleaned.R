# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# Figure 5 and Figure S5
#
# Figure 5
#   A. M-like cell identity across clusters/timepoints/status
#   B. Tuft-like cell identity across clusters/timepoints/status
#   C. CCL20-associated GO enrichment heatmap
#
# Figure S5
#   A. Transcript-count class composition across clusters
#   B. High-mito fraction across clusters
#   C. Transcript-count class composition among high-mito cells
#   D. CDI severity/inflammatory marker dot plot
#   E. Non-CCL20 GO category heatmap
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(tibble)
  library(readr)
  library(grid)
})

# ==========================================================
# 0) INPUT / OUTPUT
# ==========================================================

SEURAT_RDS <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/exp3_exp4_4_15_25_timepoints_deca_hecto_kiloscript_Crypt_Axis_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_rpt_seurat_February2026_5.rds")

GO_FILE <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/Figure5_state_time_replicate_DEG/GO_overlap_between_replicates_by_state_time_direction.csv")

OUT_DIR <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures/Figure5_FigureS5_submission_clean")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(SEURAT_RDS)
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- JoinLayers(seu)
}
DefaultAssay(seu) <- "RNA"

ggsave_both <- function(plot, filename_base, width, height, dpi = 600) {
  ggsave(
    filename = file.path(OUT_DIR, paste0(filename_base, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    useDingbats = FALSE
  )
  ggsave(
    filename = file.path(OUT_DIR, paste0(filename_base, ".png")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
}

# ==========================================================
# 1) SETTINGS
# ==========================================================

COL_STATUS     <- "Status"
COL_TIME       <- "timepoint"
COL_SAMPLE     <- "colonoid_sample"
COL_CELLTYPE   <- "inflamed_celltype"
COL_STATE_FULL <- "cluster_state"
COL_STATE_FIG3 <- "cluster_state_fig3"
COL_CLASS      <- "detected_genes"
COL_MITO       <- "mitoRatio"

TIME_LEVELS   <- c("4h", "15h", "25h")
STATUS_LEVELS <- c("Mock", "CDI")
MITO_HIGH_CUTOFF <- 0.40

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

# Figure 5/S5 order used in final panels
state_order_fig5 <- c(
  "Col I",
  "Col III",
  "Reg Prog",
  "Mature Col",
  "M-like",
  "Secretory",
  "Col II",
  "Tuft-like"
)

pal_condition <- c(
  "Mock" = "grey78",
  "CDI"  = "#330066"
)

pal_dhk <- c(
  "Decascript"  = "#ECECEC",
  "Hectoscript" = "#8A8A8A",
  "Kiloscript"  = "#1F1F1F"
)

# ==========================================================
# 2) METADATA CLEANUP
# ==========================================================

if (!COL_STATE_FIG3 %in% colnames(seu@meta.data)) {
  if (!COL_STATE_FULL %in% colnames(seu@meta.data)) {
    stop("Neither cluster_state_fig3 nor cluster_state found in metadata.")
  }
  seu@meta.data[[COL_STATE_FIG3]] <- unname(
    label_map_fig3[as.character(seu@meta.data[[COL_STATE_FULL]])]
  )
}

required_meta <- c(
  COL_STATUS,
  COL_TIME,
  COL_SAMPLE,
  COL_CELLTYPE,
  COL_STATE_FIG3,
  COL_CLASS,
  COL_MITO
)
missing_meta <- setdiff(required_meta, colnames(seu@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing required metadata columns: ", paste(missing_meta, collapse = ", "))
}

seu@meta.data[[COL_STATUS]] <- factor(
  as.character(seu@meta.data[[COL_STATUS]]),
  levels = STATUS_LEVELS
)
seu@meta.data[[COL_TIME]] <- factor(
  as.character(seu@meta.data[[COL_TIME]]),
  levels = TIME_LEVELS
)
seu@meta.data[[COL_STATE_FIG3]] <- factor(
  as.character(seu@meta.data[[COL_STATE_FIG3]]),
  levels = state_order_fig5
)

meta_base <- seu@meta.data %>%
  as_tibble(rownames = "cell") %>%
  mutate(
    Status = factor(as.character(.data[[COL_STATUS]]), levels = STATUS_LEVELS),
    timepoint = factor(as.character(.data[[COL_TIME]]), levels = TIME_LEVELS),
    cluster_state_fig3 = factor(as.character(.data[[COL_STATE_FIG3]]), levels = state_order_fig5),
    colonoid_sample = as.character(.data[[COL_SAMPLE]]),
    inflamed_celltype = as.character(.data[[COL_CELLTYPE]]),
    detected_genes = as.character(.data[[COL_CLASS]]),
    mitoRatio = as.numeric(.data[[COL_MITO]]),
    transcript_class = case_when(
      str_detect(detected_genes, regex("deca",  ignore_case = TRUE)) ~ "Decascript",
      str_detect(detected_genes, regex("hecto", ignore_case = TRUE)) ~ "Hectoscript",
      str_detect(detected_genes, regex("kilo",  ignore_case = TRUE)) ~ "Kiloscript",
      TRUE ~ NA_character_
    ),
    transcript_class = factor(transcript_class, levels = c("Decascript", "Hectoscript", "Kiloscript")),
    high_mito = mitoRatio > MITO_HIGH_CUTOFF,
    is_m_like = str_detect(inflamed_celltype, regex("m-like|microfold", ignore_case = TRUE)),
    is_tuft_like = str_detect(inflamed_celltype, regex("tuft", ignore_case = TRUE))
  ) %>%
  filter(
    !is.na(Status),
    !is.na(timepoint),
    !is.na(cluster_state_fig3),
    !is.na(colonoid_sample),
    !is.na(inflamed_celltype),
    !is.na(transcript_class),
    !is.na(mitoRatio)
  )

write_csv(
  tibble(inflamed_celltype = sort(unique(meta_base$inflamed_celltype))),
  file.path(OUT_DIR, "observed_inflamed_celltype_labels.csv")
)

# ==========================================================
# 3) THEMES
# ==========================================================

theme_fig5_box <- theme_classic(base_size = 22) +
  theme(
    strip.background = element_blank(),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 22, margin = margin(l = 8)),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    panel.spacing.y = unit(0.12, "in"),
    axis.text.x = element_text(size = 22, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 22),
    axis.title.y = element_text(size = 22, margin = margin(r = 8)),
    axis.title.x = element_blank(),
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 22),
    plot.title = element_text(face = "bold", size = 22)
  )

theme_heat <- theme_classic(base_size = 22) +
  theme(
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.45),
    strip.text.x = element_text(face = "bold", size = 22),
    axis.text.x = element_text(size = 22, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 22),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.6),
    panel.spacing.x = unit(0.14, "in"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    legend.key.width = unit(1.8, "cm"),
    legend.key.height = unit(0.35, "cm"),
    plot.title = element_text(face = "bold", size = 22)
  )

theme_s5 <- theme_classic(base_size = 22) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(face = "bold", size = 22),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 22, margin = margin(l = 8)),
    axis.text.x = element_text(size = 22, angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 22),
    axis.title = element_text(size = 22),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.6),
    panel.spacing.x = unit(0.10, "in"),
    panel.spacing.y = unit(0.28, "in"),
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    plot.title = element_text(face = "bold", size = 22)
  )

# ==========================================================
# 4) FIGURE 5 PANEL A — M-like identity
# ==========================================================

fig5A_df <- meta_base %>%
  group_by(Status, timepoint, colonoid_sample, cluster_state_fig3) %>%
  summarise(
    n_cells = n(),
    n_m_like = sum(is_m_like, na.rm = TRUE),
    pct_m_like = 100 * n_m_like / n_cells,
    .groups = "drop"
  ) %>%
  mutate(
    cluster_state_fig3 = factor(as.character(cluster_state_fig3), levels = state_order_fig5),
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    Status = factor(as.character(Status), levels = STATUS_LEVELS)
  )

p5A <- ggplot(fig5A_df, aes(x = cluster_state_fig3, y = pct_m_like, fill = Status)) +
  geom_boxplot(
    width = 0.72,
    outlier.shape = NA,
    alpha = 0.88,
    position = position_dodge(width = 0.78),
    linewidth = 0.35
  ) +
  geom_point(
    aes(color = Status),
    position = position_jitterdodge(jitter.width = 0.14, dodge.width = 0.78),
    size = 1.8,
    alpha = 0.9
  ) +
  facet_grid(rows = vars(timepoint)) +
  scale_fill_manual(values = pal_condition, drop = FALSE) +
  scale_color_manual(values = pal_condition, guide = "none", drop = FALSE) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08)),
    labels = label_number(accuracy = 1)
  ) +
  labs(
    x = NULL,
    y = "% M-like cells within cluster",
    fill = "Status"
  ) +
  theme_fig5_box +
  theme(legend.position = "top")

write_csv(fig5A_df, file.path(OUT_DIR, "Figure5A_M_like_identity_source_data.csv"))

# ==========================================================
# 5) FIGURE 5 PANEL B — Tuft-like identity
# ==========================================================

fig5B_df <- meta_base %>%
  group_by(Status, timepoint, colonoid_sample, cluster_state_fig3) %>%
  summarise(
    n_cells = n(),
    n_tuft_like = sum(is_tuft_like, na.rm = TRUE),
    pct_tuft_like = 100 * n_tuft_like / n_cells,
    .groups = "drop"
  ) %>%
  mutate(
    cluster_state_fig3 = factor(as.character(cluster_state_fig3), levels = state_order_fig5),
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    Status = factor(as.character(Status), levels = STATUS_LEVELS)
  )

p5B <- ggplot(fig5B_df, aes(x = cluster_state_fig3, y = pct_tuft_like, fill = Status)) +
  geom_boxplot(
    width = 0.72,
    outlier.shape = NA,
    alpha = 0.88,
    position = position_dodge(width = 0.78),
    linewidth = 0.35
  ) +
  geom_point(
    aes(color = Status),
    position = position_jitterdodge(jitter.width = 0.14, dodge.width = 0.78),
    size = 1.8,
    alpha = 0.9
  ) +
  facet_grid(rows = vars(timepoint)) +
  scale_fill_manual(values = pal_condition, drop = FALSE) +
  scale_color_manual(values = pal_condition, guide = "none", drop = FALSE) +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08)),
    labels = label_number(accuracy = 1)
  ) +
  labs(
    x = NULL,
    y = "% tuft-like cells within cluster",
    fill = "Status"
  ) +
  theme_fig5_box +
  theme(legend.position = "top")

write_csv(fig5B_df, file.path(OUT_DIR, "Figure5B_tuft_like_identity_source_data.csv"))

# ==========================================================
# 6) FIGURE 5 PANEL C — CCL20-associated GO heatmap
# ==========================================================

go_all <- read_csv(GO_FILE, show_col_types = FALSE)

required_go_cols <- c(
  "timepoint",
  "cluster_state_fig3",
  "Description",
  "direction",
  "p.adjust",
  "geneID",
  "Count"
)
missing_go_cols <- setdiff(required_go_cols, colnames(go_all))
if (length(missing_go_cols) > 0) {
  stop("Missing required columns in GO file: ", paste(missing_go_cols, collapse = ", "))
}

go_terms_ccl20 <- c(
  "response to molecule of bacterial origin",
  "pattern recognition receptor signaling pathway",
  "activation of innate immune response",
  "positive regulation of immune effector process",
  "leukocyte migration",
  "lymphocyte migration",
  "T cell migration",
  "chemotaxis",
  "inflammatory response to wounding",
  "wound healing",
  "mesenchymal cell migration",
  "mesenchymal cell differentiation",
  "mitotic cytokinesis",
  "biological process involved in interaction with host"
)

go_term_labels <- c(
  "response to molecule of bacterial origin" = "Bacterial response",
  "pattern recognition receptor signaling pathway" = "PRR signaling",
  "activation of innate immune response" = "Innate activation",
  "positive regulation of immune effector process" = "Immune activation",
  "leukocyte migration" = "Leukocyte migration",
  "lymphocyte migration" = "Lymphocyte migration",
  "T cell migration" = "T cell migration",
  "chemotaxis" = "Chemotaxis",
  "inflammatory response to wounding" = "Inflammation (wounding)",
  "wound healing" = "Wound healing",
  "mesenchymal cell migration" = "Mesenchymal migration",
  "mesenchymal cell differentiation" = "Mesenchymal differentiation",
  "mitotic cytokinesis" = "Mitotic cytokinesis",
  "biological process involved in interaction with host" = "Host interaction"
)

go_term_label_order <- unname(go_term_labels[go_terms_ccl20])

go_ccl20_plot <- go_all %>%
  filter(Description %in% go_terms_ccl20) %>%
  mutate(
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    cluster_state_fig3 = factor(as.character(cluster_state_fig3), levels = state_order_fig5),
    Description = as.character(Description),
    Description_short = unname(go_term_labels[Description]),
    signed_log10p = case_when(
      direction == "up_in_CDI"   ~ -log10(p.adjust),
      direction == "down_in_CDI" ~  log10(p.adjust),
      TRUE ~ NA_real_
    )
  ) %>%
  group_by(timepoint, cluster_state_fig3, Description, Description_short) %>%
  slice_max(order_by = abs(signed_log10p), n = 1, with_ties = FALSE) %>%
  ungroup()

go_ccl20_full <- expand_grid(
  timepoint = factor(TIME_LEVELS, levels = TIME_LEVELS),
  cluster_state_fig3 = factor(state_order_fig5, levels = state_order_fig5),
  Description = go_terms_ccl20
) %>%
  mutate(Description_short = unname(go_term_labels[Description])) %>%
  left_join(
    go_ccl20_plot %>%
      select(timepoint, cluster_state_fig3, Description, signed_log10p, p.adjust, direction, geneID, Count),
    by = c("timepoint", "cluster_state_fig3", "Description")
  ) %>%
  mutate(
    Description_short = factor(Description_short, levels = rev(go_term_label_order))
  )

p5C <- ggplot(go_ccl20_full, aes(x = cluster_state_fig3, y = Description_short, fill = signed_log10p)) +
  geom_tile(color = "white", linewidth = 0.35) +
  facet_wrap(~timepoint, nrow = 1) +
  scale_fill_gradient2(
    low = "#2B6CB0",
    mid = "white",
    high = "#B22222",
    midpoint = 0,
    limits = c(-5, 5),
    breaks = c(-5, -2.5, 0, 2.5, 5),
    labels = c("-5", "-2.5", "0", "2.5", "5"),
    oob = squish,
    na.value = "#FAFAFA",
    name = expression(paste("Signed ", -log[10], "(adjusted p)"))
  ) +
  labs(x = NULL, y = NULL) +
  theme_heat +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = unit(6, "cm"),
      barheight = unit(0.35, "cm"),
      ticks = TRUE
    )
  )

write_csv(go_ccl20_full, file.path(OUT_DIR, "Figure5C_CCL20_linked_GO_source_data.csv"))

# ==========================================================
# 7) ASSEMBLE FIGURE 5
# ==========================================================

fig5 <- (p5A | p5B) / p5C +
  plot_layout(heights = c(1, 1.05), widths = c(1, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "top",
    plot.tag = element_text(face = "bold", size = 28)
  )

ggsave_both(fig5, "Figure5_main_clean", width = 14, height = 13)
ggsave_both(p5A, "Figure5A_M_like_identity", width = 6.8, height = 7.5)
ggsave_both(p5B, "Figure5B_tuft_like_identity", width = 6.8, height = 7.5)
ggsave_both(p5C, "Figure5C_CCL20_linked_GO", width = 12, height = 6.5)

# ==========================================================
# 8) FIGURE S5 PANEL A — Transcript-count class composition
# ==========================================================

dhk_state_df <- meta_base %>%
  count(timepoint, Status, cluster_state_fig3, transcript_class, name = "n") %>%
  group_by(timepoint, Status, cluster_state_fig3) %>%
  mutate(
    pct_cells = 100 * n / sum(n),
    total_cells = sum(n)
  ) %>%
  ungroup()

pS5A <- ggplot(dhk_state_df, aes(x = cluster_state_fig3, y = pct_cells, fill = transcript_class)) +
  geom_col(width = 0.72, color = NA) +
  facet_grid(rows = vars(timepoint), cols = vars(Status)) +
  scale_fill_manual(values = pal_dhk, drop = FALSE, name = NULL) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Cells (%)") +
  theme_s5 +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 1))

write_csv(dhk_state_df, file.path(OUT_DIR, "FigureS5A_DHK_composition_source_data.csv"))

# ==========================================================
# 9) FIGURE S5 PANEL B — High-mito fraction
# ==========================================================

mito_pct_df <- meta_base %>%
  group_by(timepoint, Status, cluster_state_fig3) %>%
  summarise(
    n_cells = n(),
    n_high_mito = sum(high_mito, na.rm = TRUE),
    pct_high_mito = 100 * n_high_mito / n_cells,
    mean_mitoRatio = mean(mitoRatio, na.rm = TRUE),
    median_mitoRatio = median(mitoRatio, na.rm = TRUE),
    .groups = "drop"
  )

pS5B <- ggplot(mito_pct_df, aes(x = cluster_state_fig3, y = pct_high_mito, fill = Status)) +
  geom_col(width = 0.72, color = "grey35", linewidth = 0.2) +
  facet_grid(rows = vars(timepoint), cols = vars(Status)) +
  scale_fill_manual(values = pal_condition, guide = "none") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08)),
    labels = label_number(accuracy = 1)
  ) +
  labs(x = NULL, y = "High-mito cells (%)") +
  theme_s5

write_csv(mito_pct_df, file.path(OUT_DIR, "FigureS5B_high_mito_fraction_source_data.csv"))

# ==========================================================
# 10) FIGURE S5 PANEL C — Transcript-count class among high-mito cells
# ==========================================================

high_mito_dhk_df <- meta_base %>%
  filter(high_mito) %>%
  count(timepoint, Status, cluster_state_fig3, transcript_class, name = "n") %>%
  group_by(timepoint, Status, cluster_state_fig3) %>%
  mutate(
    pct_high_mito_cells = 100 * n / sum(n),
    total_high_mito_cells = sum(n)
  ) %>%
  ungroup()

high_mito_dhk_full <- expand_grid(
  timepoint = factor(TIME_LEVELS, levels = TIME_LEVELS),
  Status = factor(STATUS_LEVELS, levels = STATUS_LEVELS),
  cluster_state_fig3 = factor(state_order_fig5, levels = state_order_fig5),
  transcript_class = factor(c("Decascript", "Hectoscript", "Kiloscript"), levels = c("Decascript", "Hectoscript", "Kiloscript"))
) %>%
  left_join(
    high_mito_dhk_df,
    by = c("timepoint", "Status", "cluster_state_fig3", "transcript_class")
  ) %>%
  mutate(
    n = replace_na(n, 0),
    pct_high_mito_cells = replace_na(pct_high_mito_cells, 0),
    total_high_mito_cells = replace_na(total_high_mito_cells, 0)
  )

pS5C <- ggplot(high_mito_dhk_full, aes(x = cluster_state_fig3, y = pct_high_mito_cells, fill = transcript_class)) +
  geom_col(width = 0.72, color = NA) +
  facet_grid(rows = vars(timepoint), cols = vars(Status)) +
  scale_fill_manual(values = pal_dhk, drop = FALSE, name = NULL) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "High-mito cells (%)") +
  theme_s5 +
  theme(legend.position = "bottom") +
  guides(fill = guide_legend(nrow = 1))

write_csv(high_mito_dhk_full, file.path(OUT_DIR, "FigureS5C_high_mito_DHK_source_data.csv"))

# ==========================================================
# 11) FIGURE S5 PANEL D — Marker dot plot
# ==========================================================

markers_s5 <- c("CXCL8", "TNF", "IL1B", "IL15", "CCL20")
missing_markers <- setdiff(markers_s5, rownames(seu))
if (length(missing_markers) > 0) {
  stop("Markers not found in Seurat object: ", paste(missing_markers, collapse = ", "))
}

marker_df <- FetchData(seu, vars = c(COL_STATUS, COL_TIME, COL_STATE_FIG3, markers_s5)) %>%
  rownames_to_column("cell") %>%
  as_tibble() %>%
  rename(
    Status = all_of(COL_STATUS),
    timepoint = all_of(COL_TIME),
    cluster_state_fig3 = all_of(COL_STATE_FIG3)
  ) %>%
  mutate(
    Status = factor(as.character(Status), levels = STATUS_LEVELS),
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    cluster_state_fig3 = factor(as.character(cluster_state_fig3), levels = state_order_fig5)
  ) %>%
  pivot_longer(cols = all_of(markers_s5), names_to = "gene", values_to = "expr") %>%
  mutate(gene = factor(gene, levels = rev(markers_s5))) %>%
  group_by(Status, timepoint, cluster_state_fig3, gene) %>%
  summarise(
    n_cells = n(),
    pct_expr = 100 * mean(expr > 0, na.rm = TRUE),
    avg_expr = mean(expr, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(gene) %>%
  mutate(
    avg_expr_scaled = as.numeric(scale(avg_expr)),
    avg_expr_scaled = pmax(pmin(avg_expr_scaled, 2), -2)
  ) %>%
  ungroup()

pS5D <- ggplot(marker_df, aes(x = cluster_state_fig3, y = gene)) +
  geom_point(aes(size = pct_expr, color = avg_expr_scaled), alpha = 0.95) +
  facet_grid(rows = vars(timepoint), cols = vars(Status)) +
  scale_size_continuous(range = c(0.4, 6.5), limits = c(0, NA), name = "% expressing") +
  scale_color_gradient2(
    low = "#2B6CB0",
    mid = "white",
    high = "#B22222",
    midpoint = 0,
    limits = c(-2, 2),
    oob = squish,
    name = "Scaled average\nexpression"
  ) +
  labs(x = NULL, y = NULL) +
  theme_s5 +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "vertical",
    legend.box.spacing = unit(0.12, "cm"),
    legend.spacing.y = unit(0.12, "cm"),
    legend.margin = margin(t = -2, b = 2),
    legend.key.width = unit(1, "cm"),
    legend.key.height = unit(0.32, "cm"),
    plot.margin = margin(t = 5, r = 5, b = 8, l = 5)
  ) +
  guides(
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = unit(6, "cm"),
      barheight = unit(0.28, "cm"),
      ticks = TRUE,
      order = 1
    ),
    size = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      order = 2
    )
  )

write_csv(marker_df, file.path(OUT_DIR, "FigureS5D_marker_dotplot_source_data.csv"))

# ==========================================================
# 12) FIGURE S5 PANEL E — Non-CCL20 GO category heatmap
# ==========================================================

go_non_ccl20 <- go_all %>%
  mutate(
    geneID = as.character(geneID),
    has_CCL20 = str_detect(geneID, "(^|/)CCL20(/|$)")
  ) %>%
  filter(!has_CCL20)

go_non_ccl20_scored <- go_non_ccl20 %>%
  mutate(
    Description = as.character(Description),
    timepoint = factor(as.character(timepoint), levels = TIME_LEVELS),
    cluster_state_fig3 = factor(as.character(cluster_state_fig3), levels = state_order_fig5),
    signed_log10p = case_when(
      direction == "up_in_CDI"   ~ -log10(p.adjust),
      direction == "down_in_CDI" ~  log10(p.adjust),
      TRUE ~ NA_real_
    )
  ) %>%
  filter(
    !is.na(timepoint),
    !is.na(cluster_state_fig3),
    !is.na(signed_log10p),
    is.finite(signed_log10p)
  )

go_non_ccl20_category_map <- tribble(
  ~pattern, ~GO_category,
  "translation|ribosom|ribonucleoprotein|mRNA|RNA splicing|RNA processing", "Translation / RNA processing",
  "cell-cell adhesion|cell adhesion|cell-matrix adhesion|cell-substrate|focal adhesion|junction", "Adhesion / junctions",
  "bacterial origin|bacterium|lipopolysaccharide|biotic stimulus|pattern recognition|toll-like receptor", "Bacterial sensing",
  "leukocyte|lymphocyte|T cell|mononuclear|hemopoiesis|immune|cell activation", "Immune activation",
  "NF-kappaB|MAPK|ERK|JNK|p38MAPK|signal transduction", "Inflammatory signaling",
  "apoptotic|apoptosis|cell death|p53", "Apoptosis / survival",
  "proteostasis|autophagy|protein ubiquitination|protein modification|unfolded protein|ER stress|protein folding", "Proteostasis / stress",
  "epithelial|epithelium|gastrointestinal epithelium|digestive system|digestion|TFF", "Epithelial maintenance",
  "migration|chemotaxis|motility|locomotion|angiogenesis|vasculature|wound", "Migration / remodeling",
  "hypoxia|oxygen|reactive oxygen species|nitric oxide|oxidative stress", "Hypoxia / oxidative stress",
  "cell cycle|mitotic|chromosome|nuclear division|cytokinesis", "Cell cycle",
  "mitochondrial|respiration|ATP synthesis|electron transport|metabolism", "Mitochondria / metabolism"
)

go_non_ccl20_grouped <- go_non_ccl20_scored %>%
  mutate(desc_lower = tolower(Description)) %>%
  rowwise() %>%
  mutate(
    GO_category = {
      hits <- go_non_ccl20_category_map$GO_category[
        str_detect(desc_lower, go_non_ccl20_category_map$pattern)
      ]
      if (length(hits) == 0) NA_character_ else hits[1]
    }
  ) %>%
  ungroup() %>%
  filter(!is.na(GO_category))

go_non_ccl20_grouped_best <- go_non_ccl20_grouped %>%
  group_by(timepoint, cluster_state_fig3, GO_category) %>%
  slice_max(order_by = abs(signed_log10p), n = 1, with_ties = FALSE) %>%
  ungroup()

n_categories_to_show <- 12
categories_to_show <- go_non_ccl20_grouped_best %>%
  group_by(GO_category) %>%
  summarise(
    max_abs_signal = max(abs(signed_log10p), na.rm = TRUE),
    min_padj = min(p.adjust, na.rm = TRUE),
    n_hits = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(max_abs_signal), min_padj) %>%
  slice_head(n = n_categories_to_show) %>%
  pull(GO_category)

go_non_ccl20_heatmap <- go_non_ccl20_grouped_best %>%
  filter(GO_category %in% categories_to_show)

category_order <- go_non_ccl20_heatmap %>%
  group_by(GO_category) %>%
  summarise(max_abs_signal = max(abs(signed_log10p), na.rm = TRUE), .groups = "drop") %>%
  arrange(max_abs_signal) %>%
  pull(GO_category)

go_non_ccl20_full <- expand_grid(
  timepoint = factor(TIME_LEVELS, levels = TIME_LEVELS),
  cluster_state_fig3 = factor(state_order_fig5, levels = state_order_fig5),
  GO_category = factor(category_order, levels = category_order)
) %>%
  left_join(
    go_non_ccl20_heatmap %>%
      mutate(GO_category = factor(GO_category, levels = category_order)) %>%
      select(timepoint, cluster_state_fig3, GO_category, Description, signed_log10p, p.adjust, direction, geneID, Count),
    by = c("timepoint", "cluster_state_fig3", "GO_category")
  )

pS5E <- ggplot(go_non_ccl20_full, aes(x = cluster_state_fig3, y = GO_category, fill = signed_log10p)) +
  geom_tile(color = "white", linewidth = 0.35) +
  facet_wrap(~timepoint, nrow = 1) +
  scale_fill_gradient2(
    low = "#2B6CB0",
    mid = "white",
    high = "#B22222",
    midpoint = 0,
    limits = c(-5, 5),
    breaks = c(-5, -2.5, 0, 2.5, 5),
    labels = c("5", "2.5", "0", "2.5", "5"),
    oob = squish,
    na.value = "#FAFAFA",
    name = expression(atop("Downregulated in CDI        Upregulated in CDI", -log[10] * "(adjusted p)"))
  ) +
  labs(x = NULL, y = NULL) +
  theme_heat +
  theme(
    axis.text.y = element_text(size = 20),
    legend.text = element_text(size = 20),
    legend.key.height = unit(0.45, "cm"),
    legend.box.margin = margin(t = 6),
    legend.margin = margin(t = 2),
    legend.spacing.x = unit(0.35, "cm"),
    legend.spacing.y = unit(0.1, "cm")
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = unit(6, "cm"),
      barheight = unit(0.45, "cm"),
      ticks = TRUE,
      label.position = "bottom",
      title.theme = element_text(size = 22, margin = margin(b = 8)),
      label.theme = element_text(size = 18, lineheight = 0.9)
    )
  )

write_csv(go_non_ccl20_full, file.path(OUT_DIR, "FigureS5E_non_CCL20_grouped_GO_source_data.csv"))

# ==========================================================
# 13) ASSEMBLE FIGURE S5
# ==========================================================

figS5 <- pS5A / pS5B / pS5C / pS5D / pS5E +
  plot_layout(heights = c(1, 1, 1, 1, 1.15)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 28))

ggsave_both(figS5, "FigureS5_full_clean", width = 14, height = 30)
ggsave_both(pS5A, "FigureS5A_DHK_composition", width = 12, height = 7.5)
ggsave_both(pS5B, "FigureS5B_high_mito_fraction", width = 12, height = 7.5)
ggsave_both(pS5C, "FigureS5C_high_mito_DHK_composition", width = 12, height = 7.5)
ggsave_both(pS5D, "FigureS5D_marker_dotplot", width = 12, height = 7.5)
ggsave_both(pS5E, "FigureS5E_non_CCL20_GO_heatmap", width = 14, height = 6.5)

# ==========================================================
# 14) EXPORT SUPPORT TABLES USED BY FIGURES
# ==========================================================

write_csv(go_all, file.path(OUT_DIR, "Table_full_state_time_GO_results.csv"))
write_csv(go_non_ccl20_grouped_best, file.path(OUT_DIR, "Table_non_CCL20_GO_grouped_best_terms.csv"))

message("Done. Figure 5 and Figure S5 outputs saved to: ", OUT_DIR)
