# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

# =========================================================
# Figure 1 + Figure S1
#
# Figure 1:
#   A) Experimental schematic generated separately in BioRender
#   B) % expressing CDI severity/inflammation markers
#   C) Mock/CDI UMAPs by timepoint
#   D) Sample cell-count table
#   E) Transcript-count class UMAPs by timepoint/status
#
# Figure S1:
#   A) QC space: detected genes vs mitochondrial reads
#   B) UMAP of high-mito cells
#   C) Mitochondrial-read bin composition by timepoint
#   D) Mitochondrial-read bin composition by transcript-count class
# =========================================================

set.seed(123)

library(Seurat)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(patchwork)
library(scales)
library(tibble)
library(grid)
library(gridExtra)

# -----------------------------
# Load object
# -----------------------------

seurat_integrated <- readRDS(
  file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/exp3_exp4_4_15_25_timepoints_deca_hecto_kiloscript_Crypt_Axis_CytoTRACE2_Smillie_inflamed_all_labeled_UMAP_harmony_integrated_rpt_seurat_February2026_4.rds")
)

if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seurat_integrated <- JoinLayers(seurat_integrated)
}

seu <- seurat_integrated

# -----------------------------
# Inputs
# -----------------------------

COL_COND       <- "Status"
COL_TIME       <- "timepoint"
COL_SAMPLE     <- "colonoid_sample"
COL_COUNTCLASS <- "detected_genes"
UMAP_RED       <- "umap.harmony"

genes_panelB <- c("CXCL8", "TNF", "IL1B", "IL15")

outdir <- file.path(PROJECT_ROOT, "CDI_host_response/Results/figures")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# Colors
# -----------------------------

col_mock <- "grey55"
col_cdi  <- "#330066"
col_bg   <- "#EEEEEE"

pal_status <- c(
  "Mock" = col_mock,
  "CDI"  = col_cdi
)

pal_countclass <- c(
  "Decascript"  = "#ECECEC",
  "Hectoscript" = "#8A8A8A",
  "Kiloscript"  = "#1F1F1F"
)

pal_mito_bins <- c(
  "<10%"   = "#D9D9D9",
  "10-20%" = "#A6A6A6",
  "20-40%" = "#6F6F6F",
  ">40%"   = "#1F1F1F"
)

# -----------------------------
# Checks
# -----------------------------

stopifnot(COL_COND %in% colnames(seu@meta.data))
stopifnot(COL_TIME %in% colnames(seu@meta.data))
stopifnot(COL_SAMPLE %in% colnames(seu@meta.data))
stopifnot(COL_COUNTCLASS %in% colnames(seu@meta.data))
stopifnot(UMAP_RED %in% names(seu@reductions))

genes_present <- genes_panelB[genes_panelB %in% rownames(seu)]
genes_missing <- setdiff(genes_panelB, genes_present)

if (length(genes_missing) > 0) {
  message("These genes were not found and will be omitted: ",
          paste(genes_missing, collapse = ", "))
}

if (length(genes_present) == 0) {
  stop("None of the requested genes were found in rownames(seu).")
}

seu@meta.data[[COL_COND]] <- factor(
  seu@meta.data[[COL_COND]],
  levels = c("Mock", "CDI")
)

seu@meta.data[[COL_TIME]] <- factor(
  seu@meta.data[[COL_TIME]],
  levels = c("4h", "15h", "25h")
)

# -----------------------------
# Mito percent
# -----------------------------

if (!"percent.mt" %in% colnames(seu@meta.data)) {
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
}

# -----------------------------
# Standardize transcript-count classes
# -----------------------------

seu$detected_genes_std <- case_when(
  grepl("deca",  seu@meta.data[[COL_COUNTCLASS]], ignore.case = TRUE) ~ "Decascript",
  grepl("hecto", seu@meta.data[[COL_COUNTCLASS]], ignore.case = TRUE) ~ "Hectoscript",
  grepl("kilo",  seu@meta.data[[COL_COUNTCLASS]], ignore.case = TRUE) ~ "Kiloscript",
  TRUE ~ NA_character_
)

seu$detected_genes_std <- factor(
  seu$detected_genes_std,
  levels = c("Decascript", "Hectoscript", "Kiloscript")
)

print(table(seu$detected_genes_std, useNA = "ifany"))

# -----------------------------
# Sample labels
# -----------------------------

sample_meta <- seu@meta.data %>%
  transmute(
    Status = .data[[COL_COND]],
    timepoint = .data[[COL_TIME]],
    colonoid_sample = .data[[COL_SAMPLE]]
  ) %>%
  mutate(
    Status = factor(Status, levels = c("Mock", "CDI")),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    rep_num = str_extract(colonoid_sample, "(?<=_)\\d+$"),
    sample_short = case_when(
      Status == "Mock" ~ paste0("M", rep_num),
      Status == "CDI"  ~ paste0("CD", rep_num),
      TRUE ~ NA_character_
    ),
    sample_short = factor(sample_short, levels = c("M1", "M2", "CD1", "CD2"))
  )

seu$sample_short <- sample_meta$sample_short

# =========================================================
# Figure 1B — % expressing severity/inflammation markers
# =========================================================

expr_df <- FetchData(seu, vars = c(genes_present, COL_COND, COL_TIME, COL_SAMPLE)) %>%
  rename(
    Status = all_of(COL_COND),
    timepoint = all_of(COL_TIME),
    colonoid_sample = all_of(COL_SAMPLE)
  ) %>%
  left_join(
    sample_meta %>% distinct(Status, timepoint, colonoid_sample, sample_short),
    by = c("Status", "timepoint", "colonoid_sample")
  ) %>%
  mutate(
    Status = factor(Status, levels = c("Mock", "CDI")),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    sample_short = factor(sample_short, levels = c("M1", "M2", "CD1", "CD2"))
  )

gene_order <- c("CXCL8", "TNF", "IL1B", "IL15")
gene_order <- gene_order[gene_order %in% genes_present]

bar_df <- expr_df %>%
  pivot_longer(
    cols = all_of(genes_present),
    names_to = "gene",
    values_to = "expr"
  ) %>%
  group_by(timepoint, sample_short, Status, gene) %>%
  summarise(
    pct_exp = 100 * mean(expr > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    gene = factor(gene, levels = gene_order),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    sample_short = factor(sample_short, levels = c("M1", "M2", "CD1", "CD2"))
  )

pB <- ggplot(bar_df, aes(x = sample_short, y = pct_exp, fill = Status)) +
  geom_col(width = 0.72, color = NA) +
  facet_grid(
    rows = vars(timepoint),
    cols = vars(gene),
    scales = "free_y"
  ) +
  scale_fill_manual(values = pal_status, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x = "Colonoid sample",
    y = "% expressing cells"
  ) +
  theme_classic(base_size = 26) +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(face = "bold", size = 28),
    strip.text.y.right = element_text(
      angle = 0,
      face = "bold",
      size = 28,
      margin = margin(l = 8)
    ),
    panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
    axis.title.y = element_text(size = 28, margin = margin(r = 8)),
    axis.title.x = element_text(size = 28),
    panel.spacing.x = unit(0.12, "in"),
    panel.spacing.y = unit(0.15, "in")
  )

# =========================================================
# Shared UMAP embedding
# =========================================================

emb <- as.data.frame(Embeddings(seu, reduction = UMAP_RED))
colnames(emb)[1:2] <- c("UMAP_1", "UMAP_2")

emb$Status <- seu@meta.data[[COL_COND]]
emb$timepoint <- seu@meta.data[[COL_TIME]]
emb$detected_genes_std <- seu$detected_genes_std
emb$percent.mt <- seu$percent.mt

emb <- emb %>%
  mutate(
    Status = factor(Status, levels = c("Mock", "CDI")),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    detected_genes_std = factor(
      detected_genes_std,
      levels = c("Decascript", "Hectoscript", "Kiloscript")
    )
  ) %>%
  filter(
    !is.na(Status),
    is.finite(UMAP_1),
    is.finite(UMAP_2)
  )

pad_x <- 0.05 * diff(range(emb$UMAP_1, na.rm = TRUE))
pad_y <- 0.05 * diff(range(emb$UMAP_2, na.rm = TRUE))

xlim_all <- range(emb$UMAP_1, na.rm = TRUE) + c(-pad_x, pad_x)
ylim_all <- range(emb$UMAP_2, na.rm = TRUE) + c(-pad_y, pad_y)

# =========================================================
# Figure 1C — Mock/CDI UMAPs by timepoint
# =========================================================

pC <- ggplot(emb, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(
    aes(color = Status),
    size = 0.08,
    alpha = 0.72
  ) +
  facet_grid(
    rows = vars(timepoint),
    cols = vars(Status)
  ) +
  scale_color_manual(
    values = pal_status,
    guide = "none"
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
    panel.spacing.x = unit(0.08, "in"),
    panel.spacing.y = unit(0.10, "in"),
    plot.margin = margin(5, 5, 14, 5)
  )

# =========================================================
# Figure 1D — sample cell-count table
# =========================================================

sample_counts <- seu@meta.data %>%
  transmute(
    Status = .data[[COL_COND]],
    timepoint = .data[[COL_TIME]],
    colonoid_sample = .data[[COL_SAMPLE]]
  ) %>%
  mutate(
    Status = factor(Status, levels = c("Mock", "CDI")),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    rep_num = str_extract(colonoid_sample, "(?<=_)\\d+$")
  ) %>%
  count(Status, timepoint, rep_num, name = "Cells") %>%
  mutate(rep_num = paste0("Replicate ", rep_num)) %>%
  pivot_wider(
    names_from = rep_num,
    values_from = Cells,
    values_fill = 0
  ) %>%
  arrange(Status, timepoint)

get_count <- function(status_val, tp, rep_col) {
  out <- sample_counts %>%
    filter(Status == status_val, timepoint == tp) %>%
    pull(all_of(rep_col))
  if (length(out) == 0) return("")
  out
}

table_display <- tibble(
  ` ` = c(
    "Mock",
    "  4h", "  15h", "  25h",
    "C. difficile-infected",
    "  4h", "  15h", "  25h"
  ),
  `Replicate 1` = c(
    "",
    get_count("Mock", "4h",  "Replicate 1"),
    get_count("Mock", "15h", "Replicate 1"),
    get_count("Mock", "25h", "Replicate 1"),
    "",
    get_count("CDI", "4h",  "Replicate 1"),
    get_count("CDI", "15h", "Replicate 1"),
    get_count("CDI", "25h", "Replicate 1")
  ),
  `Replicate 2` = c(
    "",
    get_count("Mock", "4h",  "Replicate 2"),
    get_count("Mock", "15h", "Replicate 2"),
    get_count("Mock", "25h", "Replicate 2"),
    "",
    get_count("CDI", "4h",  "Replicate 2"),
    get_count("CDI", "15h", "Replicate 2"),
    get_count("CDI", "25h", "Replicate 2")
  )
)

table_theme <- gridExtra::ttheme_minimal(
  base_size = 14,
  core = list(
    fg_params = list(fontsize = 14, hjust = 0.5, x = 0.5),
    bg_params = list(fill = "white", col = "grey70")
  ),
  colhead = list(
    fg_params = list(fontface = "bold", fontsize = 14),
    bg_params = list(fill = "white", col = "grey50")
  )
)

tbl_grob <- tableGrob(table_display, rows = NULL, theme = table_theme)

for (i in seq_len(nrow(table_display))) {
  idx <- which(tbl_grob$layout$name == paste0("core-fg-", i, "-1"))
  if (length(idx) == 1) {
    tbl_grob$grobs[[idx]]$hjust <- 0
    tbl_grob$grobs[[idx]]$x <- unit(0.03, "npc")
  }
}

idx_mock <- which(tbl_grob$layout$name == "core-fg-1-1")
if (length(idx_mock) == 1) {
  tbl_grob$grobs[[idx_mock]]$gp <- gpar(fontface = "bold", fontsize = 14)
}

idx_cd <- which(tbl_grob$layout$name == "core-fg-5-1")
if (length(idx_cd) == 1) {
  tbl_grob$grobs[[idx_cd]]$gp <- gpar(fontface = "bold.italic", fontsize = 14)
}

for (i in seq_along(tbl_grob$grobs)) {
  if (inherits(tbl_grob$grobs[[i]], "rect")) {
    tbl_grob$grobs[[i]]$gp <- gpar(col = "grey70", fill = "white", lwd = 0.8)
  }
}

tbl_grob$heights <- unit(rep(1.18, length(tbl_grob$heights)), "lines")

pD_table <- wrap_elements(full = tbl_grob) +
  theme(plot.margin = margin(4, 4, 4, 4))

# =========================================================
# Figure 1E — transcript-count class UMAPs
# =========================================================

pE <- ggplot(
  emb,
  aes(x = UMAP_1, y = UMAP_2, color = detected_genes_std)
) +
  geom_point(size = 0.06, alpha = 0.75) +
  facet_grid(
    rows = vars(timepoint),
    cols = vars(Status)
  ) +
  scale_color_manual(
    values = pal_countclass,
    limits = c("Decascript", "Hectoscript", "Kiloscript"),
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
      nrow = 1,
      override.aes = list(size = 3, alpha = 1)
    )
  )

# =========================================================
# Save Figure 1 panels
# =========================================================

ggsave(file.path(outdir, "Fig1B_percent_expressing_severity_markers.png"),
       pB, width = 7.6, height = 5.2, dpi = 600, bg = "white")

ggsave(file.path(outdir, "Fig1B_percent_expressing_severity_markers.pdf"),
       pB, width = 7.6, height = 5.2, bg = "white")

ggsave(file.path(outdir, "Fig1C_status_umap_by_timepoint.png"),
       pC, width = 6.8, height = 5.8, dpi = 600, bg = "white")

ggsave(file.path(outdir, "Fig1C_status_umap_by_timepoint.pdf"),
       pC, width = 6.8, height = 5.8, bg = "white")

ggsave(file.path(outdir, "Fig1D_sample_cell_counts_table.png"),
       pD_table, width = 5.2, height = 3.2, dpi = 600, bg = "white")

ggsave(file.path(outdir, "Fig1D_sample_cell_counts_table.pdf"),
       pD_table, width = 5.2, height = 3.2, bg = "white")

ggsave(file.path(outdir, "Fig1E_transcript_count_class_umaps.png"),
       pE, width = 6.8, height = 5.8, dpi = 600, bg = "white")

ggsave(file.path(outdir, "Fig1E_transcript_count_class_umaps.pdf"),
       pE, width = 6.8, height = 5.8, bg = "white")

# Optional R-only assembly, excluding BioRender panel A

fig1_R_only <- (
  pB | pD_table
) /
  pC /
  pE +
  plot_layout(
    heights = c(0.95, 1.2, 1.2)
  ) +
  plot_annotation(tag_levels = "B") &
  theme(
    plot.tag = element_text(face = "bold", size = 18)
  )

ggsave(
  file.path(outdir, "Figure1_R_generated_panels_B_to_E.png"),
  fig1_R_only,
  width = 10,
  height = 12,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(outdir, "Figure1_R_generated_panels_B_to_E.pdf"),
  fig1_R_only,
  width = 10,
  height = 12,
  bg = "white"
)

fig1_R_only

# =========================================================
# Figure S1
# =========================================================

score_col <- "signature_1CDI_Inflammation"

if (!score_col %in% colnames(seu@meta.data)) {
  stop(paste0(score_col, " was not found in seu@meta.data"))
}

mito_col <- case_when(
  "percent.mt" %in% colnames(seu@meta.data) ~ "percent.mt",
  "mitoRatio"  %in% colnames(seu@meta.data) ~ "mitoRatio",
  TRUE ~ NA_character_
)

if (is.na(mito_col)) {
  stop("Neither percent.mt nor mitoRatio was found in seu@meta.data")
}

qc_df <- seu@meta.data %>%
  mutate(cell_id = rownames(.)) %>%
  transmute(
    cell_id,
    Status = .data[[COL_COND]],
    timepoint = .data[[COL_TIME]],
    sample_short = .data[["sample_short"]],
    detected_genes_std = .data[["detected_genes_std"]],
    nFeature_RNA = nFeature_RNA,
    nCount_RNA = nCount_RNA,
    percent.mt = .data[[mito_col]],
    inflammation_score = .data[[score_col]]
  ) %>%
  left_join(
    emb %>%
      mutate(cell_id = rownames(.)) %>%
      select(cell_id, UMAP_1, UMAP_2),
    by = "cell_id"
  ) %>%
  filter(!is.na(detected_genes_std)) %>%
  mutate(
    Status = factor(Status, levels = c("Mock", "CDI")),
    timepoint = factor(timepoint, levels = c("4h", "15h", "25h")),
    detected_genes_std = factor(
      detected_genes_std,
      levels = c("Decascript", "Hectoscript", "Kiloscript")
    ),
    mito_bin = case_when(
      percent.mt < 10 ~ "<10%",
      percent.mt >= 10 & percent.mt < 20 ~ "10-20%",
      percent.mt >= 20 & percent.mt < 40 ~ "20-40%",
      percent.mt >= 40 ~ ">40%"
    ),
    mito_bin = factor(
      mito_bin,
      levels = c("<10%", "10-20%", "20-40%", ">40%")
    )
  )

# =========================================================
# Figure S1A — QC space
# =========================================================

inflam_cut <- quantile(qc_df$inflammation_score, 0.90, na.rm = TRUE)

pS1A <- ggplot(qc_df, aes(x = nFeature_RNA, y = percent.mt)) +
  geom_point(
    color = "grey80",
    size = 0.06,
    alpha = 0.25
  ) +
  geom_point(
    data = qc_df %>% filter(inflammation_score > inflam_cut),
    color = "#990000",
    size = 0.08,
    alpha = 0.65
  ) +
  geom_hline(yintercept = c(10, 20, 40), linetype = "dashed", linewidth = 0.25) +
  geom_vline(xintercept = c(75, 100, 1000), linetype = "dashed", linewidth = 0.25) +
  facet_wrap(~Status, nrow = 1) +
  scale_x_log10(labels = comma) +
  labs(
    x = "Detected genes per cell",
    y = "Mitochondrial reads (%)"
  ) +
  theme_classic(base_size = 26) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 28),
    legend.position = "none"
  )

# =========================================================
# Figure S1B — UMAP of high-mito cells
# =========================================================

pal_mito_high <- c(
  "20-40%" = "#6F6F6F",
  ">40%"   = "#1F1F1F"
)

pS1B <- ggplot(qc_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(
    data = qc_df %>% filter(percent.mt <= 20),
    color = "grey88",
    size = 0.05,
    alpha = 0.30
  ) +
  geom_point(
    data = qc_df %>% filter(percent.mt > 20),
    aes(color = mito_bin),
    size = 0.10,
    alpha = 0.70
  ) +
  scale_color_manual(
    values = pal_mito_high,
    breaks = c("20-40%", ">40%"),
    name = "Mito ratio"
  ) +
  facet_grid(
    rows = vars(timepoint),
    cols = vars(Status)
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
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 22),
    legend.key.size = unit(0.75, "cm"),
    legend.spacing.x = unit(0.18, "in"),
    panel.spacing.x = unit(0.08, "in"),
    panel.spacing.y = unit(0.10, "in"),
    plot.margin = margin(5, 5, 35, 5)
  ) +
  guides(
    color = guide_legend(
      nrow = 1,
      override.aes = list(size = 5, alpha = 1)
    )
  )

# =========================================================
# Shared theme for Figure S1C/S1D
# =========================================================

theme_s1_comp <- function(base_size = 26) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text.x = element_text(face = "bold", size = 28),
      panel.border = element_rect(color = "grey75", fill = NA, linewidth = 0.7),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.4),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(size = 22),
      axis.text.y = element_text(size = 22),
      axis.title.x = element_text(size = 28),
      axis.title.y = element_text(size = 28, margin = margin(r = 8)),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.text = element_text(size = 24),
      legend.key.size = unit(0.45, "cm"),
      panel.spacing.x = unit(0.12, "in"),
      plot.margin = margin(5, 5, 10, 5)
    )
}

# =========================================================
# Figure S1C — mito-bin composition by timepoint
# =========================================================

mito_time_df <- qc_df %>%
  count(Status, timepoint, mito_bin, name = "n") %>%
  group_by(Status, timepoint) %>%
  mutate(pct_cells = 100 * n / sum(n)) %>%
  ungroup()

pS1C <- ggplot(
  mito_time_df,
  aes(x = Status, y = pct_cells, fill = mito_bin)
) +
  geom_col(width = 0.72, color = NA) +
  facet_grid(cols = vars(timepoint)) +
  scale_fill_manual(values = pal_mito_bins, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = NULL,
    y = "Cells (%)"
  ) +
  theme_s1_comp()

# =========================================================
# Figure S1D — mito-bin composition by transcript-count class
# =========================================================

mito_class_df <- qc_df %>%
  count(Status, detected_genes_std, mito_bin, name = "n") %>%
  group_by(Status, detected_genes_std) %>%
  mutate(pct_cells = 100 * n / sum(n)) %>%
  ungroup()

pS1D <- ggplot(
  mito_class_df,
  aes(x = Status, y = pct_cells, fill = mito_bin)
) +
  geom_col(width = 0.72, color = NA) +
  facet_grid(cols = vars(detected_genes_std)) +
  scale_fill_manual(values = pal_mito_bins, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = NULL,
    y = "Cells (%)"
  ) +
  theme_s1_comp()

# =========================================================
# Save Figure S1 panels
# =========================================================

ggsave(file.path(outdir, "FigS1A_detected_genes_vs_mito_inflammation.png"),
       pS1A, width = 7.4, height = 3.2, dpi = 600, bg = "white")

ggsave(file.path(outdir, "FigS1A_detected_genes_vs_mito_inflammation.pdf"),
       pS1A, width = 7.4, height = 3.2, bg = "white")

ggsave(file.path(outdir, "FigS1B_high_mito_umap.png"),
       pS1B, width = 6.8, height = 5.8, dpi = 600, bg = "white")

ggsave(file.path(outdir, "FigS1B_high_mito_umap.pdf"),
       pS1B, width = 6.8, height = 5.8, bg = "white")

ggsave(file.path(outdir, "FigS1C_mito_bins_by_timepoint.png"),
       pS1C, width = 6.6, height = 3.4, dpi = 600, bg = "white")

ggsave(file.path(outdir, "FigS1C_mito_bins_by_timepoint.pdf"),
       pS1C, width = 6.6, height = 3.4, bg = "white")

ggsave(file.path(outdir, "FigS1D_mito_bins_by_transcript_class.png"),
       pS1D, width = 6.6, height = 3.4, dpi = 600, bg = "white")

ggsave(file.path(outdir, "FigS1D_mito_bins_by_transcript_class.pdf"),
       pS1D, width = 6.6, height = 3.4, bg = "white")

# =========================================================
# Assemble Figure S1
# =========================================================

figS1 <- (
  pS1A | pS1B
) /
  (
    pS1C | pS1D
  ) +
  plot_layout(heights = c(1.15, 0.85)) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(face = "bold", size = 18)
  )

ggsave(
  file.path(outdir, "FigureS1_QC_retained_cells.png"),
  figS1,
  width = 12,
  height = 8.5,
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(outdir, "FigureS1_QC_retained_cells.pdf"),
  figS1,
  width = 12,
  height = 8.5,
  bg = "white"
)

figS1