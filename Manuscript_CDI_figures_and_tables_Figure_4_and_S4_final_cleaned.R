# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# Figure 4 and Figure S4
#
# Inputs:
#   Seurat object with Fig4 UCell/module scores already added:
#     - INFLAREFig4_ or score_INFLARE
#     - LNDFig4_ or score_LND
#     - CARSCFig4_ or score_CARSC
#     - Parikh_SPIBFig4_ or score_Parikh_SPIB
#     - iFibroFig4_ or score_iFibro
#     - PanethLikeFig4_ or score_PanethLike
#     - ETIFig4_ or score_ETI
#
# Output panel order:
#   Figure 4:
#     A. Regenerative/inflammatory program enrichment in M-like cells
#     B. CFTR percent expressed
#     C. ETI-induced program
#     D. C. difficile toxin-interaction genes
#     E. Other pathogen-associated epithelial interaction genes
#
#   Figure S4:
#     A. Replicate-level regenerative/inflammatory program dot plot by cluster
#     B. Replicate-level CFTR/ETI dot plot by cluster
#     C. Replicate-level host-interaction gene dot plot by cluster
#     D. Replicate-level stem/Wnt marker dot plot by cluster
#     E. Composite vulnerability score by cluster
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(tibble)
  library(grid)
  library(scales)
})

# ==========================================================
# 0) INPUT / OUTPUT
# ==========================================================

SCORED_SEU_PATH <- file.path(PROJECT_ROOT, "CDI_host_response/seurat_objects/seu_with_Fig4_UCellScores.rds")

OUT_DIR <- file.path(PROJECT_ROOT, "CDI_host_response/figures/Figure4_FigureS4_final_code_outputs")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_FIG <- file.path(OUT_DIR, "figures")
OUT_TAB <- file.path(OUT_DIR, "tables")
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(SCORED_SEU_PATH)
if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
  seu <- JoinLayers(seu)
}

DefaultAssay(seu) <- DefaultAssay(seu)

ggsave_both <- function(plot_obj, filename_base, w, h, dpi = 600) {
  ggsave(
    filename = file.path(OUT_FIG, paste0(filename_base, ".png")),
    plot = plot_obj,
    width = w,
    height = h,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
  ggsave(
    filename = file.path(OUT_FIG, paste0(filename_base, ".pdf")),
    plot = plot_obj,
    width = w,
    height = h,
    units = "in",
    useDingbats = FALSE
  )
}

# ==========================================================
# 1) METADATA SETTINGS
# ==========================================================

ASSAY_USE  <- DefaultAssay(seu)
COL_TIME   <- "timepoint"
COL_STATUS <- "Status"
COL_SAMPLE <- "colonoid_sample"
STATE_COL  <- "cluster_state"

TIMEPOINTS    <- c("4h", "15h", "25h")
STATUS_LEVELS <- c("Mock", "CDI")

stopifnot(COL_TIME %in% colnames(seu@meta.data))
stopifnot(COL_STATUS %in% colnames(seu@meta.data))
stopifnot(COL_SAMPLE %in% colnames(seu@meta.data))
stopifnot(STATE_COL %in% colnames(seu@meta.data))

seu[[COL_TIME]]   <- factor(as.character(seu[[COL_TIME]][, 1]), levels = TIMEPOINTS)
seu[[COL_STATUS]] <- factor(as.character(seu[[COL_STATUS]][, 1]), levels = STATUS_LEVELS)

# M-like vs all other clusters for main Figure 4
seu$mlike_bin_safe <- ifelse(
  as.character(seu[[STATE_COL]][, 1]) == "M-like intermediate",
  "M_like",
  "All_other_states"
)

seu$mlike_bin_safe <- factor(
  seu$mlike_bin_safe,
  levels = c("M_like", "All_other_states")
)

safe_to_pretty <- c(
  "M_like" = "M-like",
  "All_other_states" = "All other states"
)

# Short replicate labels
rep_id <- stringr::str_extract(as.character(seu[[COL_SAMPLE]][, 1]), "(?<=_)\\d+$")
seu$sample_short <- ifelse(
  as.character(seu[[COL_STATUS]][, 1]) == "Mock",
  paste0("M", rep_id),
  paste0("CD", rep_id)
)
seu$sample_short <- factor(as.character(seu$sample_short), levels = c("M1", "M2", "CD1", "CD2"))

# Full and short state labels for supplemental panels
state_levels <- c(
  "Colonocyte-biased state I",
  "Colonocyte-biased state III",
  "Regenerative progenitor (stem/TA)",
  "Mature colonocyte (high transcript)",
  "M-like intermediate",
  "Secretory-leaning transition",
  "Colonocyte-biased state II",
  "Tuft-associated low-transcript state"
)

state_levels <- state_levels[state_levels %in% unique(as.character(seu[[STATE_COL]][, 1]))]

seu[[STATE_COL]] <- factor(
  as.character(seu[[STATE_COL]][, 1]),
  levels = state_levels
)

state_label_map <- c(
  "Colonocyte-biased state I"            = "Col I",
  "Colonocyte-biased state III"          = "Col III",
  "Regenerative progenitor (stem/TA)"    = "Reg Prog",
  "Mature colonocyte (high transcript)"  = "Mature Col",
  "M-like intermediate"                  = "M-like",
  "Secretory-leaning transition"         = "Secretory",
  "Colonocyte-biased state II"           = "Col II",
  "Tuft-associated low-transcript state" = "Tuft-like"
)

state_labels <- unname(state_label_map[state_levels])

# ==========================================================
# 2) STANDARDIZE FIGURE 4 SCORE COLUMNS
# ==========================================================

map_fix <- c(
  score_INFLARE     = "INFLAREFig4_",
  score_LND         = "LNDFig4_",
  score_CARSC       = "CARSCFig4_",
  score_Parikh_SPIB = "Parikh_SPIBFig4_",
  score_iFibro      = "iFibroFig4_",
  score_PanethLike  = "PanethLikeFig4_",
  score_ETI         = "ETIFig4_"
)

for (dst in names(map_fix)) {
  src <- map_fix[[dst]]
  if (!dst %in% colnames(seu@meta.data)) {
    if (!src %in% colnames(seu@meta.data)) {
      stop("Missing both score column and fallback source: ", dst, " / ", src)
    }
    seu[[dst]] <- seu@meta.data[[src]]
  }
}

# ==========================================================
# 3) FEATURE MAPS
# ==========================================================

program_scores <- c(
  "score_INFLARE",
  "score_LND",
  "score_CARSC",
  "score_Parikh_SPIB",
  "score_iFibro",
  "score_PanethLike"
)

program_titles <- c(
  score_INFLARE     = "INFLARE\n(Oliver 2024)",
  score_LND         = "LND\n(Li 2024)",
  score_CARSC       = "CARSC-like\n(Wang 2019)",
  score_Parikh_SPIB = "SPIB+ inflamed\n(Parikh 2019)",
  score_iFibro      = "IAF module\n(Smillie/Martin 2019)",
  score_PanethLike  = "Paneth-like\n(Sakahara 2024)"
)

cftr_map <- tibble::tribble(
  ~group, ~gene,  ~gene_label,
  "CFTR", "CFTR", "CFTR"
)

cdiff_group_map <- tibble::tribble(
  ~group, ~gene,     ~gene_label,
  "TcdB", "FZD5",    "FZD5",
  "TcdB", "FZD7",    "FZD7",
  "TcdB", "NECTIN3", "NECTIN3",
  "CDT",  "LSR",     "LSR",
  "TcdA", "HSP90B1", "HSP90B1",
  "TcdA", "LRP1",    "LRP1",
  "TcdA", "SI",      "SI"
)

other_pathogen_map <- tibble::tribble(
  ~group,                       ~gene,   ~gene_label,
  "SARS-CoV-2",                 "ACE2",  "ACE2",
  "Klebsiella\npneumoniae",     "ITGAV", "ITGAV",
  "Salmonella\nTyphimurium",    "CDC42", "CDC42",
  "Salmonella\nTyphimurium",    "RAC1",  "RAC1"
)

program_map_s4 <- tibble::tribble(
  ~group,    ~feature,            ~label,
  "Program", "score_INFLARE",     "INFLARE",
  "Program", "score_LND",         "LND",
  "Program", "score_CARSC",       "CARSC-like",
  "Program", "score_Parikh_SPIB", "SPIB+",
  "Program", "score_iFibro",      "IAF module",
  "Program", "score_PanethLike",  "Paneth-like"
)

cftr_eti_map_s4 <- tibble::tribble(
  ~group,      ~feature,    ~label,
  "CFTR/ETI",  "CFTR",      "CFTR",
  "CFTR/ETI",  "score_ETI", "ETI-induced\nprogram"
)

host_gene_map_s4 <- tibble::tribble(
  ~group,              ~feature,   ~label,
  "Host interaction",  "FZD5",     "FZD5",
  "Host interaction",  "FZD7",     "FZD7",
  "Host interaction",  "NECTIN3",  "NECTIN3",
  "Host interaction",  "LSR",      "LSR",
  "Host interaction",  "HSP90B1",  "HSP90B1",
  "Host interaction",  "LRP1",     "LRP1",
  "Host interaction",  "SI",       "SI",
  "Host interaction",  "ACE2",     "ACE2",
  "Host interaction",  "ITGAV",    "ITGAV",
  "Host interaction",  "CDC42",    "CDC42",
  "Host interaction",  "RAC1",     "RAC1"
) %>%
  filter(feature %in% rownames(seu))

stem_wnt_map_s4 <- tibble::tribble(
  ~group,              ~feature, ~label,
  "Stem cell",         "LGR5",   "LGR5",
  "Stem cell",         "ASCL2",  "ASCL2",
  "Stem cell",         "BMI1",   "BMI1",
  "Crypt progenitor",  "EPHB2",  "EPHB2",
  "Wnt signaling",     "AXIN2",  "AXIN2",
  "Wnt signaling",     "FZD7",   "FZD7",
  "Proliferation",     "MYC",    "MYC"
) %>%
  filter(feature %in% rownames(seu))

# ==========================================================
# 4) PALETTES, THEMES, HELPERS
# ==========================================================

pal_time_gray <- c(
  "4h"  = "grey70",
  "15h" = "grey45",
  "25h" = "black"
)

pal_fill_mlike <- c(
  "M-like" = "#006633",
  "All other states" = "grey85"
)

pal_state <- c(
  "Reg Prog"   = "#3B6EA8",
  "Mature Col" = "#A7CAE7",
  "M-like"     = "#006633",
  "Secretory"  = "#8C8C8C",
  "Tuft-like"  = "#990066",
  "Col I"      = "#D2A43C",
  "Col II"     = "#C98F2C",
  "Col III"    = "#B37C1F"
)
pal_state <- pal_state[names(pal_state) %in% state_labels]

theme_fig4 <- function(base_size = 20) {
  theme_classic(base_size = base_size) +
    theme(
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = base_size),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size + 2),
      axis.title.y = element_text(face = "bold"),
      axis.text.x = element_text(size = base_size),
      panel.spacing = unit(0.9, "lines"),
      plot.margin = margin(8, 18, 10, 8)
    )
}

theme_s4 <- function(base_size = 22) {
  theme_classic(base_size = base_size) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      legend.text = element_text(size = base_size),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size),
      axis.title = element_text(face = "bold"),
      axis.text.x = element_text(size = base_size, angle = 45, hjust = 1),
      axis.text.y = element_text(size = base_size),
      panel.spacing = unit(0.8, "lines"),
      plot.margin = margin(8, 10, 8, 8)
    )
}

fmt_p <- function(p) {
  out <- rep(NA_character_, length(p))
  out[is.na(p)] <- "p=NA"
  idx1 <- !is.na(p) & p < 1e-3
  out[idx1] <- paste0("p=", formatC(p[idx1], format = "e", digits = 2))
  idx2 <- !is.na(p) & p >= 1e-3
  out[idx2] <- paste0("p=", signif(p[idx2], 2))
  out
}

zscore <- function(x) {
  if (sd(x, na.rm = TRUE) == 0 || all(is.na(x))) return(rep(0, length(x)))
  as.numeric(scale(x))
}

# ==========================================================
# 5) FIGURE 4 HELPERS
# ==========================================================

make_program_violin_splitstatus <- function(seu_obj, add_stats = TRUE) {
  scores_use <- program_scores[program_scores %in% colnames(seu_obj@meta.data)]
  if (length(scores_use) == 0) stop("No program score columns found.")
  
  df <- seu_obj@meta.data %>%
    tibble::as_tibble(rownames = "cell") %>%
    transmute(
      cell,
      Status = factor(.data[[COL_STATUS]], levels = STATUS_LEVELS),
      timepoint = factor(.data[[COL_TIME]], levels = TIMEPOINTS),
      replicate = .data[[COL_SAMPLE]],
      subset_label_safe = factor(.data$mlike_bin_safe, levels = c("M_like", "All_other_states")),
      across(all_of(scores_use), ~ .x)
    ) %>%
    pivot_longer(
      cols = all_of(scores_use),
      names_to = "program_key",
      values_to = "score"
    ) %>%
    filter(!is.na(score)) %>%
    mutate(
      program = factor(program_key, levels = scores_use, labels = program_titles[scores_use]),
      subset_label = factor(recode(as.character(subset_label_safe), !!!safe_to_pretty),
                            levels = c("M-like", "All other states"))
    )
  
  df_rep <- df %>%
    group_by(Status, program, replicate, timepoint, subset_label_safe, subset_label) %>%
    summarise(med_score = median(score, na.rm = TRUE), .groups = "drop")
  
  stats_tbl <- NULL
  if (add_stats) {
    df_delta <- df_rep %>%
      select(Status, program, replicate, timepoint, subset_label_safe, med_score) %>%
      pivot_wider(names_from = subset_label_safe, values_from = med_score) %>%
      mutate(delta = M_like - All_other_states)
    
    stats_tbl <- df_delta %>%
      group_by(Status, program) %>%
      summarise(
        n_units = sum(is.finite(delta)),
        mean_delta = mean(delta, na.rm = TRUE),
        p_value = {
          x <- delta[is.finite(delta)]
          if (length(x) < 3) NA_real_ else wilcox.test(
            x,
            mu = 0,
            alternative = "greater",
            exact = FALSE
          )$p.value
        },
        .groups = "drop"
      ) %>%
      mutate(label = paste0("Δ=", formatC(mean_delta, digits = 2, format = "f"), "; ", fmt_p(p_value)))
    
    y_pos <- df %>%
      group_by(Status, program) %>%
      summarise(
        y_max = max(score, na.rm = TRUE),
        y_min = min(score, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        span = y_max - y_min + 1e-6,
        y_text = y_max + 0.12 * span
      )
    
    stats_tbl <- left_join(stats_tbl, y_pos, by = c("Status", "program")) %>%
      mutate(x_text = 1.5)
  }
  
  p <- ggplot(df, aes(x = subset_label, y = score)) +
    geom_violin(
      aes(fill = subset_label),
      trim = TRUE,
      scale = "width",
      color = "grey20",
      linewidth = 0.35
    ) +
    geom_point(
      data = df_rep,
      aes(x = subset_label, y = med_score, color = timepoint),
      size = 2.5,
      position = position_jitter(width = 0.08, height = 0)
    ) +
    facet_grid(Status ~ program, scales = "free_y") +
    scale_fill_manual(values = pal_fill_mlike) +
    scale_color_manual(values = pal_time_gray) +
    labs(x = NULL, y = "Module score") +
    coord_cartesian(clip = "off") +
    theme_fig4(base_size = 20) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      strip.text = element_text(face = "bold", size = 22, lineheight = 0.95),
      legend.position = "top",
      legend.text = element_text(size = 20),
      legend.title = element_text(size = 20, face = "bold")
    ) +
    guides(
      fill = guide_legend(title = NULL, override.aes = list(alpha = 1)),
      color = guide_legend(title = "Timepoint", override.aes = list(size = 4))
    )
  
  if (add_stats) {
    p <- p +
      geom_text(
        data = stats_tbl,
        aes(x = x_text, y = y_text, label = label),
        inherit.aes = FALSE,
        size = 3.0,
        fontface = "bold"
      )
  }
  
  p
}

make_grouped_pct_panel <- function(seu_obj, feature_map, y_title = "Percent expressed",
                                   x_text_size = 20, strip_text_size = 24) {
  feature_map <- feature_map %>%
    filter(gene %in% rownames(seu_obj))
  
  if (nrow(feature_map) == 0) return(ggplot() + theme_void())
  
  group_levels <- unique(feature_map$group)
  
  meta <- seu_obj@meta.data %>%
    tibble::as_tibble(rownames = "cell") %>%
    transmute(
      cell,
      Status = factor(.data[[COL_STATUS]], levels = STATUS_LEVELS),
      timepoint = factor(.data[[COL_TIME]], levels = TIMEPOINTS),
      replicate = .data[[COL_SAMPLE]],
      subset_label_safe = factor(.data$mlike_bin_safe, levels = c("M_like", "All_other_states"))
    )
  
  expr <- FetchData(seu_obj, vars = unique(feature_map$gene)) %>%
    tibble::as_tibble(rownames = "cell")
  
  df <- meta %>%
    inner_join(expr, by = "cell") %>%
    pivot_longer(
      cols = all_of(unique(feature_map$gene)),
      names_to = "gene",
      values_to = "expr"
    ) %>%
    left_join(feature_map, by = "gene") %>%
    mutate(
      detect = expr > 0,
      group = factor(group, levels = group_levels),
      gene = factor(gene, levels = unique(feature_map$gene)),
      subset_label = factor(recode(as.character(subset_label_safe), !!!safe_to_pretty),
                            levels = c("M-like", "All other states"))
    )
  
  df_rep <- df %>%
    group_by(Status, group, gene, gene_label, replicate, timepoint, subset_label_safe, subset_label) %>%
    summarise(pct = mean(detect, na.rm = TRUE), .groups = "drop")
  
  df_sum <- df_rep %>%
    group_by(Status, group, gene, gene_label, subset_label_safe, subset_label) %>%
    summarise(
      pct_mean = mean(pct, na.rm = TRUE),
      pct_se = sd(pct, na.rm = TRUE) / sqrt(sum(is.finite(pct))),
      .groups = "drop"
    )
  
  ggplot(df_sum, aes(x = gene_label, y = pct_mean, fill = subset_label)) +
    geom_col(
      position = position_dodge(width = 0.72),
      width = 0.62,
      color = "grey20",
      linewidth = 0.25
    ) +
    geom_errorbar(
      aes(ymin = pmax(0, pct_mean - pct_se), ymax = pmin(1, pct_mean + pct_se)),
      position = position_dodge(width = 0.72),
      width = 0.14,
      linewidth = 0.3
    ) +
    geom_point(
      data = df_rep,
      aes(y = pct, color = timepoint, group = subset_label),
      position = position_jitterdodge(
        jitter.width = 0.08,
        jitter.height = 0,
        dodge.width = 0.72
      ),
      size = 2.0
    ) +
    facet_grid(Status ~ group, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = pal_fill_mlike) +
    scale_color_manual(values = pal_time_gray) +
    scale_y_continuous(
      labels = function(x) paste0(round(100 * x), "%"),
      limits = c(0, 1),
      expand = expansion(mult = c(0, 0.05))
    ) +
    labs(x = NULL, y = y_title) +
    coord_cartesian(clip = "off") +
    theme_fig4(base_size = 20) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5, size = x_text_size),
      strip.text = element_text(face = "bold", size = strip_text_size)
    )
}

make_ETI_violin_splitstatus <- function(seu_obj, add_stats = TRUE) {
  if (!"score_ETI" %in% colnames(seu_obj@meta.data)) stop("Missing score_ETI in meta.data")
  
  df <- seu_obj@meta.data %>%
    tibble::as_tibble(rownames = "cell") %>%
    transmute(
      cell,
      Status = factor(.data[[COL_STATUS]], levels = STATUS_LEVELS),
      timepoint = factor(.data[[COL_TIME]], levels = TIMEPOINTS),
      replicate = .data[[COL_SAMPLE]],
      subset_label_safe = factor(.data$mlike_bin_safe, levels = c("M_like", "All_other_states")),
      score = .data[["score_ETI"]]
    ) %>%
    filter(!is.na(score)) %>%
    mutate(
      subset_label = factor(recode(as.character(subset_label_safe), !!!safe_to_pretty),
                            levels = c("M-like", "All other states"))
    )
  
  df_rep <- df %>%
    group_by(Status, replicate, timepoint, subset_label_safe, subset_label) %>%
    summarise(med_score = median(score, na.rm = TRUE), .groups = "drop")
  
  stats_tbl <- NULL
  if (add_stats) {
    df_delta <- df_rep %>%
      select(Status, replicate, timepoint, subset_label_safe, med_score) %>%
      pivot_wider(names_from = subset_label_safe, values_from = med_score) %>%
      mutate(delta = M_like - All_other_states)
    
    stats_tbl <- df_delta %>%
      group_by(Status) %>%
      summarise(
        mean_delta = mean(delta, na.rm = TRUE),
        p_value = {
          x <- delta[is.finite(delta)]
          if (length(x) < 3) NA_real_ else wilcox.test(
            x,
            mu = 0,
            alternative = "greater",
            exact = FALSE
          )$p.value
        },
        .groups = "drop"
      ) %>%
      mutate(label = paste0("Δ=", formatC(mean_delta, digits = 2, format = "f"), "; ", fmt_p(p_value)))
    
    y_pos <- df %>%
      group_by(Status) %>%
      summarise(
        y_text = max(score, na.rm = TRUE) + 0.12 * (diff(range(score, na.rm = TRUE)) + 1e-6),
        .groups = "drop"
      )
    
    stats_tbl <- left_join(stats_tbl, y_pos, by = "Status") %>%
      mutate(x_text = 1.5)
  }
  
  p <- ggplot(df, aes(x = subset_label, y = score)) +
    geom_violin(
      aes(fill = subset_label),
      trim = TRUE,
      scale = "width",
      color = "grey20",
      linewidth = 0.35
    ) +
    geom_point(
      data = df_rep,
      aes(y = med_score, color = timepoint),
      size = 2.2,
      position = position_jitter(width = 0.08, height = 0)
    ) +
    facet_grid(Status ~ .) +
    scale_fill_manual(values = pal_fill_mlike) +
    scale_color_manual(values = pal_time_gray) +
    labs(x = NULL, y = "Module score", title = "ETI-induced program") +
    coord_cartesian(clip = "off") +
    theme_fig4(base_size = 20) +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = 24),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  if (add_stats) {
    p <- p +
      geom_text(
        data = stats_tbl,
        aes(x = x_text, y = y_text, label = label),
        inherit.aes = FALSE,
        size = 3.0,
        fontface = "bold"
      )
  }
  
  p
}

# ==========================================================
# 6) FIGURE 4 PANELS A-E
# ==========================================================

p4A <- make_program_violin_splitstatus(seu, add_stats = TRUE)

p4B <- make_grouped_pct_panel(
  seu_obj = seu,
  feature_map = cftr_map,
  y_title = "Percent expressed",
  x_text_size = 22,
  strip_text_size = 22
)

p4C <- make_ETI_violin_splitstatus(seu, add_stats = TRUE)

p4D <- make_grouped_pct_panel(
  seu_obj = seu,
  feature_map = cdiff_group_map,
  y_title = "Percent expressed",
  x_text_size = 22,
  strip_text_size = 22
)

p4E <- make_grouped_pct_panel(
  seu_obj = seu,
  feature_map = other_pathogen_map,
  y_title = "Percent expressed",
  x_text_size = 20,
  strip_text_size = 24
)

fig4_final <- (
  p4A /
    ((p4B | p4C) + plot_layout(widths = c(0.9, 1.1))) /
    p4D /
    p4E
) +
  plot_layout(heights = c(1.35, 0.88, 0.98, 0.90)) +
  plot_annotation(tag_levels = "A")

ggsave_both(p4A, "Fig4A_programs", w = 13.4, h = 6.9)
ggsave_both(p4B, "Fig4B_CFTR_percent_expressed", w = 4.4, h = 4.8)
ggsave_both(p4C, "Fig4C_ETI_induced_program", w = 5.8, h = 4.8)
ggsave_both(p4D, "Fig4D_Cdiff_toxin_interaction_genes", w = 11.2, h = 4.9)
ggsave_both(p4E, "Fig4E_other_pathogen_interaction_genes", w = 10.0, h = 4.7)
ggsave_both(fig4_final, "Figure4_final", w = 14, h = 16.5)

# ==========================================================
# 7) FIGURE S4 HELPERS
# ==========================================================

make_state_dotplot_replicate <- function(seu_obj, feature_map, size_mode = c("positive", "above_median"),
                                         size_legend = "Percent\npositive",
                                         color_legend = "Average value\n(z-scaled)") {
  size_mode <- match.arg(size_mode)
  
  feature_map <- feature_map %>%
    filter(feature %in% rownames(seu_obj) | feature %in% colnames(seu_obj@meta.data))
  
  gene_features <- feature_map$feature[feature_map$feature %in% rownames(seu_obj)]
  score_features <- feature_map$feature[feature_map$feature %in% colnames(seu_obj@meta.data)]
  all_features <- unique(c(gene_features, score_features))
  
  if (length(all_features) == 0) return(ggplot() + theme_void())
  
  meta <- seu_obj@meta.data %>%
    tibble::as_tibble(rownames = "cell") %>%
    transmute(
      cell,
      Status = factor(.data[[COL_STATUS]], levels = STATUS_LEVELS),
      timepoint = factor(.data[[COL_TIME]], levels = TIMEPOINTS),
      replicate = .data[[COL_SAMPLE]],
      state = factor(as.character(.data[[STATE_COL]]), levels = state_levels),
      state_label = factor(recode(as.character(state), !!!state_label_map), levels = rev(state_labels))
    )
  
  feature_values <- FetchData(seu_obj, vars = all_features) %>%
    tibble::as_tibble(rownames = "cell")
  
  df <- meta %>%
    inner_join(feature_values, by = "cell") %>%
    pivot_longer(
      cols = all_of(all_features),
      names_to = "feature",
      values_to = "value"
    ) %>%
    left_join(feature_map, by = "feature") %>%
    group_by(feature) %>%
    mutate(
      value_z = zscore(value),
      above_feature_median = value > median(value, na.rm = TRUE),
      positive = value > 0
    ) %>%
    ungroup()
  
  df_rep <- df %>%
    group_by(Status, replicate, timepoint, feature, label, state_label) %>%
    summarise(
      pct_value = if (size_mode == "above_median") {
        mean(above_feature_median, na.rm = TRUE) * 100
      } else {
        mean(positive, na.rm = TRUE) * 100
      },
      avg_value_z = mean(value_z, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      label = factor(label, levels = feature_map$label)
    )
  
  ggplot(df_rep, aes(x = label, y = state_label)) +
    geom_point(aes(size = pct_value, color = avg_value_z)) +
    facet_grid(Status + replicate ~ ., scales = "free_x", space = "free_x") +
    scale_size(
      name = size_legend,
      range = c(0.8, 7),
      breaks = c(25, 50, 75)
    ) +
    scale_color_gradient2(
      name = color_legend,
      low = "white",
      mid = "#E8D6FF",
      high = "#0000FF",
      midpoint = 0,
      breaks = c(0, 1, 2, 3),
      limits = c(0, 3),
      oob = scales::squish
    ) +
    labs(x = NULL, y = NULL) +
    theme_s4(base_size = 22) +
    coord_cartesian(clip = "off") +
    theme(
      strip.text.x = element_blank(),
      strip.text.y = element_text(face = "bold", size = 18),
      axis.text.x = element_text(size = 18, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 18),
      legend.position = "bottom",
      legend.box = "vertical",
      legend.direction = "horizontal",
      legend.spacing.y = unit(0.05, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(t = -4, b = -4)
    ) +
    guides(
      color = guide_colorbar(
        order = 1,
        title.position = "top",
        title.hjust = 0.5,
        barwidth = unit(2.5, "cm"),
        barheight = unit(0.35, "cm")
      ),
      size = guide_legend(
        order = 2,
        title.position = "top",
        nrow = 1,
        override.aes = list(color = "black")
      )
    )
}

# ==========================================================
# 8) FIGURE S4 PANELS A-D
# ==========================================================

pS4A <- make_state_dotplot_replicate(
  seu_obj = seu,
  feature_map = program_map_s4,
  size_mode = "above_median",
  size_legend = "% cells above\nreplicate median",
  color_legend = "Average score\n(z-scaled within replicate)"
)

pS4B <- make_state_dotplot_replicate(
  seu_obj = seu,
  feature_map = cftr_eti_map_s4,
  size_mode = "positive",
  size_legend = "Percent\npositive",
  color_legend = "Average value\n(z-scaled within replicate)"
)

pS4C <- make_state_dotplot_replicate(
  seu_obj = seu,
  feature_map = host_gene_map_s4,
  size_mode = "positive",
  size_legend = "Percent\nexpressed",
  color_legend = "Average expression\n(z-scaled within replicate)"
)

pS4D <- make_state_dotplot_replicate(
  seu_obj = seu,
  feature_map = stem_wnt_map_s4,
  size_mode = "positive",
  size_legend = "Percent\nexpressed",
  color_legend = "Average expression\n(z-scaled within replicate)"
)

# ==========================================================
# 9) FIGURE S4 PANEL E — COMPOSITE VULNERABILITY SCORE
# ==========================================================

composite_score_features <- c(
  program_map_s4$feature,
  "score_ETI"
)
composite_score_features <- composite_score_features[composite_score_features %in% colnames(seu@meta.data)]

composite_gene_features <- unique(c(
  cftr_eti_map_s4$feature,
  host_gene_map_s4$feature
))
composite_gene_features <- composite_gene_features[composite_gene_features %in% rownames(seu)]

score_df <- seu@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  select(cell, all_of(composite_score_features))

expr_df <- FetchData(seu, vars = composite_gene_features) %>%
  tibble::as_tibble(rownames = "cell")

comp_df <- score_df %>%
  inner_join(expr_df, by = "cell")

comp_mat <- comp_df %>%
  select(-cell) %>%
  mutate(across(everything(), zscore)) %>%
  as.data.frame()

seu$Fig4_vulnerability_score <- rowMeans(comp_mat, na.rm = TRUE)

df_comp <- seu@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  transmute(
    cell,
    Status = factor(.data[[COL_STATUS]], levels = STATUS_LEVELS),
    timepoint = factor(.data[[COL_TIME]], levels = TIMEPOINTS),
    replicate = .data[[COL_SAMPLE]],
    state = factor(as.character(.data[[STATE_COL]]), levels = state_levels),
    state_label = factor(recode(as.character(state), !!!state_label_map), levels = state_labels),
    score = Fig4_vulnerability_score
  )

df_comp_rep <- df_comp %>%
  group_by(Status, replicate, timepoint, state_label) %>%
  summarise(med_score = median(score, na.rm = TRUE), .groups = "drop")

pS4E <- ggplot(df_comp, aes(y = state_label, x = score, fill = state_label)) +
  geom_violin(
    trim = TRUE,
    scale = "width",
    color = "grey20",
    linewidth = 0.25
  ) +
  geom_point(
    data = df_comp_rep,
    aes(y = state_label, x = med_score, color = timepoint),
    inherit.aes = FALSE,
    size = 2.5,
    position = position_jitter(width = 0, height = 0.08)
  ) +
  facet_grid(Status + replicate ~ .) +
  scale_fill_manual(values = pal_state, guide = "none") +
  scale_color_manual(values = pal_time_gray) +
  labs(
    x = "Composite vulnerability score\n(z-scaled within replicate)",
    y = NULL
  ) +
  theme_s4(base_size = 22) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    axis.title.x = element_text(face = "bold", size = 22),
    strip.text = element_text(face = "bold", size = 18)
  )

# ==========================================================
# 10) SAVE FIGURE S4 PANELS
# ==========================================================

ggsave_both(pS4A, "FigS4A_program_dotplot_by_replicate", w = 9.5, h = 8.5)
ggsave_both(pS4B, "FigS4B_CFTR_ETI_dotplot_by_replicate", w = 7.2, h = 8.5)
ggsave_both(pS4C, "FigS4C_host_interaction_dotplot_by_replicate", w = 10.5, h = 8.5)
ggsave_both(pS4D, "FigS4D_stem_Wnt_marker_dotplot_by_replicate", w = 8.0, h = 8.5)
ggsave_both(pS4E, "FigS4E_composite_vulnerability_score_by_replicate", w = 6.5, h = 8.5)

figS4_page1 <- (
  (pS4A | pS4B) /
    (pS4C | pS4D)
) +
  plot_layout(
    heights = c(1, 1),
    widths = c(1.05, 0.95)
  ) +
  plot_annotation(tag_levels = "A")

figS4_page2 <- pS4E +
  plot_annotation(tag_levels = list(c("E")))

ggsave_both(figS4_page1, "FigureS4_page1_panels_A_to_D", w = 16, h = 13)
ggsave_both(figS4_page2, "FigureS4_page2_panel_E", w = 8, h = 7.5)

# ==========================================================
# 11) TABLE EXPORTS
# ==========================================================

write.csv(
  df_comp_rep,
  file.path(OUT_TAB, "FigureS4E_composite_vulnerability_replicate_medians.csv"),
  row.names = FALSE
)

fig4A_rep_deltas <- seu@meta.data %>%
  tibble::as_tibble(rownames = "cell") %>%
  transmute(
    cell,
    Status = factor(.data[[COL_STATUS]], levels = STATUS_LEVELS),
    timepoint = factor(.data[[COL_TIME]], levels = TIMEPOINTS),
    replicate = .data[[COL_SAMPLE]],
    subset_label_safe = factor(.data$mlike_bin_safe, levels = c("M_like", "All_other_states")),
    across(all_of(program_scores), ~ .x)
  ) %>%
  pivot_longer(
    cols = all_of(program_scores),
    names_to = "program_key",
    values_to = "score"
  ) %>%
  filter(!is.na(score)) %>%
  group_by(Status, program_key, replicate, timepoint, subset_label_safe) %>%
  summarise(med_score = median(score, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = subset_label_safe, values_from = med_score) %>%
  mutate(delta = M_like - All_other_states)

write.csv(
  fig4A_rep_deltas,
  file.path(OUT_TAB, "Figure4A_program_replicate_unit_deltas.csv"),
  row.names = FALSE
)

# ==========================================================
# 12) DISPLAY
# ==========================================================

p4A
p4B
p4C
p4D
p4E
fig4_final

pS4A
pS4B
pS4C
pS4D
pS4E
figS4_page1
figS4_page2
