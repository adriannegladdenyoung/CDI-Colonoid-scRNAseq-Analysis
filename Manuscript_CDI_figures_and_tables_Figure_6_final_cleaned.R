# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

############################################################
# Figure 6 — Wound-like epithelial gaps and CCL20 signaling
# Early host epithelial response to CDI
############################################################

set.seed(123)

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggpubr)
  library(patchwork)
})

############################################################
# 0. Paths and settings
############################################################

BASE_DIR <- file.path(PROJECT_ROOT, "CDI_host_response/Results/Figure6")
OUT_DIR  <- file.path(BASE_DIR, "plots")
dir.create(BASE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)

INPUT_FILES <- c(
  file.path(PROJECT_ROOT, "CDI_host_response/Data/D9_D10_E11_16h_CCL20_Results_Apr2026.csv"),
  file.path(PROJECT_ROOT, "CDI_host_response/Data/E12_16h_CCL20_Results_Apr2026.csv")
)

pal_cond <- c(
  "Mock" = "grey78",
  "CDI"  = "#330066"
)

pal_context <- c(
  "Mock control" = "grey78",
  "Mock"         = "grey55",
  "CDI"          = "#330066"
)

############################################################
# 1. Read and clean ROI-level data
############################################################

dat_raw <- purrr::map_dfr(INPUT_FILES, readr::read_csv, show_col_types = FALSE)

dat <- dat_raw %>%
  filter(str_detect(Label, "CCL20")) %>%
  mutate(
    experiment = str_extract(Label, "D9|D10|E11|E12"),
    condition = case_when(
      str_detect(Label, "Mock") ~ "Mock",
      str_detect(Label, "UK1")  ~ "CDI",
      TRUE ~ NA_character_
    ),
    timepoint = str_extract(Label, "16h"),
    field_id = str_extract(Label, "field_\\d+") %>% str_remove("field_"),
    roi_type = case_when(
      str_detect(Label, regex("control", ignore_case = TRUE)) ~ "intact_control",
      TRUE ~ "wound_adjacent"
    ),
    sample_field = paste(experiment, condition, field_id, sep = "_"),
    condition = factor(condition, levels = c("Mock", "CDI")),
    roi_type = factor(roi_type, levels = c("intact_control", "wound_adjacent"))
  ) %>%
  filter(!is.na(condition), !is.na(experiment), !is.na(field_id))

readr::write_csv(dat, file.path(BASE_DIR, "Figure6_16h_CCL20_ROI_cleaned.csv"))

############################################################
# 2. Define analysis datasets
############################################################

# Wound-like/gap-adjacent ROIs only, used for gap burden and gap-adjacent CCL20 summaries.
gap_dat <- dat %>%
  filter(roi_type == "wound_adjacent")

# Contextual CCL20 comparison: intact Mock regions, Mock wound-adjacent regions, and CDI wound-adjacent regions.
context_dat <- dat %>%
  filter(
    (condition == "Mock" & roi_type == "intact_control") |
      (condition == "Mock" & roi_type == "wound_adjacent") |
      (condition == "CDI"  & roi_type == "wound_adjacent")
  ) %>%
  mutate(
    context_group = case_when(
      condition == "Mock" & roi_type == "intact_control"  ~ "Mock control",
      condition == "Mock" & roi_type == "wound_adjacent" ~ "Mock",
      condition == "CDI"  & roi_type == "wound_adjacent" ~ "CDI"
    ),
    context_group = factor(context_group, levels = c("Mock control", "Mock", "CDI"))
  )

readr::write_csv(gap_dat,     file.path(BASE_DIR, "Figure6_16h_wound_adjacent_only.csv"))
readr::write_csv(context_dat, file.path(BASE_DIR, "Figure6_16h_context_data.csv"))

############################################################
# 3. Field-level summaries
############################################################

gap_field <- gap_dat %>%
  group_by(experiment, condition, field_id, sample_field) %>%
  summarise(
    wound_like_gap_count = n(),
    total_wound_like_gap_area = sum(Area, na.rm = TRUE),
    mean_wound_like_gap_area = mean(Area, na.rm = TRUE),
    median_wound_like_gap_area = median(Area, na.rm = TRUE),
    mean_gap_adjacent_ccl20 = mean(Mean, na.rm = TRUE),
    median_gap_adjacent_ccl20 = median(Mean, na.rm = TRUE),
    .groups = "drop"
  )

context_field <- context_dat %>%
  group_by(experiment, condition, field_id, sample_field, context_group) %>%
  summarise(
    n_roi = n(),
    mean_ccl20 = mean(Mean, na.rm = TRUE),
    median_ccl20 = median(Mean, na.rm = TRUE),
    .groups = "drop"
  )

summary_roi <- gap_dat %>%
  group_by(condition) %>%
  summarise(
    n_roi = n(),
    n_fields = n_distinct(sample_field),
    n_experiments = n_distinct(experiment),
    mean_roi_area = mean(Area, na.rm = TRUE),
    median_roi_area = median(Area, na.rm = TRUE),
    mean_gap_adjacent_ccl20 = mean(Mean, na.rm = TRUE),
    median_gap_adjacent_ccl20 = median(Mean, na.rm = TRUE),
    .groups = "drop"
  )

summary_field <- gap_field %>%
  group_by(condition) %>%
  summarise(
    n_fields = n(),
    n_experiments = n_distinct(experiment),
    mean_gap_count = mean(wound_like_gap_count, na.rm = TRUE),
    median_gap_count = median(wound_like_gap_count, na.rm = TRUE),
    mean_total_gap_area = mean(total_wound_like_gap_area, na.rm = TRUE),
    median_total_gap_area = median(total_wound_like_gap_area, na.rm = TRUE),
    mean_gap_adjacent_ccl20 = mean(mean_gap_adjacent_ccl20, na.rm = TRUE),
    median_gap_adjacent_ccl20 = median(mean_gap_adjacent_ccl20, na.rm = TRUE),
    .groups = "drop"
  )

readr::write_csv(gap_field,     file.path(BASE_DIR, "Figure6_16h_field_summary_main.csv"))
readr::write_csv(context_field, file.path(BASE_DIR, "Figure6_16h_context_field_summary.csv"))
readr::write_csv(summary_roi,   file.path(BASE_DIR, "Figure6_16h_summary_ROI_level.csv"))
readr::write_csv(summary_field, file.path(BASE_DIR, "Figure6_16h_summary_field_level.csv"))

############################################################
# 4. Statistical tests
############################################################

stat_gap_count <- wilcox.test(wound_like_gap_count ~ condition, data = gap_field)
stat_ccl20_field <- wilcox.test(mean_gap_adjacent_ccl20 ~ condition, data = gap_field)

stat_context_field <- pairwise.wilcox.test(
  x = context_field$mean_ccl20,
  g = context_field$context_group,
  p.adjust.method = "BH"
)

sink(file.path(BASE_DIR, "Figure6_16h_stats_output.txt"))
cat("Figure 6 — 16 h wound-like epithelial gap and CCL20 analysis\n\n")
cat("Definitions:\n")
cat("- Wound-like gaps: discrete nuclei-depleted interruptions in epithelial monolayers.\n")
cat("- Gap-adjacent CCL20: CCL20 measured in epithelial regions surrounding wound-like gaps.\n")
cat("- Main unit for statistics: imaging field.\n\n")
cat("ROI counts by condition and ROI type:\n")
print(table(dat$condition, dat$roi_type))
cat("\nField-level wound-like gap count Wilcoxon:\n")
print(stat_gap_count)
cat("\nField-level gap-adjacent CCL20 Wilcoxon:\n")
print(stat_ccl20_field)
cat("\nContextual field-level CCL20 pairwise Wilcoxon:\n")
print(stat_context_field)
cat("\nROI-level summary:\n")
print(summary_roi)
cat("\nField-level summary:\n")
print(summary_field)
sink()

############################################################
# 5. Plot theme
############################################################

theme_fig6 <- theme_classic(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    plot.title = element_blank(),
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

############################################################
# 6. Figure 6B — wound-like gaps per field
############################################################

p6B_gap_count <- ggplot(
  gap_field,
  aes(x = condition, y = wound_like_gap_count, fill = condition)
) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.9) +
  geom_jitter(aes(color = condition), width = 0.12, size = 3.2, alpha = 0.9) +
  scale_fill_manual(values = pal_cond) +
  scale_color_manual(values = pal_cond) +
  stat_pvalue_manual(
    data.frame(
      group1 = "Mock",
      group2 = "CDI",
      xmin = "Mock",
      xmax = "CDI",
      y.position = 35,
      label = "P = 0.0077"
    ),
    label = "label",
    tip.length = 0.02,
    size = 5
  ) +
  labs(x = NULL, y = "Wound-like gaps per field") +
  theme_fig6

############################################################
# 7. Figure 6C — mean CCL20 intensity by context
############################################################

p6C_context <- ggplot(
  context_field,
  aes(x = context_group, y = mean_ccl20, fill = context_group)
) +
  geom_boxplot(outlier.shape = NA, width = 0.60, alpha = 0.9) +
  geom_jitter(aes(color = context_group), width = 0.12, size = 3.2, alpha = 0.9) +
  scale_fill_manual(values = pal_context) +
  scale_color_manual(values = pal_context) +
  stat_pvalue_manual(
    data.frame(
      group1 = "Mock",
      group2 = "CDI",
      y.position = 30000,
      label = "P = 0.0022"
    ),
    label = "label",
    tip.length = 0.02,
    size = 4.5
  ) +
  labs(x = NULL, y = "Mean CCL20 intensity") +
  theme_fig6 +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, color = "black"))

############################################################
# 8. Optional source plots used for QC/source data
############################################################

p_gap_adjacent_ccl20 <- ggplot(
  gap_field,
  aes(x = condition, y = mean_gap_adjacent_ccl20, fill = condition)
) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.9) +
  geom_jitter(aes(color = condition), width = 0.12, size = 3.2, alpha = 0.9) +
  scale_fill_manual(values = pal_cond) +
  scale_color_manual(values = pal_cond) +
  labs(x = NULL, y = "Gap-adjacent CCL20 intensity") +
  theme_fig6

p_total_gap_area <- ggplot(
  gap_field,
  aes(x = condition, y = total_wound_like_gap_area, fill = condition)
) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.9) +
  geom_jitter(aes(color = condition), width = 0.12, size = 3.2, alpha = 0.9) +
  scale_fill_manual(values = pal_cond) +
  scale_color_manual(values = pal_cond) +
  labs(x = NULL, y = "Total wound-like gap area per field") +
  theme_fig6

############################################################
# 9. Save outputs
############################################################

ggsave(file.path(OUT_DIR, "Figure6B_wound_like_gaps_per_field.pdf"), p6B_gap_count, width = 4.2, height = 4.6, useDingbats = FALSE)
ggsave(file.path(OUT_DIR, "Figure6B_wound_like_gaps_per_field.png"), p6B_gap_count, width = 4.2, height = 4.6, dpi = 600, bg = "white")

ggsave(file.path(OUT_DIR, "Figure6C_context_CCL20_field.pdf"), p6C_context, width = 5.4, height = 4.6, useDingbats = FALSE)
ggsave(file.path(OUT_DIR, "Figure6C_context_CCL20_field.png"), p6C_context, width = 5.4, height = 4.6, dpi = 600, bg = "white")

ggsave(file.path(OUT_DIR, "Figure6_source_gap_adjacent_CCL20_field.pdf"), p_gap_adjacent_ccl20, width = 4.2, height = 4.6, useDingbats = FALSE)
ggsave(file.path(OUT_DIR, "Figure6_source_total_wound_like_gap_area.pdf"), p_total_gap_area, width = 4.8, height = 4.6, useDingbats = FALSE)

fig6_quant <- (p6B_gap_count | p6C_context) +
  patchwork::plot_annotation(tag_levels = "B") &
  theme(plot.tag = element_text(face = "bold", size = 20))

ggsave(file.path(OUT_DIR, "Figure6_quant_panels_BC.pdf"), fig6_quant, width = 9.8, height = 4.8, useDingbats = FALSE)
ggsave(file.path(OUT_DIR, "Figure6_quant_panels_BC.png"), fig6_quant, width = 9.8, height = 4.8, dpi = 600, bg = "white")

############################################################
# End of script
############################################################
