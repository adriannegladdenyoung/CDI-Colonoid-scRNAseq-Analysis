# Configurable project root (defaults to the current working directory).
# Set CDI_PROJECT_ROOT to the directory containing the input/output folders.
PROJECT_ROOT <- Sys.getenv("CDI_PROJECT_ROOT", unset = ".")

OUTDIR_MAIN <- file.path(PROJECT_ROOT, "CDI_host_response/Results/A regenerative epithelial cell state concentrates host programs associated with Clostridioides difficile vulnerability_RESULTS/supplemental")
dir.create(OUTDIR_MAIN, showWarnings = FALSE, recursive = TRUE)



# ==========================================================
# Software/package versions used in manuscript
# ==========================================================

packages_used <- c(
  "Seurat",
  "SeuratObject",
  "harmony",
  "SingleR",
  "slingshot",
  "CytoTRACE2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "rrvgo",
  "UCell",
  "velocyto.R",
  "DropletUtils",
  "SingleCellExperiment",
  "scuttle",
  "scater",
  "scran",
  "celldex",
  "ggplot2",
  "patchwork",
  "cowplot",
  "ComplexHeatmap",
  "circlize",
  "viridis",
  "RColorBrewer",
  "dplyr",
  "tidyr",
  "tibble",
  "purrr",
  "stringr",
  "forcats",
  "readr",
  "Matrix",
  "data.table",
  "openxlsx"
)

pkg_versions <- data.frame(
  package = packages_used,
  version = sapply(packages_used, function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) {
      as.character(packageVersion(pkg))
    } else {
      NA_character_
    }
  }),
  row.names = NULL
)

pkg_versions <- pkg_versions |>
  dplyr::arrange(package)

print(pkg_versions)

write.csv(
  pkg_versions,
  file.path(
    OUTDIR_MAIN,
    "TableS_software_package_versions.csv"
  ),
  row.names = FALSE
)

# Optional full session info
writeLines(
  capture.output(sessionInfo()),
  file.path(
    OUTDIR_MAIN,
    "sessionInfo_manuscript.txt"
  )
)
