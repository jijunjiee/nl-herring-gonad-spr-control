# ==============================================================================
# Install & Verify R 4.5.3 Package Dependencies
# Prerequisite: JAGS 4.3.2 (https://sourceforge.net/projects/mcmc-jags/)
# Usage: Rscript environment/r_packages.R
# ==============================================================================

required_pkgs <- c(
  # Stock assessment (LBB + GTG-LBSPR)
  "rjags", "coda", "LBSPR",
  # Spatial study-area mapping (Figure 1)
  "sf", "rnaturalearth", "rnaturalearthdata", "ggspatial",
  # Publication figures (Nature minimal style, Figures 1-7 & S1)
  "ggplot2", "patchwork", "ggtext", "ggrepel",
  "ragg", "svglite", "systemfonts", "scales"
)

missing <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing) > 0) {
  cat("Installing missing CRAN packages:", paste(missing, collapse = ", "), "\n")
  install.packages(missing, repos = "https://cloud.r-project.org")
}

cat("\n=== Installed R Package Versions ===\n")
cat(sprintf("  %-18s %s\n", "R", paste(R.version$major, R.version$minor, sep = ".")))
if (requireNamespace("rjags", quietly = TRUE)) {
  cat(sprintf("  %-18s %s\n", "JAGS", as.character(rjags::jags.version())))
}
for (p in required_pkgs) {
  cat(sprintf("  %-18s %s\n", p, as.character(packageVersion(p))))
}
