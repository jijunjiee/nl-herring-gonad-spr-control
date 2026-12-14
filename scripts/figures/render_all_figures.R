# ==============================================================================
# Batch-Render All 8 Manuscript Figures (Fig 1-7 + Fig S1)
# Usage (from repository root):
#   Rscript scripts/figures/render_all_figures.R ZH   # Chinese submission set
#   Rscript scripts/figures/render_all_figures.R EN   # English submission set
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
LANG <- if (length(args) >= 1 && toupper(args[1]) %in% c("ZH", "EN")) toupper(args[1]) else "ZH"

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
fig_dir  <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/")) else "scripts/figures"

scripts <- c(
  "plot_fig1_study_area.R",
  "plot_fig2_lifehistory.R",
  "plot_fig3_lbb_annual.R",
  "plot_fig4_lbspr_annual.R",
  "plot_fig5_kobe.R",
  "plot_fig6_control_space.R",
  "plot_fig7_gonad_gear.R",
  "plot_figS1_gsi.R"
)

cat(sprintf("=== Rendering all 8 publication figures (LANG = %s) ===\n", LANG))
for (sc in scripts) {
  sc_path <- file.path(fig_dir, sc)
  cat(sprintf("-> Running %s...\n", sc))
  rc <- system2(file.path(R.home("bin"), "Rscript"), args = c(sc_path, LANG))
  if (rc != 0L) stop(sprintf("Failed on %s (exit code %d)", sc, rc))
}
cat("=== All 8 figures rendered successfully! ===\n")
