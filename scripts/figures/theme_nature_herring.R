# ==============================================================================
# Shared Nature Minimal Low-Saturation Ocean Theme & Bilingual Style System
# Repository: Newfoundland & Labrador Atlantic Herring (2015-2022)
# Engine: R 4.5.3 + ggplot2 + patchwork + ggtext + ragg + cairo_pdf + svglite
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggtext)
  library(ggrepel)
  library(scales)
  library(grid)
  library(ragg)
  library(svglite)
  library(systemfonts)
})

# Resolve repository root dynamically regardless of current working directory
.resolve_repo_root <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
    cand <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)
    if (dir.exists(file.path(cand, "data", "figure_source_data"))) return(cand)
  }
  wd <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  if (dir.exists(file.path(wd, "data", "figure_source_data"))) return(wd)
  cand2 <- normalizePath(file.path(wd, "..", ".."), winslash = "/", mustWork = FALSE)
  if (dir.exists(file.path(cand2, "data", "figure_source_data"))) return(cand2)
  wd
}

REPO_ROOT <- .resolve_repo_root()
DATA_DIR  <- file.path(REPO_ROOT, "data", "figure_source_data")
FIG_OUT   <- file.path(REPO_ROOT, "figures")

# Register static Noto Sans SC Regular (400) + Bold (700) on Windows to avoid VF-Thin shadowing
.register_nature_fonts <- function() {
  noto_reg  <- "C:/Windows/Fonts/Noto Sans SC (TrueType).otf"
  noto_bold <- "C:/Windows/Fonts/Noto Sans SC Bold (TrueType).otf"
  if (file.exists(noto_reg) && file.exists(noto_bold)) {
    tryCatch(
      systemfonts::register_font(
        name       = "NatureSansZH",
        plain      = noto_reg,
        bold       = noto_bold,
        italic     = noto_reg,
        bolditalic = noto_bold
      ),
      error = function(e) NULL
    )
  }
}
.register_nature_fonts()

# ------------------------------------------------------------------------------
# 1. Master Locked 5-Color Low-Saturation Ocean Palette (Colorblind-Safe)
# ------------------------------------------------------------------------------
PAL <- list(
  blue   = "#1F4E79",
  green  = "#2E7D6B",
  red    = "#B84A39",
  gold   = "#D4882A",
  plum   = "#6C5B7B",
  ink    = "#111111",
  dark   = "#2B343B",
  muted  = "#5B656E",
  hair   = "#DCE2E8",
  fill_blue  = "#DCE7F1",
  fill_green = "#E0EFEA",
  fill_red   = "#F4DDD9",
  fill_cream = "#FAF0D4",
  fill_plum  = "#E9E4EE",
  kobe_green  = "#E3F2E8",
  kobe_yellow = "#FCF5DF",
  kobe_red    = "#F7E2E0"
)

# ------------------------------------------------------------------------------
# 2. Cross-Platform Typography Resolver (ZH / EN)
# ------------------------------------------------------------------------------
get_font_family <- function(lang = "ZH", device = "ragg") {
  if (toupper(lang) == "EN") return("Arial")
  sys <- Sys.info()[["sysname"]]
  if (identical(sys, "Windows")) {
    if (device == "cairo_pdf") return("Microsoft YaHei")
    if ("NatureSansZH" %in% systemfonts::registry_fonts()$family) return("NatureSansZH")
    return("Microsoft YaHei")
  }
  if (identical(sys, "Darwin")) return("PingFang SC")
  "Noto Sans CJK SC"
}

# ------------------------------------------------------------------------------
# 3. Nature Minimal Open-Frame Theme
# ------------------------------------------------------------------------------
theme_nature_open <- function(base_size = 8.2, lang = "ZH", device = "ragg", legend_markdown = TRUE) {
  fam <- get_font_family(lang, device = device)
  leg_txt_el <- if (legend_markdown) {
    element_markdown(family = fam, size = base_size * 0.87, colour = PAL$ink)
  } else {
    element_text(family = fam, size = base_size * 0.87, colour = PAL$ink)
  }
  theme_classic(base_size = base_size, base_family = fam) %+replace%
    theme(
      text              = element_text(family = fam, colour = PAL$ink),
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      panel.grid        = element_blank(),
      axis.line         = element_line(colour = PAL$ink, linewidth = 0.45, lineend = "square"),
      axis.ticks        = element_line(colour = PAL$ink, linewidth = 0.42),
      axis.ticks.length = unit(2.8, "pt"),
      axis.text         = element_text(family = fam, size = base_size * 0.91, colour = PAL$ink),
      axis.title.x      = element_markdown(
        family = fam, size = base_size * 1.00, colour = PAL$ink,
        margin = margin(t = 5, b = 1)
      ),
      axis.title.y      = element_markdown(
        family = fam, size = base_size * 1.00, colour = PAL$ink,
        angle = 90, vjust = 0.5, hjust = 0.5,
        margin = margin(r = 5, l = 1)
      ),
      legend.background     = element_rect(fill = "transparent", colour = NA),
      legend.key            = element_rect(fill = "transparent", colour = NA),
      legend.text           = leg_txt_el,
      legend.title          = element_blank(),
      legend.key.height     = unit(9.5, "pt"),
      legend.key.width      = unit(15, "pt"),
      legend.spacing.y      = unit(1.0, "pt"),
      legend.margin         = margin(2, 3, 2, 3),
      legend.box.margin     = margin(0, 0, 0, 0),
      plot.margin           = margin(t = 8, r = 8, b = 4, l = 6, unit = "pt"),
      plot.tag              = element_text(
        family = "Arial", face = "bold", size = 10.5, colour = PAL$ink
      ),
      plot.tag.position     = c(-0.02, 1.02)
    )
}

# ------------------------------------------------------------------------------
# 4. Nature Crisp Thin-Box Theme (For Kobe & 2D Contour Surfaces Only)
# ------------------------------------------------------------------------------
theme_nature_box <- function(base_size = 8.2, lang = "ZH", device = "ragg", legend_markdown = TRUE) {
  theme_nature_open(base_size = base_size, lang = lang, device = device, legend_markdown = legend_markdown) %+replace%
    theme(
      axis.line    = element_blank(),
      panel.border = element_rect(fill = NA, colour = PAL$ink, linewidth = 0.50)
    )
}

# ------------------------------------------------------------------------------
# 5. Portable Multi-Format Exporter (.pdf + .svg + 600 DPI .png)
# ------------------------------------------------------------------------------
save_nature_fig <- function(
    plot_ragg,
    stem,
    width_in = 7.205,
    height_in = 5.85,
    plot_pdf = NULL,
    out_dirs = c(FIG_OUT)
) {
  if (is.null(plot_pdf)) plot_pdf <- plot_ragg
  for (d in out_dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

  d0 <- out_dirs[1]
  pdf_0 <- file.path(d0, paste0(stem, ".pdf"))
  svg_0 <- file.path(d0, paste0(stem, ".svg"))
  png_0 <- file.path(d0, paste0(stem, ".png"))

  cairo_pdf(filename = pdf_0, width = width_in, height = height_in, bg = "white")
  print(plot_pdf)
  dev.off()

  svglite::svglite(filename = svg_0, width = width_in, height = height_in, bg = "white")
  print(plot_ragg)
  dev.off()

  ragg::agg_png(
    filename = png_0, width = width_in, height = height_in,
    units = "in", res = 600, background = "white"
  )
  print(plot_ragg)
  dev.off()

  if (length(out_dirs) > 1) {
    for (d in out_dirs[-1]) {
      file.copy(pdf_0, file.path(d, basename(pdf_0)), overwrite = TRUE)
      file.copy(svg_0, file.path(d, basename(svg_0)), overwrite = TRUE)
      file.copy(png_0, file.path(d, basename(png_0)), overwrite = TRUE)
    }
  }
  cat(sprintf("[SUCCESS] Exported %s (.pdf / .svg / .png 600 DPI) -> %s\n", stem, d0))
}
