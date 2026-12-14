# ==============================================================================
# Figure 1 (Nature Minimal Low-Saturation Ocean Style — R sf + ggplot2)
# Study Area, Official NAFO Divisions (2J/3K/3L/3Ps), 26+1 DFO Coastal
# Statistical Areas (2015-2022, n = 9,407, M = 193), NW Atlantic Locator,
# Unified NAFO + Sample-Size Legend Card, and Pixel-Identical East/South Coast
# Zoom Insets with Clean Single Directional Arrows.
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
LANG <- if (length(args) >= 1 && toupper(args[1]) %in% c("ZH", "EN")) toupper(args[1]) else "ZH"

suppressPackageStartupMessages({
  library(sf)
  library(ggspatial)
})
sf_use_s2(FALSE)

.fig_script_dir <- local({
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a) > 0) dirname(normalizePath(sub("^--file=", "", a[1]), winslash = "/")) else "scripts/figures"
})
source(file.path(.fig_script_dir, "theme_nature_herring.R"))
# DATA_DIR resolved dynamically by theme_nature_herring.R
GEO_DIR  <- file.path(REPO_ROOT, "data", "geo")

TXT <- list(
  ZH = list(
    stem       = "Fig1_StudyArea_Sampling_ZH",
    title_b    = "东岸高密渔区放大 (3L，n = 4,054)",
    title_c    = "南岸高密渔区放大 (3Ps，n = 3,231)",
    loc_title  = "西北大西洋",
    nl_land    = "纽芬兰岛",
    lab_land   = "拉布拉多",
    nafo_leg   = "NAFO 分区样本量 (n)",
    size_leg   = "统计区样本量 (n)",
    shelf_lbl  = "200 m 等深线",
    bays = list(
      wb  = "白湾",
      ndb = "圣母湾",
      bb  = "博纳维斯塔湾",
      tb  = "特里尼蒂湾",
      cb  = "康塞普申湾",
      smb = "圣玛丽湾",
      pb  = "普拉森舍湾",
      fb  = "福琼湾"
    )
  ),
  EN = list(
    stem       = "Fig1_StudyArea_Sampling_EN",
    title_b    = "East Coast Zoom (3L, n = 4,054)",
    title_c    = "South Coast Zoom (3Ps, n = 3,231)",
    loc_title  = "NW Atlantic",
    nl_land    = "Newfoundland",
    lab_land   = "Labrador",
    nafo_leg   = "NAFO division (n)",
    size_leg   = "Statistical area (n)",
    shelf_lbl  = "200 m isobath",
    bays = list(
      wb  = "White Bay",
      ndb = "Notre Dame Bay",
      bb  = "Bonavista Bay",
      tb  = "Trinity Bay",
      cb  = "Conception Bay",
      smb = "St. Mary's Bay",
      pb  = "Placentia Bay",
      fb  = "Fortune Bay"
    )
  )
)
T <- TXT[[LANG]]

land10m   <- readRDS(file.path(GEO_DIR, "nw_atlantic_land10m.rds"))
ctry50m   <- readRDS(file.path(GEO_DIR, "nw_atlantic_countries50m.rds"))
bathy200m <- readRDS(file.path(GEO_DIR, "nw_atlantic_bathy200m.rds"))

df_nafo <- read.csv(file.path(DATA_DIR, "fig0_nafo_summary.csv"), stringsAsFactors = FALSE)
df_area <- read.csv(file.path(DATA_DIR, "fig0_area_sampling.csv"), stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 1. Official NAFO Convention Annex III Division Polygons (2J, 3K, 3L, 3Ps)
# ------------------------------------------------------------------------------
make_poly <- function(coords_mat) st_polygon(list(coords_mat))

poly_2J <- make_poly(matrix(c(
  -60.5, 52.25,  -46.5, 52.25,  -46.5, 55.33,  -60.5, 55.33,  -60.5, 52.25
), ncol = 2, byrow = TRUE))

poly_3K <- make_poly(matrix(c(
  -57.5, 49.25,  -46.5, 49.25,  -46.5, 52.25,  -57.5, 52.25,  -57.5, 49.25
), ncol = 2, byrow = TRUE))

poly_3L <- make_poly(matrix(c(
  -55.00, 49.25,  -46.50, 49.25,  -46.50, 46.00,  -54.50, 46.00,
  -54.19, 46.82,  -54.10, 47.70,  -55.00, 49.25
), ncol = 2, byrow = TRUE))

poly_3Ps <- make_poly(matrix(c(
  -57.72, 47.51,  -56.00, 48.10,  -54.10, 47.70,  -54.19, 46.82,
  -54.50, 46.00,  -54.50, 44.80,  -58.82, 44.80,  -58.82, 46.845,
  -57.72, 47.51
), ncol = 2, byrow = TRUE))

nafo_sf <- st_sf(
  nafo_div = factor(c("2J", "3K", "3L", "3Ps"), levels = c("2J", "3K", "3Ps", "3L")),
  geometry = st_sfc(poly_2J, poly_3K, poly_3L, poly_3Ps, crs = 4326)
)
nafo_sf <- merge(nafo_sf, df_nafo, by = "nafo_div", sort = FALSE)
nafo_sf$nafo_band <- factor(
  nafo_sf$nafo_div,
  levels = c("2J", "3K", "3Ps", "3L"),
  labels = c("2J (148)", "3K (1,974)", "3Ps (3,231)", "3L (4,054)")
)

nafo_lines <- st_sf(
  seg = c("2J_3K", "3K_3L", "3L_3Ps", "3Ps_3Pn", "3L_south"),
  geometry = st_sfc(
    st_linestring(matrix(c(-55.65, 52.25, -46.8, 52.25), ncol = 2, byrow = TRUE)),
    st_linestring(matrix(c(-53.47, 49.25, -46.8, 49.25), ncol = 2, byrow = TRUE)),
    st_linestring(matrix(c(-54.19, 46.82, -54.50, 46.00, -54.50, 45.00), ncol = 2, byrow = TRUE)),
    st_linestring(matrix(c(-57.72, 47.51, -58.82, 46.845, -59.50, 46.43), ncol = 2, byrow = TRUE)),
    st_linestring(matrix(c(-54.50, 46.00, -46.8, 46.00), ncol = 2, byrow = TRUE)),
    crs = 4326
  )
)

# ------------------------------------------------------------------------------
# 2. True-Circular Graduated Bubble Polygon Builder (Cosine-Lat Corrected!)
#    Plots largest bubbles first so smaller nearby bays remain clearly visible.
# ------------------------------------------------------------------------------
make_bubble_polygons <- function(df, r_base = 0.065, r_scale = 0.0044, cos_lat = 0.65, n_pts = 56) {
  df <- df[order(-df$n_total), , drop = FALSE]
  th <- seq(0, 2 * pi, length.out = n_pts)
  out <- vector("list", nrow(df))
  for (i in seq_len(nrow(df))) {
    r <- r_base + r_scale * sqrt(df$n_total[i])
    out[[i]] <- data.frame(
      id        = sprintf("%02d_%s", i, df$area_code[i]),
      area_code = df$area_code[i],
      n_total   = df$n_total[i],
      x         = df$lon[i] + (r / cos_lat) * cos(th),
      y         = df$lat[i] + r * sin(th),
      stringsAsFactors = FALSE
    )
  }
  res <- do.call(rbind, out)
  res$id <- factor(res$id, levels = unique(res$id))
  res
}

make_circle_df <- function(x0, y0, r, cos_lat = 0.65, grp = "c1", n_pts = 56) {
  th <- seq(0, 2 * pi, length.out = n_pts)
  data.frame(x = x0 + (r / cos_lat) * cos(th), y = y0 + r * sin(th), grp = grp)
}

# EXACT MATCHED-ASPECT ZOOM BOXES (BOTH W/H = 1.050 -> Pixel-Identical Frames!)
MAIN_LIM <- c(xmin = -60.20, xmax = -47.00, ymin = 45.20, ymax = 54.40)
# 3L East Coast: dx=3.00, dy=1.90, cos(48.37)=0.6643 -> W/H = 1.0489
BOX_B    <- c(xmin = -54.90, xmax = -51.90, ymin = 47.42, ymax = 49.32)
# 3Ps South Coast: dx=2.88, dy=1.87, cos(47.015)=0.6818 -> W/H = 1.0500
BOX_C    <- c(xmin = -56.18, xmax = -53.30, ymin = 46.08, ymax = 47.95)

build_fig1_map <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  bub_a <- make_bubble_polygons(df_area, r_base = 0.068, r_scale = 0.0044, cos_lat = 0.645)
  df_b  <- df_area[df_area$zoom_panel == "b_3L", ]
  bub_b <- make_bubble_polygons(df_b,    r_base = 0.026, r_scale = 0.0017, cos_lat = 0.664)
  df_c  <- df_area[df_area$zoom_panel == "c_3Ps", ]
  bub_c <- make_bubble_polygons(df_c,    r_base = 0.032, r_scale = 0.0020, cos_lat = 0.682)

  nafo_fills <- c(
    "2J (148)"    = "#EDF4F9",
    "3K (1,974)"  = "#D5E5F1",
    "3Ps (3,231)" = "#B5CFE3",
    "3L (4,054)"  = "#95BAD6"
  )

  # Unified legend card bottom circles (exact terracotta bubbles matching map scale!)
  r_100  <- 0.068 + 0.0044 * sqrt(100)
  r_500  <- 0.068 + 0.0044 * sqrt(500)
  r_1400 <- 0.068 + 0.0044 * sqrt(1400)
  sz_y   <- 46.48
  circ_df <- rbind(
    make_circle_df(-59.45, sz_y, r_100,  cos_lat = 0.645, grp = "c100"),
    make_circle_df(-58.62, sz_y, r_500,  cos_lat = 0.645, grp = "c500"),
    make_circle_df(-57.62, sz_y, r_1400, cos_lat = 0.645, grp = "c1400")
  )

  # ============================================================================
  # Inset 0: NW Atlantic Macro Locator
  # ============================================================================
  p_loc <- ggplot() +
    geom_sf(data = ctry50m, fill = "#EAE7E0", colour = "#6E7780", linewidth = 0.22) +
    annotate(
      "rect",
      xmin = MAIN_LIM["xmin"], xmax = MAIN_LIM["xmax"],
      ymin = MAIN_LIM["ymin"], ymax = MAIN_LIM["ymax"],
      fill = alpha(PAL$red, 0.24), colour = PAL$red, linewidth = 0.55
    ) +
    annotate(
      "text", x = -54.0, y = 39.2, label = T$loc_title,
      family = FAM, size = 2.05, colour = PAL$blue, fontface = "bold"
    ) +
    coord_sf(xlim = c(-80, -40), ylim = c(35, 62), expand = FALSE) +
    theme_void() +
    theme(
      panel.background = element_rect(fill = "#E4EFF6", colour = PAL$ink, linewidth = 0.45),
      plot.background  = element_rect(fill = "transparent", colour = NA),
      plot.margin      = margin(0, 0, 0, 0)
    )

  # ============================================================================
  # Main Study-Area Map (Clean Terracotta Bubbles + Unified NAFO & Size Legend)
  # ============================================================================
  p_a <- ggplot() +
    geom_sf(data = nafo_sf, aes(fill = nafo_band), colour = NA, alpha = 0.92, show.legend = FALSE) +
    geom_sf(data = bathy200m, fill = NA, colour = alpha("#4E7391", 0.42), linewidth = 0.30) +
    geom_sf(data = nafo_lines, colour = "#2B4C6B", linewidth = 0.50, linetype = "42") +
    geom_sf(data = land10m, fill = "#F2EFE9", colour = "#3B4650", linewidth = 0.32) +
    geom_polygon(
      data = bub_a,
      aes(x = x, y = y, group = id),
      fill = alpha(PAL$red, 0.88), colour = "white", linewidth = 0.28
    ) +
    # Unified Single White Legend Card (Top: 1-Col 4-Step NAFO Ramp | Bottom: Terracotta Size Bubbles)
    annotate("rect", xmin = -59.95, xmax = -57.05, ymin = 45.96, ymax = 48.74, fill = alpha("white", 0.94), colour = "#C8D0D8", linewidth = 0.38) +
    # -- Top section: NAFO 4-step ocean-blue choropleth legend (clean 1-column vertical ramp -> ZERO overlap!)
    annotate("text", x = -59.76, y = 48.62, label = T$nafo_leg, family = FAM, size = 2.08, fontface = "bold", colour = PAL$ink, hjust = 0, vjust = 1) +
    annotate("rect", xmin = -59.76, xmax = -59.22, ymin = 48.12, ymax = 48.31, fill = "#EDF4F9", colour = "#9CB2C4", linewidth = 0.24) +
    annotate("rect", xmin = -59.76, xmax = -59.22, ymin = 47.85, ymax = 48.04, fill = "#D5E5F1", colour = "#8AA4B9", linewidth = 0.24) +
    annotate("rect", xmin = -59.76, xmax = -59.22, ymin = 47.58, ymax = 47.77, fill = "#B5CFE3", colour = "#7492AC", linewidth = 0.24) +
    annotate("rect", xmin = -59.76, xmax = -59.22, ymin = 47.31, ymax = 47.50, fill = "#95BAD6", colour = "#5D7F9C", linewidth = 0.24) +
    annotate("text", x = -59.06, y = 48.215, label = "2J (148)",    family = "Arial", size = 1.98, colour = PAL$ink, hjust = 0, vjust = 0.5) +
    annotate("text", x = -59.06, y = 47.945, label = "3K (1,974)",  family = "Arial", size = 1.98, colour = PAL$ink, hjust = 0, vjust = 0.5) +
    annotate("text", x = -59.06, y = 47.675, label = "3Ps (3,231)", family = "Arial", size = 1.98, colour = PAL$ink, hjust = 0, vjust = 0.5) +
    annotate("text", x = -59.06, y = 47.405, label = "3L (4,054)",  family = "Arial", size = 1.98, colour = PAL$ink, hjust = 0, vjust = 0.5) +
    # -- Subtle horizontal hairline divider
    annotate("segment", x = -59.76, xend = -57.22, y = 47.18, yend = 47.18, colour = "#D8DFE6", linewidth = 0.30) +
    # -- Bottom section: Horizontal 3-circle terracotta bubble sample-size legend
    annotate("text", x = -59.76, y = 47.06, label = T$size_leg, family = FAM, size = 2.08, fontface = "bold", colour = PAL$ink, hjust = 0, vjust = 1) +
    geom_polygon(data = circ_df, aes(x = x, y = y, group = grp), fill = alpha(PAL$red, 0.88), colour = "white", linewidth = 0.28) +
    geom_path(data = circ_df, aes(x = x, y = y, group = grp), colour = PAL$red, linewidth = 0.20) +
    annotate("text", x = -59.45, y = 46.11, label = "100",   family = "Arial", size = 1.96, colour = PAL$ink, hjust = 0.5) +
    annotate("text", x = -58.62, y = 46.11, label = "500",   family = "Arial", size = 1.96, colour = PAL$ink, hjust = 0.5) +
    annotate("text", x = -57.62, y = 46.11, label = "1,400", family = "Arial", size = 1.96, colour = PAL$ink, hjust = 0.5) +
    # Clean black zoom boxes matching right-hand panels 1-to-1
    annotate("rect", xmin = BOX_B["xmin"], xmax = BOX_B["xmax"], ymin = BOX_B["ymin"], ymax = BOX_B["ymax"], fill = NA, colour = PAL$ink, linewidth = 0.65) +
    annotate("rect", xmin = BOX_C["xmin"], xmax = BOX_C["xmax"], ymin = BOX_C["ymin"], ymax = BOX_C["ymax"], fill = NA, colour = PAL$ink, linewidth = 0.65) +
    # Geographic & NAFO labels
    annotate("text", x = -56.45, y = 48.98, label = T$nl_land,  family = FAM, size = 2.65, colour = "#4B545D", fontface = "bold") +
    annotate("text", x = -58.95, y = 51.45, label = T$lab_land, family = FAM, size = 2.40, colour = "#4B545D", fontface = "bold") +
    annotate("text", x = -51.10, y = 53.55, label = "NAFO 2J",  family = "Arial", size = 2.88, colour = "#1F4E79", fontface = "bold") +
    annotate("text", x = -51.10, y = 53.12, label = "n = 148 (3)", family = "Arial", size = 2.18, colour = "#3B5F80") +
    annotate("text", x = -51.35, y = 50.92, label = "NAFO 3K",  family = "Arial", size = 2.88, colour = "#1F4E79", fontface = "bold") +
    annotate("text", x = -51.35, y = 50.48, label = "n = 1,974 (40)", family = "Arial", size = 2.18, colour = "#3B5F80") +
    annotate("text", x = -49.55, y = 48.20, label = "NAFO 3L",  family = "Arial", size = 2.95, colour = "#143A5E", fontface = "bold") +
    annotate("text", x = -49.55, y = 47.76, label = "n = 4,054 (83)", family = "Arial", size = 2.22, colour = "#1F4E79") +
    annotate("text", x = -55.45, y = 45.78, label = "NAFO 3Ps", family = "Arial", size = 2.85, colour = "#143A5E", fontface = "bold") +
    annotate("text", x = -55.45, y = 45.40, label = "n = 3,231 (67)", family = "Arial", size = 2.15, colour = "#1F4E79") +
    annotate("text", x = -48.35, y = 46.38, label = T$shelf_lbl, family = FAM, size = 1.98, colour = "#4E7391", angle = -32) +
    annotate("richtext", x = -56.92, y = 50.48, label = T$bays$wb,  family = FAM, size = 2.12, colour = PAL$dark, fill = alpha("white", 0.72), label.color = NA, label.padding = unit(c(0.5, 1.5, 0.5, 1.5), "pt")) +
    annotate("richtext", x = -54.75, y = 50.18, label = T$bays$ndb, family = FAM, size = 2.12, colour = PAL$dark, fill = alpha("white", 0.72), label.color = NA, label.padding = unit(c(0.5, 1.5, 0.5, 1.5), "pt")) +
    # Crisp North Arrow + True-Latitude 200 km Scale Bar
    annotation_north_arrow(
      location = "tr", which_north = "true",
      pad_x = unit(0.16, "in"), pad_y = unit(0.12, "in"),
      height = unit(0.40, "in"), width = unit(0.40, "in"),
      style = north_arrow_fancy_orienteering(
        fill = c(PAL$ink, "white"), line_col = PAL$ink,
        text_family = "Arial", text_size = 7.2, text_col = PAL$ink
      )
    ) +
    annotate("rect", xmin = -59.85, xmax = -58.57, ymin = 45.42, ymax = 45.55, fill = PAL$ink, colour = PAL$ink, linewidth = 0.35) +
    annotate("rect", xmin = -58.57, xmax = -57.29, ymin = 45.42, ymax = 45.55, fill = "white", colour = PAL$ink, linewidth = 0.35) +
    annotate("text", x = -59.85, y = 45.62, label = "0",      family = "Arial", size = 1.98, colour = PAL$ink, vjust = 0) +
    annotate("text", x = -58.57, y = 45.62, label = "100",    family = "Arial", size = 1.98, colour = PAL$ink, vjust = 0) +
    annotate("text", x = -57.29, y = 45.62, label = "200 km", family = "Arial", size = 1.98, colour = PAL$ink, vjust = 0, hjust = 0.35) +
    scale_fill_manual(values = nafo_fills) +
    scale_x_continuous(breaks = seq(-60, -48, 2)) +
    scale_y_continuous(breaks = seq(46, 54, 2)) +
    coord_sf(xlim = MAIN_LIM[c("xmin", "xmax")], ylim = MAIN_LIM[c("ymin", "ymax")], expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_nature_box(base_size = 7.8, lang = LANG, device = device, legend_markdown = FALSE) +
    theme(
      panel.background = element_rect(fill = "#F5F9FC", colour = NA),
      axis.text        = element_text(family = "Arial", size = 7.0, colour = PAL$ink),
      plot.margin      = margin(t = 12, r = 4, b = 4, l = 4, unit = "pt")
    )

  # ============================================================================
  # Top-Right Zoom — East Coast 3L Bays (W/H = 1.049 — Pixel-Equal to 3Ps!)
  # ============================================================================
  lbl_b <- data.frame(
    area_code = c("C10", "C11", "C12", "C13", "D15", "D16", "D17", "D18", "D19", "E20", "E21", "E22"),
    lx = c(-52.96, -54.15, -53.98, -52.82, -52.60, -53.88, -54.18, -53.38, -52.72, -52.40, -52.58, -52.44),
    ly = c( 49.14,  48.92,  48.62,  48.78,  48.46,  48.32,  47.92,  47.62,  48.20,  48.03,  47.82,  47.62),
    txt = c("C10", "C11 (526)", "C12", "C13", "D15", "D16", "D17 (1,445)", "D18", "D19", "E20", "E21", "E22 (647)"),
    stringsAsFactors = FALSE
  )
  lbl_b <- merge(lbl_b, df_b[, c("area_code", "lon", "lat")], by = "area_code")

  p_b <- ggplot() +
    geom_sf(data = nafo_sf, aes(fill = nafo_band), colour = NA, alpha = 0.92, show.legend = FALSE) +
    geom_sf(data = nafo_lines, colour = "#2B4C6B", linewidth = 0.48, linetype = "42") +
    geom_sf(data = land10m, fill = "#F2EFE9", colour = "#3B4650", linewidth = 0.34) +
    geom_segment(data = lbl_b, aes(x = lon, y = lat, xend = lx, yend = ly), colour = PAL$muted, linewidth = 0.25) +
    geom_polygon(
      data = bub_b,
      aes(x = x, y = y, group = id),
      fill = alpha(PAL$red, 0.88), colour = "white", linewidth = 0.28
    ) +
    geom_label(
      data = lbl_b,
      aes(x = lx, y = ly, label = txt),
      family = "Arial", size = 1.98, fontface = "bold", colour = PAL$ink,
      fill = alpha("white", 0.82), linewidth = 0, label.padding = unit(0.08, "lines")
    ) +
    annotate("text", x = -54.28, y = 49.14, label = T$bays$bb, family = FAM, size = 2.25, colour = PAL$blue, fontface = "bold", hjust = 0.5) +
    annotate("text", x = -54.35, y = 48.18, label = T$bays$tb, family = FAM, size = 2.25, colour = PAL$blue, fontface = "bold", hjust = 0.5) +
    annotate("text", x = -52.44, y = 47.48, label = T$bays$cb, family = FAM, size = 2.18, colour = PAL$blue, fontface = "bold", hjust = 0.5) +
    scale_fill_manual(values = nafo_fills) +
    scale_x_continuous(breaks = seq(-54.5, -52.5, 1.0)) +
    scale_y_continuous(breaks = seq(47.5, 49.0, 0.5)) +
    coord_sf(xlim = BOX_B[c("xmin", "xmax")], ylim = BOX_B[c("ymin", "ymax")], expand = FALSE) +
    labs(x = NULL, y = NULL, title = T$title_b) +
    theme_nature_box(base_size = 7.6, lang = LANG, device = device, legend_markdown = FALSE) +
    theme(
      panel.background = element_rect(fill = "#95BAD6", colour = NA),
      axis.text        = element_text(family = "Arial", size = 6.6, colour = PAL$ink),
      plot.title       = element_text(family = FAM, size = 7.5, face = "bold", colour = PAL$ink, hjust = 0.5, margin = margin(b = 2)),
      plot.margin      = margin(t = 3, r = 6, b = 3, l = 4, unit = "pt")
    )

  # ============================================================================
  # Bottom-Right Zoom — South Coast 3Ps Bays (W/H = 1.050 — Pixel-Equal to 3L!)
  # ============================================================================
  lbl_c <- data.frame(
    area_code = c("I35", "I34", "H31", "H30", "H29", "G28"),
    lx = c(-55.76, -54.96, -54.96, -54.02, -54.52, -53.72),
    ly = c( 47.16,  47.72,  46.96,  47.60,  46.76,  46.58),
    txt = c("I35 (250)", "I34 (1,214)", "H31 (450)", "H30 (818)", "H29 (399)", "G28 (200)"),
    stringsAsFactors = FALSE
  )
  lbl_c <- merge(lbl_c, df_c[, c("area_code", "lon", "lat")], by = "area_code")

  p_c <- ggplot() +
    geom_sf(data = nafo_sf, aes(fill = nafo_band), colour = NA, alpha = 0.92, show.legend = FALSE) +
    geom_sf(data = nafo_lines, colour = "#2B4C6B", linewidth = 0.48, linetype = "42") +
    geom_sf(data = land10m, fill = "#F2EFE9", colour = "#3B4650", linewidth = 0.34) +
    geom_segment(data = lbl_c, aes(x = lon, y = lat, xend = lx, yend = ly), colour = PAL$muted, linewidth = 0.25) +
    geom_polygon(
      data = bub_c,
      aes(x = x, y = y, group = id),
      fill = alpha(PAL$red, 0.88), colour = "white", linewidth = 0.28
    ) +
    geom_label(
      data = lbl_c,
      aes(x = lx, y = ly, label = txt),
      family = "Arial", size = 2.02, fontface = "bold", colour = PAL$ink,
      fill = alpha("white", 0.82), linewidth = 0, label.padding = unit(0.08, "lines")
    ) +
    annotate("text", x = -55.78, y = 47.82, label = T$bays$fb,  family = FAM, size = 2.22, colour = PAL$blue, fontface = "bold", hjust = 0.5) +
    annotate("text", x = -54.26, y = 47.82, label = T$bays$pb,  family = FAM, size = 2.22, colour = PAL$blue, fontface = "bold", hjust = 0.5) +
    annotate("text", x = -53.72, y = 46.28, label = T$bays$smb, family = FAM, size = 2.18, colour = PAL$blue, fontface = "bold", hjust = 0.5) +
    scale_fill_manual(values = nafo_fills) +
    scale_x_continuous(breaks = seq(-56.0, -54.0, 1.0)) +
    scale_y_continuous(breaks = seq(46.5, 47.5, 0.5)) +
    coord_sf(xlim = BOX_C[c("xmin", "xmax")], ylim = BOX_C[c("ymin", "ymax")], expand = FALSE) +
    labs(x = NULL, y = NULL, title = T$title_c) +
    theme_nature_box(base_size = 7.6, lang = LANG, device = device, legend_markdown = FALSE) +
    theme(
      panel.background = element_rect(fill = "#B5CFE3", colour = NA),
      axis.text        = element_text(family = "Arial", size = 6.6, colour = PAL$ink),
      plot.title       = element_text(family = FAM, size = 7.5, face = "bold", colour = PAL$ink, hjust = 0.5, margin = margin(b = 2)),
      plot.margin      = margin(t = 3, r = 6, b = 3, l = 4, unit = "pt")
    )

  # ============================================================================
  # Master Canvas: Pixel-Identical Right Panels (both h=0.483, w=0.360) + Arrows
  # ============================================================================
  ax0 <- 0.0618; ax1 <- 0.6140
  ay0 <- 0.0652; ay1 <- 0.9335
  map_ax <- function(lon) ax0 + (lon - MAIN_LIM["xmin"]) / (MAIN_LIM["xmax"] - MAIN_LIM["xmin"]) * (ax1 - ax0)
  map_ay <- function(lat) ay0 + (lat - MAIN_LIM["ymin"]) / (MAIN_LIM["ymax"] - MAIN_LIM["ymin"]) * (ay1 - ay0)

  x_b0 <- map_ax(BOX_B["xmax"])
  y_b0 <- map_ay(0.5 * (BOX_B["ymin"] + BOX_B["ymax"]))
  x_c0 <- map_ax(BOX_C["xmax"])
  y_c0 <- map_ay(0.5 * (BOX_C["ymin"] + BOX_C["ymax"]))

  p_canvas <- ggplot() +
    annotate(
      "curve",
      x = x_b0 + 0.002, y = y_b0 + 0.020,
      xend = 0.688, yend = 0.720,
      curvature = -0.14,
      colour = PAL$ink, linewidth = 0.65,
      arrow = arrow(length = unit(2.1, "mm"), type = "closed")
    ) +
    annotate(
      "curve",
      x = x_c0 + 0.002, y = y_c0 - 0.015,
      xend = 0.688, yend = 0.215,
      curvature = 0.12,
      colour = PAL$ink, linewidth = 0.65,
      arrow = arrow(length = unit(2.1, "mm"), type = "closed")
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(
      plot.background  = element_rect(fill = NA, colour = NA),
      panel.background = element_rect(fill = NA, colour = NA)
    )

  p_base <- ggplot() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.background = element_rect(fill = "white", colour = NA))

  p_base +
    inset_element(p_a,      left = 0.005, bottom = 0.005, right = 0.625, top = 0.985, align_to = "full") +
    inset_element(p_loc,    left = 0.068, bottom = 0.676, right = 0.244, top = 0.928, align_to = "full") +
    inset_element(p_b,      left = 0.635, bottom = 0.502, right = 0.995, top = 0.985, align_to = "full") +
    inset_element(p_c,      left = 0.635, bottom = 0.005, right = 0.995, top = 0.488, align_to = "full") +
    inset_element(p_canvas, left = 0.000, bottom = 0.000, right = 1.000, top = 1.000, align_to = "full")
}

save_nature_fig(
  build_fig1_map("ragg"),
  stem = T$stem, width_in = 7.205, height_in = 4.95,
  plot_pdf = build_fig1_map("cairo_pdf")
)
