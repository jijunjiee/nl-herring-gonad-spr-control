# ==============================================================================
# Figure 4 (Nature Minimal Low-Saturation Style — R ggplot2 + patchwork)
# Integrated Multi-Model Kobe Risk Plot & 2019 Gonad-Based HCR Transitions
# Upgrades (Q3):
#   - Soft low-saturation Morandi Kobe quadrant backgrounds (40% calmer)
#   - Subtle directional arrows along the 2015 -> 2022 LBB trajectory
#   - Crisp thin full frame (theme_nature_box) & zero-overlap curved annotations
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
LANG <- if (length(args) >= 1 && toupper(args[1]) %in% c("ZH", "EN")) toupper(args[1]) else "ZH"

.fig_script_dir <- local({
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a) > 0) dirname(normalizePath(sub("^--file=", "", a[1]), winslash = "/")) else "scripts/figures"
})
source(file.path(.fig_script_dir, "theme_nature_herring.R"))
# DATA_DIR resolved dynamically by theme_nature_herring.R

TXT <- list(
  ZH = list(
    stem = "Fig4_Kobe_Risk_ZH",
    xa = "相对状态 (*B/B*<sub>MSY</sub> 或 SPR/SPR<sub>40%</sub>)",
    xb = "相对性腺繁殖状态 (SPR<sub>gonad</sub>/SPR<sub>40%</sub>)",
    y  = "相对捕捞死亡率 (*F/M*)",
    qa_tl = "过捕且资源衰退", qa_tr = "过度捕捞风险",
    qa_bl = "资源恢复/偏低",   qa_br = "健康可持续区",
    qb_tl = "高风险过捕区",     qb_tr = "捕捞压力偏高区",
    qb_bl = "繁殖不足区",       qb_br = "繁殖与强度双安全区",
    la_lbb  = "LBB (*B/B*<sub>MSY</sub>)",
    la_gtgc = "GTG-LBSPR (常规年)",
    la_gtgh = "GTG-LBSPR (大规格年)",
    lb_sq   = "2019 现状",
    lb_f20  = "单减 20% *F*",
    lb_dual = "协同双控 (26/27 cm)",
    lb_lopt = "放宽至 *L*<sub>c,opt</sub>",
    ann_sq   = "<b>2019 现状</b><br>(28.8 cm)",
    ann_lopt = "<span style='color:#B84A39'><b>放宽至 *L*<sub>c,opt</sub></b><br>(22 cm，未达标)</span>",
    ann_f20  = "<span style='color:#1F4E79'>单减 20% *F*<br>(产量 &minus;10.1%)</span>",
    ann_d26  = "<span style='color:#2E7D6B'><b>协同双控</b><br>(&minus;20% *F*，26 cm)</span>",
    ann_d27  = "<span style='color:#A86614'><b>稳妥双控</b><br>(&minus;20% *F*，27 cm)</span>"
  ),
  EN = list(
    stem = "Fig4_Kobe_Risk_EN",
    xa = "Relative status (*B/B*<sub>MSY</sub> or SPR/SPR<sub>40%</sub>)",
    xb = "Relative gonad status (SPR<sub>gonad</sub>/SPR<sub>40%</sub>)",
    y  = "Relative fishing mortality (*F/M*)",
    qa_tl = "Overfished & overfishing", qa_tr = "Overfishing risk",
    qa_bl = "Recovering / low",         qa_br = "Healthy & sustainable",
    qb_tl = "High-risk overfishing",    qb_tr = "Elevated pressure",
    qb_bl = "Recruitment-impaired",     qb_br = "Safe operating zone",
    la_lbb  = "LBB (*B/B*<sub>MSY</sub>)",
    la_gtgc = "GTG-LBSPR (regular)",
    la_gtgh = "GTG-LBSPR (large-fish)",
    lb_sq   = "2019 status quo",
    lb_f20  = "&minus;20% *F* only",
    lb_dual = "Dual control (26/27 cm)",
    lb_lopt = "Relax to *L*<sub>c,opt</sub>",
    ann_sq   = "<b>2019 status quo</b><br>(28.8 cm)",
    ann_lopt = "<span style='color:#B84A39'><b>Relax to *L*<sub>c,opt</sub></b><br>(22 cm, fails)</span>",
    ann_f20  = "<span style='color:#1F4E79'>&minus;20% *F* only<br>(YPR &minus;10.1%)</span>",
    ann_d26  = "<span style='color:#2E7D6B'><b>Dual control</b><br>(&minus;20% *F*, 26 cm)</span>",
    ann_d27  = "<span style='color:#A86614'><b>Precautionary</b><br>(&minus;20% *F*, 27 cm)</span>"
  )
)
T <- TXT[[LANG]]

df_lbb <- read.csv(file.path(DATA_DIR, "fig4a_kobe_lbb.csv"))
df_gtg <- read.csv(file.path(DATA_DIR, "fig4a_kobe_gtg.csv"))
df_gtg$is_clean <- tolower(as.character(df_gtg$is_clean)) == "true"
df_hcr <- read.csv(file.path(DATA_DIR, "fig4b_kobe_hcr.csv"))
rownames(df_hcr) <- df_hcr$key

build_fig4 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  # Build directional path segments for LBB 2015 -> 2022
  n_l <- nrow(df_lbb)
  seg_lbb <- data.frame(
    x    = df_lbb$BBmsy_med[-n_l],
    y    = df_lbb$FM_LBB[-n_l],
    xend = df_lbb$BBmsy_med[-1],
    yend = df_lbb$FM_LBB[-1]
  )
  # Slight midpoint arrows for clear chronological flow without crowding endpoints
  seg_lbb$xm <- 0.5 * (seg_lbb$x + seg_lbb$xend)
  seg_lbb$ym <- 0.5 * (seg_lbb$y + seg_lbb$yend)

  r19_l <- df_lbb[df_lbb$year == 2019, ]
  r19_g <- df_gtg[df_gtg$year == 2019, ]

  # Legend dummy dataframe for Panel a
  leg_a_df <- data.frame(
    x   = c(df_lbb$BBmsy_med[1], df_gtg$SPR_rel[2], df_gtg$SPR_rel[1]),
    y   = c(df_lbb$FM_LBB[1],    df_gtg$FM_LBSPR[2], df_gtg$FM_LBSPR[1]),
    grp = factor(c("lbb", "gtgc", "gtgh"), levels = c("lbb", "gtgc", "gtgh"))
  )

  # ---- Panel a: 2015-2022 Kobe Trajectories ----
  p_a <- ggplot() +
    # Soft Morandi Kobe quadrants
    annotate("rect", xmin = 0, xmax = 1,    ymin = 1, ymax = 2.25, fill = PAL$kobe_red) +
    annotate("rect", xmin = 1, xmax = 2.68, ymin = 1, ymax = 2.25, fill = PAL$kobe_yellow) +
    annotate("rect", xmin = 0, xmax = 1,    ymin = 0, ymax = 1,    fill = PAL$kobe_yellow) +
    annotate("rect", xmin = 1, xmax = 2.68, ymin = 0, ymax = 1,    fill = PAL$kobe_green) +
    geom_vline(xintercept = 1.0, linetype = "dashed", colour = PAL$dark, linewidth = 0.55) +
    geom_hline(yintercept = 1.0, linetype = "dashed", colour = PAL$dark, linewidth = 0.55) +
    # Quadrant labels (low-saturation matching ink)
    annotate("text", x = 0.06, y = 2.17, label = T$qa_tl, family = FAM, size = 2.38, colour = "#8F3629", fontface = "bold", hjust = 0, vjust = 1) +
    annotate("text", x = 2.60, y = 2.17, label = T$qa_tr, family = FAM, size = 2.38, colour = "#8E5B13", fontface = "bold", hjust = 1, vjust = 1) +
    annotate("text", x = 0.06, y = 0.07, label = T$qa_bl, family = FAM, size = 2.38, colour = "#8E5B13", fontface = "bold", hjust = 0, vjust = 0) +
    annotate("text", x = 1.06, y = 0.07, label = T$qa_br, family = FAM, size = 2.38, colour = "#226354", fontface = "bold", hjust = 0, vjust = 0) +
    # 2019 95% uncertainty crosshairs
    annotate("segment", x = r19_l$BBmsy_lo, xend = r19_l$BBmsy_hi, y = r19_l$FM_LBB, yend = r19_l$FM_LBB, linetype = "dotted", colour = PAL$blue, linewidth = 0.55) +
    annotate("segment", x = r19_l$BBmsy_med, xend = r19_l$BBmsy_med, y = r19_l$FM_lo, yend = r19_l$FM_hi, linetype = "dotted", colour = PAL$blue, linewidth = 0.55) +
    annotate("segment", x = r19_g$SPR_rel_lo, xend = r19_g$SPR_rel_hi, y = r19_g$FM_LBSPR, yend = r19_g$FM_LBSPR, linetype = "dotted", colour = PAL$plum, linewidth = 0.55) +
    annotate("segment", x = r19_g$SPR_rel, xend = r19_g$SPR_rel, y = r19_g$FM_ci_lo, yend = r19_g$FM_ci_hi, linetype = "dotted", colour = PAL$plum, linewidth = 0.55) +
    # GTG-LBSPR path & points
    geom_path(data = df_gtg, aes(x = SPR_rel, y = FM_LBSPR), colour = PAL$plum, linetype = "42", linewidth = 0.72) +
    geom_point(data = df_gtg[df_gtg$is_clean, ], aes(x = SPR_rel, y = FM_LBSPR), shape = 22, fill = PAL$plum, colour = "white", size = 2.45, stroke = 0.45) +
    geom_point(data = df_gtg[!df_gtg$is_clean, ], aes(x = SPR_rel, y = FM_LBSPR), shape = 22, fill = "white", colour = PAL$plum, size = 2.35, stroke = 0.78) +
    # LBB path + subtle directional midpoint arrows + points
    geom_path(data = df_lbb, aes(x = BBmsy_med, y = FM_LBB), colour = PAL$blue, linewidth = 0.84) +
    geom_segment(
      data = seg_lbb[c(1, 3, 4), ],
      aes(x = x, y = y, xend = xm, yend = ym),
      colour = PAL$blue, linewidth = 0.65,
      arrow = arrow(length = unit(1.35, "mm"), type = "closed")
    ) +
    geom_point(data = df_lbb, aes(x = BBmsy_med, y = FM_LBB), shape = 24, fill = PAL$blue, colour = "white", size = 2.55, stroke = 0.42) +
    # Invisible legend mapping
    geom_point(data = leg_a_df, aes(x = x, y = y, shape = grp, fill = grp, colour = grp), alpha = 0) +
    # Crisp non-overlapping year tags
    annotate("text", x = 2.42, y = 0.16, label = "2015", family = "Arial", size = 2.40, colour = PAL$blue, hjust = 0) +
    annotate("text", x = 1.47, y = 0.56, label = "2018", family = "Arial", size = 2.40, colour = PAL$blue, hjust = 1) +
    annotate("text", x = 1.26, y = 1.32, label = "2019", family = "Arial", size = 2.45, colour = PAL$blue, fontface = "bold", hjust = 0) +
    annotate("text", x = 2.26, y = 0.08, label = "2022", family = "Arial", size = 2.40, colour = PAL$blue, hjust = 0.5, vjust = 0) +
    annotate("text", x = 2.15, y = 0.40, label = "2017", family = "Arial", size = 2.40, colour = PAL$plum, hjust = 0, vjust = 0) +
    annotate("text", x = 1.52, y = 1.08, label = "2019", family = "Arial", size = 2.45, colour = PAL$plum, fontface = "bold", hjust = 1, vjust = 0) +
    annotate("text", x = 1.84, y = 1.09, label = "2022", family = "Arial", size = 2.40, colour = PAL$plum, hjust = 0, vjust = 0) +
    scale_shape_manual(values = c(lbb = 24, gtgc = 22, gtgh = 22), labels = c(lbb = T$la_lbb, gtgc = T$la_gtgc, gtgh = T$la_gtgh)) +
    scale_fill_manual(values = c(lbb = PAL$blue, gtgc = PAL$plum, gtgh = "white"), labels = c(lbb = T$la_lbb, gtgc = T$la_gtgc, gtgh = T$la_gtgh)) +
    scale_colour_manual(values = c(lbb = PAL$blue, gtgc = PAL$plum, gtgh = PAL$plum), labels = c(lbb = T$la_lbb, gtgc = T$la_gtgc, gtgh = T$la_gtgh)) +
    guides(
      shape  = guide_legend(ncol = 2, override.aes = list(alpha = 1, size = 2.35, stroke = c(0.45, 0.45, 0.78))),
      fill   = guide_legend(ncol = 2),
      colour = guide_legend(ncol = 2)
    ) +
    scale_x_continuous(breaks = seq(0, 2.5, 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 2.25, 0.25), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, 2.68), ylim = c(0, 2.25)) +
    labs(x = T$xa, y = T$y) +
    theme_nature_box(base_size = 8.1, lang = LANG, device = device) +
    theme(legend.position = "top", legend.margin = margin(b = 2), legend.key.width = unit(10, "pt"))

  # ---- Panel b: 2019 Gonad-Based HCR Transition Paths ----
  p0     <- c(df_hcr["sq", "spr_rel"],     0.95)
  p_lopt <- c(df_hcr["lopt", "spr_rel"],   0.95)
  p_f20  <- c(df_hcr["f20", "spr_rel"],    0.76)
  p_d26  <- c(df_hcr["dual26", "spr_rel"], 0.76)
  p_d27  <- c(df_hcr["dual27", "spr_rel"], 0.76)

  leg_b_df <- data.frame(
    x   = c(p0[1], p_f20[1], p_d26[1], p_lopt[1]),
    y   = c(p0[2], p_f20[2], p_d26[2], p_lopt[2]),
    grp = factor(c("sq", "f20", "dual", "lopt"), levels = c("sq", "f20", "dual", "lopt"))
  )

  # Shorten transition arrows slightly at start/end so arrowheads sit cleanly next to markers
  shrink_seg <- function(a, b, f_start = 0.08, f_end = 0.11) {
    dx <- b[1] - a[1]; dy <- b[2] - a[2]
    data.frame(x = a[1] + f_start * dx, y = a[2] + f_start * dy,
               xend = b[1] - f_end * dx, yend = b[2] - f_end * dy)
  }

  p_b <- ggplot() +
    annotate("rect", xmin = 0, xmax = 1,    ymin = 1, ymax = 1.42, fill = PAL$kobe_red) +
    annotate("rect", xmin = 1, xmax = 1.92, ymin = 1, ymax = 1.42, fill = PAL$kobe_yellow) +
    annotate("rect", xmin = 0, xmax = 1,    ymin = 0, ymax = 1,    fill = PAL$kobe_yellow) +
    annotate("rect", xmin = 1, xmax = 1.92, ymin = 0, ymax = 1,    fill = PAL$kobe_green) +
    geom_vline(xintercept = 1.0, linetype = "dashed", colour = PAL$dark, linewidth = 0.55) +
    geom_hline(yintercept = 1.0, linetype = "dashed", colour = PAL$dark, linewidth = 0.55) +
    annotate("text", x = 0.05, y = 1.37, label = T$qb_tl, family = FAM, size = 2.38, colour = "#8F3629", fontface = "bold", hjust = 0, vjust = 1) +
    annotate("text", x = 1.87, y = 1.37, label = T$qb_tr, family = FAM, size = 2.38, colour = "#8E5B13", fontface = "bold", hjust = 1, vjust = 1) +
    annotate("text", x = 0.05, y = 0.05, label = T$qb_bl, family = FAM, size = 2.38, colour = "#8E5B13", fontface = "bold", hjust = 0, vjust = 0) +
    annotate("text", x = 1.87, y = 0.05, label = T$qb_br, family = FAM, size = 2.38, colour = "#226354", fontface = "bold", hjust = 1, vjust = 0) +
    # Transition arrows
    geom_segment(data = shrink_seg(p0, p_lopt, 0.06, 0.07), aes(x = x, y = y, xend = xend, yend = yend), colour = PAL$red, linewidth = 0.85, arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
    geom_segment(data = shrink_seg(p0, p_f20,  0.14, 0.16), aes(x = x, y = y, xend = xend, yend = yend), colour = PAL$blue, linewidth = 0.85, arrow = arrow(length = unit(1.7, "mm"), type = "closed")) +
    geom_segment(data = shrink_seg(p0, p_d26,  0.14, 0.16), aes(x = x, y = y, xend = xend, yend = yend), colour = PAL$green, linewidth = 0.85, arrow = arrow(length = unit(1.7, "mm"), type = "closed")) +
    geom_segment(data = shrink_seg(p0, p_d27,  0.14, 0.16), aes(x = x, y = y, xend = xend, yend = yend), colour = PAL$gold, linetype = "42", linewidth = 0.82, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    # State points
    annotate("point", x = p0[1],     y = p0[2],     shape = 21, fill = PAL$ink,   colour = "white", size = 3.2, stroke = 0.55) +
    annotate("point", x = p_lopt[1], y = p_lopt[2], shape = 4,  colour = PAL$red, size = 3.1, stroke = 1.25) +
    annotate("point", x = p_f20[1],  y = p_f20[2],  shape = 22, fill = PAL$blue,  colour = "white", size = 3.0, stroke = 0.55) +
    annotate("point", x = p_d26[1],  y = p_d26[2],  shape = 23, fill = PAL$green, colour = "white", size = 3.1, stroke = 0.55) +
    annotate("point", x = p_d27[1],  y = p_d27[2],  shape = 24, fill = PAL$gold,  colour = "white", size = 3.1, stroke = 0.55) +
    geom_point(data = leg_b_df, aes(x = x, y = y, shape = grp, fill = grp, colour = grp), alpha = 0) +
    # Clean zero-overlap labels + silky curved pointers
    annotate("richtext", x = p0[1] + 0.03, y = p0[2] + 0.09, label = T$ann_sq, family = FAM, size = 2.42, hjust = 0.5, vjust = 0, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    annotate("richtext", x = p_lopt[1] - 0.02, y = p_lopt[2] - 0.08, label = T$ann_lopt, family = FAM, size = 2.42, hjust = 0.5, vjust = 1, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    annotate("richtext", x = p_f20[1] + 0.055, y = p_f20[2] + 0.00, label = T$ann_f20, family = FAM, size = 2.38, hjust = 0, vjust = 0.5, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    annotate("curve", x = 1.24, y = 0.39, xend = p_d26[1] + 0.01, yend = p_d26[2] - 0.045, curvature = -0.14, colour = PAL$green, linewidth = 0.48, arrow = arrow(length = unit(1.5, "mm"), type = "closed")) +
    annotate("richtext", x = 1.04, y = 0.28, label = T$ann_d26, family = FAM, size = 2.40, hjust = 0, vjust = 0.5, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    annotate("curve", x = 1.56, y = 0.52, xend = p_d27[1] + 0.025, yend = p_d27[2] - 0.035, curvature = 0.14, colour = PAL$gold, linewidth = 0.48, arrow = arrow(length = unit(1.5, "mm"), type = "closed")) +
    annotate("richtext", x = 1.88, y = 0.44, label = T$ann_d27, family = FAM, size = 2.40, hjust = 1, vjust = 0.5, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    scale_shape_manual(values = c(sq = 21, f20 = 22, dual = 23, lopt = 4), labels = c(sq = T$lb_sq, f20 = T$lb_f20, dual = T$lb_dual, lopt = T$lb_lopt)) +
    scale_fill_manual(values = c(sq = PAL$ink, f20 = PAL$blue, dual = PAL$green, lopt = PAL$red), labels = c(sq = T$lb_sq, f20 = T$lb_f20, dual = T$lb_dual, lopt = T$lb_lopt)) +
    scale_colour_manual(values = c(sq = PAL$ink, f20 = PAL$blue, dual = PAL$green, lopt = PAL$red), labels = c(sq = T$lb_sq, f20 = T$lb_f20, dual = T$lb_dual, lopt = T$lb_lopt)) +
    guides(
      shape  = guide_legend(ncol = 2, override.aes = list(alpha = 1, size = 2.45, stroke = c(0.45, 0.45, 0.45, 1.1))),
      fill   = guide_legend(ncol = 2),
      colour = guide_legend(ncol = 2)
    ) +
    scale_x_continuous(breaks = seq(0, 1.75, 0.25), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1.4, 0.2), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, 1.92), ylim = c(0, 1.42)) +
    labs(x = T$xb, y = T$y) +
    theme_nature_box(base_size = 8.1, lang = LANG, device = device) +
    theme(legend.position = "top", legend.margin = margin(b = 2), legend.key.width = unit(10, "pt"))

  (p_a | p_b) +
    plot_layout(widths = c(1.03, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(family = "Arial", face = "bold", size = 10.5, colour = PAL$ink))
}

save_nature_fig(
  build_fig4("ragg"),
  stem = T$stem, width_in = 7.205, height_in = 3.70,
  plot_pdf = build_fig4("cairo_pdf")
)
