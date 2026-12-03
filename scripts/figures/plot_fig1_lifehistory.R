# ==============================================================================
# Figure 1 (Nature Minimal Low-Saturation Style — R ggplot2 + patchwork)
# Contemporary Life History (2015-2022) & Multi-Gear Length Structure
# Upgrades (Q3):
#   a: Otolith age-length (Autumn vs Spring + All VBGF)
#   b: Translucent scatter (alpha=0.08) + crisp high-contrast power curves
#   c: Pure Stage 3-8 maturity ogive + 95% cluster-bootstrap ribbon + Lm50 & Lm95
#   d: Smooth KDE densities for 3 commercial gears + warm juvenile tail callout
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
    stem = "Fig1_LifeHistory_Selectivity_ZH",
    xa = "精确耳石龄组 (龄)", ya = "全长 *L* (cm)",
    la_fall = "秋产 VBGF (*L*<sub>&infin;</sub> = 34.9, *K* = 0.29)",
    la_spr  = "春产 VBGF (*L*<sub>&infin;</sub> = 33.7, *K* = 0.29)",
    la_all  = "全样本 VBGF (*L*<sub>&infin;</sub> = 36.5 cm)",
    xb = "全长 *L* (cm)", yb = "全鱼湿重 *W* (g)",
    lb_seine = "随机围网: *W* = 0.0120*L*<sup>2.848</sup> (*R*<sup>2</sup> = 0.927)",
    lb_gill  = "定置刺网: *W* = 0.0213*L*<sup>2.683</sup> (*R*<sup>2</sup> = 0.863)",
    ann_b = "<span style='color:#B84A39'><b>刺网截断<br>20.7 cm</b></span>",
    xc = "全长 *L* (cm)", yc = "雌鱼性成熟概率 *m*(*L*)",
    lc_fit = "逻辑斯蒂拟合 (95% 整群自助 CI)",
    lc_emp = "3–8 期分体长实测成熟比例",
    ann_c50 = "<span style='color:#2E7D6B'><b>*L*<sub>m50</sub> = 25.7 cm</b></span>",
    ann_c95 = "<span style='color:#1F4E79'><b>*L*<sub>m95</sub> = 29.1 cm</b></span>",
    xd = "全长 *L* (cm)", yd = "核密度估计 (相对频数)",
    ld_seine = "随机围网 (均长 30.9 cm)",
    ld_tuck  = "拖围网 (均长 30.6 cm)",
    ld_gill  = "定置刺网 (均长 30.9 cm)",
    ann_d_lm = "*L*<sub>m50</sub> = 25.7",
    ann_d = paste0(
      "<span style='color:#8E5B13'><b>围网/拖围网幼鱼尾</b></span><br>",
      "<span style='color:#111111'>未成熟雌鱼 <b>10.5%–14.2%</b></span><br>",
      "<span style='color:#5B656E'>(定置刺网仅 4.0%)</span>"
    )
  ),
  EN = list(
    stem = "Fig1_LifeHistory_Selectivity_EN",
    xa = "Otolith age (yr)", ya = "Total length *L* (cm)",
    la_fall = "Autumn VBGF (*L*<sub>&infin;</sub> = 34.9, *K* = 0.29)",
    la_spr  = "Spring VBGF (*L*<sub>&infin;</sub> = 33.7, *K* = 0.29)",
    la_all  = "All-sample VBGF (*L*<sub>&infin;</sub> = 36.5 cm)",
    xb = "Total length *L* (cm)", yb = "Whole wet weight *W* (g)",
    lb_seine = "Purse seine: *W* = 0.0120*L*<sup>2.848</sup> (*R*<sup>2</sup> = 0.927)",
    lb_gill  = "Fixed gillnet: *W* = 0.0213*L*<sup>2.683</sup> (*R*<sup>2</sup> = 0.863)",
    ann_b = "<span style='color:#B84A39'><b>Gillnet cutoff<br>20.7 cm</b></span>",
    xc = "Total length *L* (cm)", yc = "Female maturity probability *m*(*L*)",
    lc_fit = "Logistic fit (95% cluster CI)",
    lc_emp = "Empirical Stage 3–8 maturity",
    ann_c50 = "<span style='color:#2E7D6B'><b>*L*<sub>m50</sub> = 25.7 cm</b></span>",
    ann_c95 = "<span style='color:#1F4E79'><b>*L*<sub>m95</sub> = 29.1 cm</b></span>",
    xd = "Total length *L* (cm)", yd = "Kernel density",
    ld_seine = "Purse seine (mean 30.9 cm)",
    ld_tuck  = "Tuck seine (mean 30.6 cm)",
    ld_gill  = "Fixed gillnet (mean 30.9 cm)",
    ann_d_lm = "*L*<sub>m50</sub> = 25.7",
    ann_d = paste0(
      "<span style='color:#8E5B13'><b>Seine juvenile tail</b></span><br>",
      "<span style='color:#111111'>Immature females <b>10.5%–14.2%</b></span><br>",
      "<span style='color:#5B656E'>(Gillnet only 4.0%)</span>"
    )
  )
)
T <- TXT[[LANG]]

df_1a_pts <- read.csv(file.path(DATA_DIR, "fig1a_age_length.csv"))
df_1a_cur <- read.csv(file.path(DATA_DIR, "fig1a_vbgf_curves.csv"))
df_1b_pts <- read.csv(file.path(DATA_DIR, "fig1b_scatter.csv"))
df_1b_cur <- read.csv(file.path(DATA_DIR, "fig1b_curves.csv"))
df_1b_met <- read.csv(file.path(DATA_DIR, "fig1b_meta.csv"))
df_1c_emp <- read.csv(file.path(DATA_DIR, "fig1c_emp_maturity.csv"))
df_1c_og  <- read.csv(file.path(DATA_DIR, "fig1c_ogive_ribbon.csv"))
df_1d_raw <- read.csv(file.path(DATA_DIR, "fig1d_gear_raw_lengths.csv"))

# Subsample scatter gently only if >4000? Keep ALL 5,572 points with crisp alpha=0.07!
build_fig1 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  # ---- Panel a ----
  df_1a_cur$series <- factor(df_1a_cur$series, levels = c("Fall", "Spring", "All"))
  df_1a_pts$x_pos  <- ifelse(df_1a_pts$component == "Fall", df_1a_pts$Age - 0.14, df_1a_pts$Age + 0.14)
  df_1a_multi      <- df_1a_pts[df_1a_pts$count >= 2, ]
  df_1a_single     <- df_1a_pts[df_1a_pts$count == 1, ]

  p_a <- ggplot() +
    geom_line(
      data = df_1a_cur,
      aes(x = age, y = length_cm, colour = series, linetype = series),
      linewidth = 0.85
    ) +
    geom_errorbar(
      data = df_1a_multi[df_1a_multi$component == "Fall", ],
      aes(x = x_pos, ymin = mean - sd, ymax = mean + sd),
      colour = alpha(PAL$green, 0.72), width = 0.18, linewidth = 0.44
    ) +
    geom_errorbar(
      data = df_1a_multi[df_1a_multi$component == "Spring", ],
      aes(x = x_pos, ymin = mean - sd, ymax = mean + sd),
      colour = alpha(PAL$gold, 0.78), width = 0.18, linewidth = 0.44
    ) +
    geom_point(
      data = df_1a_multi[df_1a_multi$component == "Fall", ],
      aes(x = x_pos, y = mean),
      shape = 21, fill = PAL$green, colour = "white", size = 2.25, stroke = 0.40
    ) +
    geom_point(
      data = df_1a_multi[df_1a_multi$component == "Spring", ],
      aes(x = x_pos, y = mean),
      shape = 24, fill = PAL$gold, colour = "white", size = 2.25, stroke = 0.40
    ) +
    geom_point(
      data = df_1a_single,
      aes(x = x_pos, y = mean),
      shape = 24, fill = "white", colour = PAL$gold, size = 2.15, stroke = 0.65
    ) +
    scale_colour_manual(
      values = c(Fall = PAL$green, Spring = PAL$gold, All = PAL$blue),
      labels = c(Fall = T$la_fall, Spring = T$la_spr, All = T$la_all)
    ) +
    scale_linetype_manual(
      values = c(Fall = "solid", Spring = "42", All = "dotted"),
      labels = c(Fall = T$la_fall, Spring = T$la_spr, All = T$la_all)
    ) +
    guides(
      colour = guide_legend(override.aes = list(
        shape    = c(21, 24, NA),
        fill     = c(PAL$green, PAL$gold, NA),
        linetype = c("solid", "42", "dotted"),
        size     = 2.1
      )),
      linetype = "none"
    ) +
    scale_x_continuous(breaks = 1:10, expand = c(0.02, 0)) +
    scale_y_continuous(breaks = seq(15, 35, 5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0.55, 10.45), ylim = c(14.5, 38.2)) +
    labs(x = T$xa, y = T$ya) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.98, 0.04),
      legend.justification = c(1, 0),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.key.height    = unit(9.2, "pt")
    )

  # ---- Panel b (Q3 Upgrade: ultra-clean translucent scatter + crisp curves) ----
  df_1b_cur$gear <- factor(df_1b_cur$gear, levels = c("PurseSeine", "FixedGillnet"))
  gill_min <- df_1b_met$gill_min[1]

  p_b <- ggplot() +
    geom_point(
      data = df_1b_pts[df_1b_pts$gear == "PurseSeine", ],
      aes(x = length_cm, y = WholeWeightGrams),
      colour = PAL$blue, alpha = 0.08, size = 0.85, shape = 16
    ) +
    geom_point(
      data = df_1b_pts[df_1b_pts$gear == "FixedGillnet", ],
      aes(x = length_cm, y = WholeWeightGrams),
      colour = PAL$dark, alpha = 0.09, size = 0.90, shape = 2
    ) +
    geom_vline(xintercept = gill_min, linetype = "dotted", colour = PAL$red, linewidth = 0.62) +
    geom_line(
      data = df_1b_cur,
      aes(x = length_cm, y = weight_g, colour = gear, linetype = gear),
      linewidth = 0.95
    ) +
    annotate(
      "curve", x = 18.6, y = 265, xend = gill_min - 0.15, yend = 215,
      curvature = -0.18, colour = PAL$red, linewidth = 0.48,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 16.0, y = 290, label = T$ann_b,
      family = FAM, size = 2.42, hjust = 0, vjust = 0.5,
      fill = alpha("white", 0.88), label.color = NA, label.padding = unit(c(1, 2, 1, 2), "pt")
    ) +
    scale_colour_manual(
      values = c(PurseSeine = PAL$blue, FixedGillnet = PAL$ink),
      labels = c(PurseSeine = T$lb_seine, FixedGillnet = T$lb_gill)
    ) +
    scale_linetype_manual(
      values = c(PurseSeine = "solid", FixedGillnet = "42"),
      labels = c(PurseSeine = T$lb_seine, FixedGillnet = T$lb_gill)
    ) +
    scale_x_continuous(breaks = seq(20, 35, 5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 500, 100), expand = c(0, 0)) +
    coord_cartesian(xlim = c(15.5, 39.8), ylim = c(0, 560)) +
    labs(x = T$xb, y = T$yb) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.03, 0.98),
      legend.justification = c(0, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.key.height    = unit(9.5, "pt")
    )

  # ---- Panel c (Q3 Upgrade: Pure Stage 3-8 ogive + 95% cluster CI + Lm50 & Lm95) ----
  p_c <- ggplot() +
    # Crosshairs for Lm50 = 25.67 (0.50) and Lm95 = 29.13 (0.95)
    annotate("segment", x = 14.8, xend = 25.67, y = 0.50, yend = 0.50, linetype = "dotted", colour = PAL$green, linewidth = 0.45) +
    annotate("segment", x = 25.67, xend = 25.67, y = -0.04, yend = 0.50, linetype = "dotted", colour = PAL$green, linewidth = 0.45) +
    annotate("segment", x = 14.8, xend = 29.13, y = 0.95, yend = 0.95, linetype = "dotted", colour = PAL$blue, linewidth = 0.45) +
    annotate("segment", x = 29.13, xend = 29.13, y = -0.04, yend = 0.95, linetype = "dotted", colour = PAL$blue, linewidth = 0.45) +
    # 95% cluster-bootstrap ribbon + smooth logistic curve
    geom_ribbon(
      data = df_1c_og,
      aes(x = L_cm, ymin = ci_lo, ymax = ci_hi),
      fill = PAL$fill_green, alpha = 0.85
    ) +
    geom_line(
      data = df_1c_og,
      aes(x = L_cm, y = fit, colour = "fit"),
      linewidth = 0.95
    ) +
    geom_point(
      data = df_1c_emp,
      aes(x = mid_cm, y = prop_38, shape = "emp"),
      fill = PAL$green, colour = "white", size = 2.35, stroke = 0.45
    ) +
    # Highlight reference points Lm50 & Lm95
    annotate("point", x = 25.67, y = 0.50, shape = 23, fill = PAL$green, colour = "white", size = 2.8, stroke = 0.5) +
    annotate("point", x = 29.13, y = 0.95, shape = 23, fill = PAL$blue,  colour = "white", size = 2.8, stroke = 0.5) +
    annotate(
      "curve", x = 29.4, y = 0.44, xend = 26.05, yend = 0.50,
      curvature = -0.14, colour = PAL$green, linewidth = 0.45,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 29.6, y = 0.44, label = T$ann_c50,
      family = FAM, size = 2.50, hjust = 0, vjust = 0.5,
      fill = alpha("white", 0.90), label.color = NA, label.padding = unit(c(1, 2, 1, 2), "pt")
    ) +
    annotate(
      "curve", x = 31.6, y = 0.72, xend = 29.30, yend = 0.925,
      curvature = 0.16, colour = PAL$blue, linewidth = 0.45,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 31.8, y = 0.70, label = T$ann_c95,
      family = FAM, size = 2.50, hjust = 0, vjust = 0.5,
      fill = alpha("white", 0.90), label.color = NA, label.padding = unit(c(1, 2, 1, 2), "pt")
    ) +
    scale_colour_manual(name = "a", values = c(fit = PAL$green), labels = c(fit = T$lc_fit)) +
    scale_shape_manual(name = "b", values = c(emp = 21), labels = c(emp = T$lc_emp)) +
    guides(
      colour = guide_legend(order = 1),
      shape  = guide_legend(order = 2, override.aes = list(fill = PAL$green, colour = PAL$green, size = 2.2))
    ) +
    scale_x_continuous(breaks = seq(15, 35, 5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
    coord_cartesian(xlim = c(14.8, 39.2), ylim = c(-0.04, 1.07)) +
    labs(x = T$xc, y = T$yc) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.03, 0.98),
      legend.justification = c(0, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.spacing.y     = unit(0.5, "pt"),
      legend.key.height    = unit(9.0, "pt")
    )

  # ---- Panel d (Q3 Upgrade: Smooth KDE distributions for 2015-2022 3 gears) ----
  df_1d_raw$gear <- factor(df_1d_raw$gear, levels = c("PurseSeine", "TuckSeine", "FixedGillnet"))

  p_d <- ggplot() +
    annotate(
      "rect", xmin = 15.5, xmax = 25.67, ymin = 0, ymax = 0.235,
      fill = PAL$fill_cream, alpha = 0.72
    ) +
    geom_density(
      data = df_1d_raw[df_1d_raw$gear == "PurseSeine", ],
      aes(x = length_cm), adjust = 1.10, fill = PAL$blue, colour = NA, alpha = 0.12
    ) +
    geom_density(
      data = df_1d_raw[df_1d_raw$gear == "TuckSeine", ],
      aes(x = length_cm), adjust = 1.10, fill = PAL$gold, colour = NA, alpha = 0.14
    ) +
    geom_density(
      data = df_1d_raw,
      aes(x = length_cm, colour = gear, linetype = gear),
      adjust = 1.10, linewidth = 0.88, fill = NA, key_glyph = draw_key_path
    ) +
    geom_vline(xintercept = 25.67, linetype = "dotted", colour = PAL$green, linewidth = 0.65) +
    annotate(
      "richtext", x = 26.15, y = 0.176, label = T$ann_d_lm,
      family = FAM, size = 2.40, colour = PAL$green, fontface = "bold",
      hjust = 0, vjust = 0.5, fill = alpha("white", 0.85), label.color = NA, label.padding = unit(c(0.5, 1.5, 0.5, 1.5), "pt")
    ) +
    # Silky curved ochre pointer to juvenile tail (~23.5 cm)
    annotate(
      "curve", x = 21.6, y = 0.104, xend = 23.55, yend = 0.044,
      curvature = -0.18, colour = PAL$gold, linewidth = 0.50,
      arrow = arrow(length = unit(1.6, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 15.9, y = 0.124, label = T$ann_d,
      family = FAM, size = 2.36, hjust = 0, vjust = 0.5,
      fill = alpha("white", 0.88), label.color = NA, label.padding = unit(c(1.5, 2, 1.5, 2), "pt")
    ) +
    scale_colour_manual(
      values = c(PurseSeine = PAL$blue, TuckSeine = PAL$gold, FixedGillnet = PAL$ink),
      labels = c(PurseSeine = T$ld_seine, TuckSeine = T$ld_tuck, FixedGillnet = T$ld_gill)
    ) +
    scale_linetype_manual(
      values = c(PurseSeine = "solid", TuckSeine = "4111", FixedGillnet = "42"),
      labels = c(PurseSeine = T$ld_seine, TuckSeine = T$ld_tuck, FixedGillnet = T$ld_gill)
    ) +
    scale_x_continuous(breaks = seq(20, 35, 5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 0.20, 0.05), expand = c(0, 0)) +
    coord_cartesian(xlim = c(15.5, 39.5), ylim = c(0, 0.235)) +
    labs(x = T$xd, y = T$yd) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.03, 0.98),
      legend.justification = c(0, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.key.height    = unit(8.8, "pt")
    )

  (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1, 1), heights = c(1, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(family = "Arial", face = "bold", size = 10.5, colour = PAL$ink))
}

save_nature_fig(
  build_fig1("ragg"),
  stem = T$stem, width_in = 7.205, height_in = 5.85,
  plot_pdf = build_fig1("cairo_pdf")
)
