# ==============================================================================
# Figure 3 (Nature Minimal Low-Saturation Style — R ggplot2 + patchwork)
# Annual GTG-LBSPR Selectivity (SL50, SL95) & SPR (2015-2022)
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
    stem = "Fig3_LBSPR_Annual_ZH",
    x = "年份", ya = "渔具选择全长 (cm)", yb = "产卵潜力比 (SPR)",
    gap_lbl = "无采样",
    la_s50c = "*SL*<sub>50</sub> (常规选择年份)",
    la_s50h = "*SL*<sub>50</sub> (大规格高选择年份)",
    la_s95  = "*SL*<sub>95</sub>",
    ann_a50 = "雌鱼 *L*<sub>m50</sub> = 25.7 cm",
    ann_a95 = "*L*<sub>m95</sub> = 29.1 cm",
    lb_sprc = "SPR (95% 整群自助 CI)",
    lb_sprh = "大规格高选择年份",
    ann_b40 = "目标参考点 SPR<sub>40%</sub> = 0.40",
    ann_b20 = "限值参考点 SPR<sub>20%</sub> = 0.20",
    ann_b19 = "<b>2019 低谷<br>SPR = 0.625</b>"
  ),
  EN = list(
    stem = "Fig3_LBSPR_Annual_EN",
    x = "Year", ya = "Gear selectivity length (cm)", yb = "Spawning potential ratio (SPR)",
    gap_lbl = "No data",
    la_s50c = "*SL*<sub>50</sub> (regular years)",
    la_s50h = "*SL*<sub>50</sub> (large-fish years)",
    la_s95  = "*SL*<sub>95</sub>",
    ann_a50 = "Female *L*<sub>m50</sub> = 25.7 cm",
    ann_a95 = "*L*<sub>m95</sub> = 29.1 cm",
    lb_sprc = "SPR (95% cluster CI)",
    lb_sprh = "Large-fish years",
    ann_b40 = "Target SPR<sub>40%</sub> = 0.40",
    ann_b20 = "Limit SPR<sub>20%</sub> = 0.20",
    ann_b19 = "<b>2019 trough<br>SPR = 0.625</b>"
  )
)
T <- TXT[[LANG]]

df3 <- read.csv(file.path(DATA_DIR, "fig3_lbspr_annual.csv"))
df3$is_clean <- tolower(as.character(df3$is_clean)) == "true"
d17 <- df3[df3$year >= 2017, ]

build_fig3 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  # ---- Panel a ----
  df3_a_pts <- rbind(
    data.frame(
      year = df3$year, val = df3$SL50_cm,
      grp = ifelse(df3$is_clean, "s50c", "s50h")
    ),
    data.frame(year = df3$year, val = df3$SL95_cm, grp = "s95")
  )
  df3_a_pts$grp <- factor(df3_a_pts$grp, levels = c("s50c", "s50h", "s95"))

  p_a <- ggplot() +
    annotate("rect", xmin = 2015.58, xmax = 2016.42, ymin = -Inf, ymax = Inf, fill = "#EEF2F5", alpha = 0.90) +
    annotate("text", x = 2016.0, y = 43.8, label = T$gap_lbl, family = FAM, size = 2.05, colour = PAL$muted, angle = 90, hjust = 1, vjust = 0.5) +
    geom_hline(yintercept = 25.67, linetype = "dashed", colour = PAL$red, linewidth = 0.56) +
    annotate("richtext", x = 2014.7, y = 25.25, label = T$ann_a50, family = FAM, size = 2.38, colour = PAL$red, hjust = 0, vjust = 1, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_hline(yintercept = 29.13, linetype = "dotted", colour = PAL$gold, linewidth = 0.60) +
    annotate("richtext", x = 2014.7, y = 29.40, label = T$ann_a95, family = FAM, size = 2.38, colour = "#A86614", hjust = 0, vjust = 0, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_line(data = d17, aes(x = year, y = SL50_cm), colour = PAL$blue, linewidth = 0.85) +
    geom_line(data = d17, aes(x = year, y = SL95_cm), colour = PAL$dark, linetype = "42", linewidth = 0.72) +
    geom_errorbar(data = df3, aes(x = year, ymin = pmin(SL50_ci_lo, SL50_cm), ymax = pmax(SL50_ci_hi, SL50_cm)), colour = PAL$blue, width = 0.22, linewidth = 0.50) +
    geom_errorbar(data = df3, aes(x = year, ymin = SL95_lo, ymax = SL95_hi), colour = PAL$dark, width = 0.18, linewidth = 0.44) +
    # Hollow/solid points
    geom_point(
      data = df3_a_pts[df3_a_pts$grp == "s50c", ],
      aes(x = year, y = val, shape = grp, fill = grp, colour = grp),
      size = 2.55, stroke = 0.50
    ) +
    geom_point(
      data = df3_a_pts[df3_a_pts$grp == "s50h", ],
      aes(x = year, y = val, shape = grp, fill = grp, colour = grp),
      size = 2.55, stroke = 0.75
    ) +
    geom_point(
      data = df3[df3$is_clean, ],
      aes(x = year, y = SL95_cm),
      shape = 24, fill = PAL$dark, colour = "white", size = 2.35, stroke = 0.42
    ) +
    geom_point(
      data = df3[!df3$is_clean, ],
      aes(x = year, y = SL95_cm),
      shape = 24, fill = "white", colour = PAL$dark, size = 2.30, stroke = 0.70
    ) +
    # Invisible dummy for s95 legend alignment
    geom_point(
      data = df3_a_pts[df3_a_pts$grp == "s95", ][1, ],
      aes(x = year, y = val, shape = grp, fill = grp, colour = grp),
      alpha = 0
    ) +
    scale_shape_manual(values = c(s50c = 21, s50h = 21, s95 = 24), labels = c(s50c = T$la_s50c, s50h = T$la_s50h, s95 = T$la_s95)) +
    scale_fill_manual(values = c(s50c = PAL$blue, s50h = "white", s95 = PAL$dark), labels = c(s50c = T$la_s50c, s50h = T$la_s50h, s95 = T$la_s95)) +
    scale_colour_manual(values = c(s50c = PAL$blue, s50h = PAL$blue, s95 = PAL$dark), labels = c(s50c = T$la_s50c, s50h = T$la_s50h, s95 = T$la_s95)) +
    guides(
      shape  = guide_legend(ncol = 2, override.aes = list(alpha = 1, size = 2.3, stroke = c(0.4, 0.75, 0.4))),
      fill   = guide_legend(ncol = 2),
      colour = guide_legend(ncol = 2)
    ) +
    scale_x_continuous(breaks = c(2015, 2017, 2018, 2019, 2020, 2021, 2022), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(20, 40, 5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(2014.55, 2022.45), ylim = c(20.0, 44.5)) +
    labs(x = T$x, y = T$ya) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(legend.position = "top", legend.margin = margin(b = 2), legend.key.width = unit(10, "pt"))

  # ---- Panel b ----
  df3_b_pts <- data.frame(
    year = df3$year,
    spr  = df3$SPR,
    grp  = factor(ifelse(df3$is_clean, "sprc", "sprh"), levels = c("sprc", "sprh"))
  )

  p_b <- ggplot() +
    annotate("rect", xmin = 2015.58, xmax = 2016.42, ymin = -Inf, ymax = Inf, fill = "#EEF2F5", alpha = 0.90) +
    geom_hline(yintercept = 0.40, linetype = "dashed", colour = PAL$green, linewidth = 0.62) +
    annotate("richtext", x = 2014.7, y = 0.415, label = T$ann_b40, family = FAM, size = 2.38, colour = PAL$green, hjust = 0, vjust = 0, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_hline(yintercept = 0.20, linetype = "dotted", colour = PAL$red, linewidth = 0.62) +
    annotate("richtext", x = 2014.7, y = 0.215, label = T$ann_b20, family = FAM, size = 2.38, colour = PAL$red, hjust = 0, vjust = 0, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_line(data = d17, aes(x = year, y = SPR), colour = PAL$green, linewidth = 0.90) +
    geom_errorbar(data = df3, aes(x = year, ymin = pmin(SPR_ci_lo, SPR), ymax = pmax(SPR_ci_hi, SPR)), colour = PAL$green, width = 0.22, linewidth = 0.54) +
    geom_point(
      data = df3_b_pts[df3_b_pts$grp == "sprc", ],
      aes(x = year, y = spr, fill = grp, colour = grp),
      shape = 22, size = 2.65, stroke = 0.55
    ) +
    geom_point(
      data = df3_b_pts[df3_b_pts$grp == "sprh", ],
      aes(x = year, y = spr, fill = grp, colour = grp),
      shape = 22, size = 2.65, stroke = 0.80
    ) +
    annotate(
      "curve", x = 2020.4, y = 0.555, xend = 2019.16, yend = 0.620,
      curvature = -0.15, colour = PAL$ink, linewidth = 0.48,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 2021.1, y = 0.535, label = T$ann_b19,
      family = FAM, size = 2.45, colour = PAL$ink, hjust = 0.5, vjust = 0.5,
      fill = alpha("white", 0.88), label.color = NA, label.padding = unit(c(1, 2, 1, 2), "pt")
    ) +
    scale_fill_manual(values = c(sprc = PAL$green, sprh = "white"), labels = c(sprc = T$lb_sprc, sprh = T$lb_sprh)) +
    scale_colour_manual(values = c(sprc = PAL$green, sprh = PAL$green), labels = c(sprc = T$lb_sprc, sprh = T$lb_sprh)) +
    guides(
      fill   = guide_legend(ncol = 2, override.aes = list(shape = 22, size = 2.4, stroke = c(0.5, 0.8))),
      colour = guide_legend(ncol = 2)
    ) +
    scale_x_continuous(breaks = c(2015, 2017, 2018, 2019, 2020, 2021, 2022), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.2, 1.0, 0.2), expand = c(0, 0)) +
    coord_cartesian(xlim = c(2014.55, 2022.45), ylim = c(0.08, 1.08)) +
    labs(x = T$x, y = T$yb) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(legend.position = "top", legend.margin = margin(b = 2), legend.key.width = unit(10, "pt"))

  (p_a | p_b) +
    plot_layout(widths = c(1, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(family = "Arial", face = "bold", size = 10.5, colour = PAL$ink))
}

save_nature_fig(
  build_fig3("ragg"),
  stem = T$stem, width_in = 7.205, height_in = 3.40,
  plot_pdf = build_fig3("cairo_pdf")
)
