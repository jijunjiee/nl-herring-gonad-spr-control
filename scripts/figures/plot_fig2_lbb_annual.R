# ==============================================================================
# Figure 2 (Nature Minimal Low-Saturation Style — R ggplot2 + patchwork)
# Annual LBB Stock Assessment Trajectories (2015-2022, 2016 unsampled gap)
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
    stem = "Fig2_LBB_Annual_ZH",
    x = "年份",
    ya = "全长 (cm)", yb = "相对捕捞死亡率 (*F/M*)", yc = "相对生物量 (*B/B*<sub>0</sub>)",
    gap_lbl = "无采样",
    la_lc = "*L*<sub>c</sub> (95% CrI)", la_lm = "渔获均长 *L*<sub>mean</sub>", la_lo = "理论 *L*<sub>c,opt</sub>",
    lb_fm = "LBB *F/M* (95% CrI)", lb_ref = "过捕警戒线 *F/M* = 1.0",
    lc_bb = "*B/B*<sub>0</sub> (95% CrI)", lc_msy = "*B*<sub>MSY</sub>/*B*<sub>0</sub> 参考线", lc_lim = "0.5 *B*<sub>MSY</sub>/*B*<sub>0</sub> 限值",
    ann_b = "<span style='color:#B84A39'><b>2019 峰值<br>0.95</b></span>",
    ann_c = "<b>0.45</b>"
  ),
  EN = list(
    stem = "Fig2_LBB_Annual_EN",
    x = "Year",
    ya = "Total length (cm)", yb = "Relative fishing mortality (*F/M*)", yc = "Relative biomass (*B/B*<sub>0</sub>)",
    gap_lbl = "No data",
    la_lc = "*L*<sub>c</sub> (95% CrI)", la_lm = "Mean length *L*<sub>mean</sub>", la_lo = "LBB *L*<sub>c,opt</sub>",
    lb_fm = "LBB *F/M* (95% CrI)", lb_ref = "Limit *F/M* = 1.0",
    lc_bb = "*B/B*<sub>0</sub> (95% CrI)", lc_msy = "*B*<sub>MSY</sub>/*B*<sub>0</sub> proxy", lc_lim = "0.5 *B*<sub>MSY</sub>/*B*<sub>0</sub> limit",
    ann_b = "<span style='color:#B84A39'><b>2019 peak<br>0.95</b></span>",
    ann_c = "<b>0.45</b>"
  )
)
T <- TXT[[LANG]]

df2 <- read.csv(file.path(DATA_DIR, "fig2_lbb_annual.csv"))
d15 <- df2[df2$year == 2015, ]
d17 <- df2[df2$year >= 2017, ]
lopt_ref <- df2$Lopt_ref[1]

build_fig2 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  add_gap_and_x <- function(p, y_top_gap, show_gap_txt = FALSE) {
    p <- p +
      annotate("rect", xmin = 2015.58, xmax = 2016.42, ymin = -Inf, ymax = Inf, fill = "#EEF2F5", alpha = 0.90) +
      scale_x_continuous(breaks = c(2015, 2017, 2019, 2022), expand = c(0, 0)) +
      labs(x = T$x)
    if (show_gap_txt) {
      p <- p + annotate(
        "text", x = 2016.0, y = y_top_gap, label = T$gap_lbl,
        family = FAM, size = 2.05, colour = PAL$muted, angle = 90, hjust = 1, vjust = 0.5
      )
    }
    p
  }

  # ---- Panel a ----
  df2_a <- rbind(
    data.frame(year = d17$year, val = d17$Lc_cm,     grp = "lc"),
    data.frame(year = d17$year, val = d17$mean_L_cm, grp = "lm"),
    data.frame(year = d17$year, val = d17$Lc_opt_cm, grp = "lo")
  )
  df2_a$grp <- factor(df2_a$grp, levels = c("lc", "lm", "lo"))
  df2_a15 <- rbind(
    data.frame(year = d15$year, val = d15$Lc_cm,     grp = "lc"),
    data.frame(year = d15$year, val = d15$mean_L_cm, grp = "lm"),
    data.frame(year = d15$year, val = d15$Lc_opt_cm, grp = "lo")
  )
  df2_a15$grp <- factor(df2_a15$grp, levels = c("lc", "lm", "lo"))

  p_a <- add_gap_and_x(ggplot(), y_top_gap = 38.4, show_gap_txt = TRUE) +
    geom_ribbon(data = d17, aes(x = year, ymin = Lc_lo, ymax = Lc_hi), fill = PAL$fill_blue, alpha = 0.78) +
    geom_errorbar(data = d15, aes(x = year, ymin = Lc_lo, ymax = Lc_hi), colour = PAL$blue, width = 0.25, linewidth = 0.52) +
    geom_hline(yintercept = lopt_ref, linetype = "dotted", colour = PAL$green, linewidth = 0.60) +
    annotate("richtext", x = 2014.8, y = lopt_ref + 0.35, label = sprintf("*L*<sub>opt</sub> = %.1f", lopt_ref),
             family = FAM, size = 2.30, colour = PAL$green, hjust = 0, vjust = 0, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_hline(yintercept = 25.67, linetype = "dashed", colour = PAL$red, linewidth = 0.52) +
    annotate("richtext", x = 2022.25, y = 25.30, label = "*L*<sub>m50</sub> = 25.7",
             family = FAM, size = 2.30, colour = PAL$red, hjust = 1, vjust = 1, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_line(data = df2_a, aes(x = year, y = val, colour = grp, linetype = grp), linewidth = 0.84) +
    geom_point(data = rbind(df2_a15, df2_a), aes(x = year, y = val, fill = grp, shape = grp), colour = "white", size = 2.25, stroke = 0.40) +
    scale_colour_manual(values = c(lc = PAL$blue, lm = PAL$ink, lo = PAL$gold), labels = c(lc = T$la_lc, lm = T$la_lm, lo = T$la_lo)) +
    scale_linetype_manual(values = c(lc = "solid", lm = "42", lo = "4111"), labels = c(lc = T$la_lc, lm = T$la_lm, lo = T$la_lo)) +
    scale_fill_manual(values = c(lc = PAL$blue, lm = PAL$ink, lo = PAL$gold), labels = c(lc = T$la_lc, lm = T$la_lm, lo = T$la_lo)) +
    scale_shape_manual(values = c(lc = 21, lm = 22, lo = 24), labels = c(lc = T$la_lc, lm = T$la_lm, lo = T$la_lo)) +
    guides(
      colour   = guide_legend(ncol = 2, byrow = TRUE),
      linetype = guide_legend(ncol = 2, byrow = TRUE),
      fill     = guide_legend(ncol = 2, byrow = TRUE),
      shape    = guide_legend(ncol = 2, byrow = TRUE)
    ) +
    scale_y_continuous(breaks = seq(17.5, 37.5, 2.5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(2014.55, 2022.45), ylim = c(16.5, 39.2)) +
    labs(y = T$ya) +
    theme_nature_open(base_size = 8.0, lang = LANG, device = device) +
    theme(
      legend.position  = "top",
      legend.key.width = unit(12, "pt"),
      legend.spacing.x = unit(3, "pt"),
      legend.margin    = margin(b = 2)
    )

  # ---- Panel b ----
  p_b <- add_gap_and_x(ggplot(), y_top_gap = 1.90, show_gap_txt = FALSE) +
    geom_ribbon(data = d17, aes(x = year, ymin = FM_lo, ymax = FM_hi), fill = PAL$fill_blue, alpha = 0.78) +
    geom_errorbar(data = d15, aes(x = year, ymin = FM_lo, ymax = FM_hi), colour = PAL$blue, width = 0.25, linewidth = 0.52) +
    geom_hline(aes(yintercept = 1.0, colour = "ref", linetype = "ref"), linewidth = 0.65) +
    geom_line(data = d17, aes(x = year, y = FM_LBB, colour = "fm", linetype = "fm"), linewidth = 0.90) +
    geom_point(data = df2, aes(x = year, y = FM_LBB), shape = 21, fill = PAL$blue, colour = "white", size = 2.35, stroke = 0.42) +
    annotate(
      "curve", x = 2020.4, y = 1.44, xend = 2019.12, yend = 0.99,
      curvature = -0.18, colour = PAL$red, linewidth = 0.48,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 2020.65, y = 1.54, label = T$ann_b,
      family = FAM, size = 2.42, hjust = 0.5, vjust = 0.5,
      fill = alpha("white", 0.85), label.color = NA, label.padding = unit(c(1, 2, 1, 2), "pt")
    ) +
    scale_colour_manual(values = c(fm = PAL$blue, ref = PAL$red), labels = c(fm = T$lb_fm, ref = T$lb_ref)) +
    scale_linetype_manual(values = c(fm = "solid", ref = "42"), labels = c(fm = T$lb_fm, ref = T$lb_ref)) +
    guides(
      colour   = guide_legend(ncol = 1, override.aes = list(
        linetype = c("solid", "42"), shape = c(21, NA), fill = c(PAL$blue, NA), size = 2.1
      )),
      linetype = "none"
    ) +
    scale_y_continuous(breaks = seq(0, 1.75, 0.25), expand = c(0, 0)) +
    coord_cartesian(xlim = c(2014.55, 2022.45), ylim = c(0, 1.96)) +
    labs(y = T$yb) +
    theme_nature_open(base_size = 8.0, lang = LANG, device = device) +
    theme(
      legend.position  = "top",
      legend.key.width = unit(12, "pt"),
      legend.margin    = margin(b = 2)
    )

  # ---- Panel c ----
  df2_c <- rbind(
    data.frame(year = d17$year, val = d17$BB0_med,         grp = "bb"),
    data.frame(year = d17$year, val = d17$bmsy_proxy,      grp = "msy"),
    data.frame(year = d17$year, val = d17$half_bmsy_proxy, grp = "lim")
  )
  df2_c$grp <- factor(df2_c$grp, levels = c("bb", "msy", "lim"))

  p_c <- add_gap_and_x(ggplot(), y_top_gap = 1.02, show_gap_txt = FALSE) +
    geom_ribbon(data = d17, aes(x = year, ymin = BB0_lo, ymax = BB0_hi), fill = PAL$fill_blue, alpha = 0.78) +
    geom_errorbar(data = d15, aes(x = year, ymin = BB0_lo, ymax = BB0_hi), colour = PAL$blue, width = 0.25, linewidth = 0.52) +
    geom_line(data = df2_c, aes(x = year, y = val, colour = grp, linetype = grp), linewidth = 0.82) +
    geom_point(data = df2, aes(x = year, y = BB0_med), shape = 21, fill = PAL$blue, colour = "white", size = 2.35, stroke = 0.42) +
    annotate(
      "segment", x = 2019.0, y = 0.255, xend = 2019.0, yend = 0.415,
      colour = PAL$ink, linewidth = 0.46,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 2019.0, y = 0.23, label = T$ann_c,
      family = "Arial", size = 2.45, colour = PAL$ink, hjust = 0.5, vjust = 1,
      fill = alpha("white", 0.85), label.color = NA, label.padding = unit(c(0.5, 1.5, 0.5, 1.5), "pt")
    ) +
    scale_colour_manual(values = c(bb = PAL$blue, msy = PAL$green, lim = PAL$red), labels = c(bb = T$lc_bb, msy = T$lc_msy, lim = T$lc_lim)) +
    scale_linetype_manual(values = c(bb = "solid", msy = "42", lim = "dotted"), labels = c(bb = T$lc_bb, msy = T$lc_msy, lim = T$lc_lim)) +
    guides(
      colour   = guide_legend(ncol = 1, override.aes = list(
        linetype = c("solid", "42", "dotted"), shape = c(21, NA, NA), fill = c(PAL$blue, NA, NA), size = 2.1
      )),
      linetype = "none"
    ) +
    scale_y_continuous(breaks = seq(0, 1.0, 0.2), expand = c(0, 0)) +
    coord_cartesian(xlim = c(2014.55, 2022.45), ylim = c(0, 1.06)) +
    labs(y = T$yc) +
    theme_nature_open(base_size = 8.0, lang = LANG, device = device) +
    theme(
      legend.position  = "top",
      legend.key.width = unit(12, "pt"),
      legend.margin    = margin(b = 2)
    )

  (p_a | p_b | p_c) +
    plot_layout(widths = c(1.06, 1, 1)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(family = "Arial", face = "bold", size = 10.5, colour = PAL$ink))
}

save_nature_fig(
  build_fig2("ragg"),
  stem = T$stem, width_in = 7.205, height_in = 3.30,
  plot_pdf = build_fig2("cairo_pdf")
)
