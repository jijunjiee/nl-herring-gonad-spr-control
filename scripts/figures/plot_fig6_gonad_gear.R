# ==============================================================================
# Benchmark Figure 6 (Nature Minimal Low-Saturation Style — R ggplot2 + patchwork)
# Empirical Maternal Gonad Hyperallometry & Multi-Gear Selectivity Control
# Reads frozen Source Data CSVs from: data/figure_source_data/
# Bilingual switch: Rscript plot_fig6_gonad_gear.R [ZH|EN]
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
LANG <- if (length(args) >= 1 && toupper(args[1]) %in% c("ZH", "EN")) toupper(args[1]) else "ZH"

.fig_script_dir <- local({
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a) > 0) dirname(normalizePath(sub("^--file=", "", a[1]), winslash = "/")) else "scripts/figures"
})
source(file.path(.fig_script_dir, "theme_nature_herring.R"))

# DATA_DIR resolved dynamically by theme_nature_herring.R

# ------------------------------------------------------------------------------
# 1. Complete Bilingual Text Dictionary (ZH / EN)
# ------------------------------------------------------------------------------
TXT <- list(
  ZH = list(
    stem = "Fig6_Gonad_Gear_Control_ZH",
    # Panel a
    xa = "雌鱼全长 *L* (cm)",
    ya = "相对初熟母鱼 (25.7 cm) 的倍数",
    la_gon_fit = "性腺超异速 (*&beta;*<sub>gonad</sub> = 3.89)",
    la_som_fit = "体细胞净重 (*b*<sub>s</sub> = 2.73)",
    la_gon_emp = "4 期实测性腺均值 &plusmn; SE",
    la_som_emp = "4 期实测净重均值",
    ann_a = paste0(
      "<span style='color:#111111'><b>35 cm 大母鱼</b></span><br>",
      "<span style='color:#B84A39'><b>性腺 3.34 倍</b></span>",
      "<span style='color:#5B656E'> vs </span>",
      "<span style='color:#1F4E79'><b>净重 2.33 倍</b></span>"
    ),
    # Panel b
    xb = "围网单下限开捕全长 *L*<sub>c</sub> (cm)",
    yb = "产卵潜力比 (SPR)",
    lb_m100 = "*F/M* = 1.00 体重 SPR<sub>mass</sub>",
    lb_g100 = "*F/M* = 1.00 性腺 SPR<sub>gonad</sub>",
    lb_m125 = "*F/M* = 1.25 体重 SPR<sub>mass</sub>",
    lb_g125 = "*F/M* = 1.25 性腺 SPR<sub>gonad</sub>",
    ann_b_zone = paste0(
      "<span style='color:#8E5B13'><b>虚假达标区</b></span><br>",
      "<span style='color:#4A535B'>体重 &ge; 0.40，性腺 &lt; 0.40</span>"
    ),
    ann_b_line = "目标线 0.40",
    # Panel c
    xc = "实测性腺产卵潜力比 (SPR<sub>gonad</sub>，*F/M* = 1.25)",
    yc = "相对历史基准 YPR 变化 (%)",
    ann_c_safe = "真实 SPR<sub>gonad</sub> &ge; 0.40 安全区",
    lc_traj = "围网 &rarr; 钟形刺网配比轨迹",
    ann_c_s26 = "<span style='color:#B84A39'><b>100% 围网</b><br>(26 cm，未达标)</span>",
    ann_c_mix = "50% 刺网配比",
    ann_c_s28 = "围网提至 28 cm",
    ann_c_g305 = "<b>中网目刺网 (30.5 cm)</b>",
    ann_c_sl26 = "窗式 26–33 cm",
    ann_c_sl27 = "窗式 27–34 cm",
    ann_c_g344 = "<span style='color:#111111'><b>现行定置刺网 (34.4 cm)</b></span><br><span style='color:#4A535B'>+3.8%，最保守</span>",
    # Panel d (Cleveland Dumbbell)
    xd = "等产量 (+20% YPR) 下的繁殖保护指标 (%)",
    ld_spr = "总体性腺 SPR<sub>gonad</sub> (%)",
    ld_mega = "大母鱼 (&ge;32 cm) 留存率 (%)",
    hd_fm = "所需 *F/M*",
    d_labels = c(
      min_26     = "单下限 26 cm",
      min_27     = "单下限 27 cm",
      min_28     = "单下限 28 cm",
      slot_25_33 = "窗式 25–33 cm",
      slot_26_33 = "窗式 26–33 cm",
      slot_26_34 = "窗式 26–34 cm"
    )
  ),
  EN = list(
    stem = "Fig6_Gonad_Gear_Control_EN",
    xa = "Female total length *L* (cm)",
    ya = "Relative output vs. *L*<sub>m50</sub> (25.7 cm)",
    la_gon_fit = "Gonad hyperallometry (*&beta;*<sub>gonad</sub> = 3.89)",
    la_som_fit = "Somatic weight (*b*<sub>s</sub> = 2.73)",
    la_gon_emp = "Stage 4 gonad mean &plusmn; SE",
    la_som_emp = "Stage 4 somatic mean",
    ann_a = paste0(
      "<span style='color:#111111'><b>35 cm mega-spawner</b></span><br>",
      "<span style='color:#B84A39'><b>3.34&times; gonad</b></span>",
      "<span style='color:#5B656E'> vs. </span>",
      "<span style='color:#1F4E79'><b>2.33&times; somatic</b></span>"
    ),
    xb = "Seine minimum length *L*<sub>c</sub> (cm)",
    yb = "Spawning potential ratio (SPR)",
    lb_m100 = "*F/M* = 1.00 somatic SPR<sub>mass</sub>",
    lb_g100 = "*F/M* = 1.00 gonad SPR<sub>gonad</sub>",
    lb_m125 = "*F/M* = 1.25 somatic SPR<sub>mass</sub>",
    lb_g125 = "*F/M* = 1.25 gonad SPR<sub>gonad</sub>",
    ann_b_zone = paste0(
      "<span style='color:#8E5B13'><b>False-compliance zone</b></span><br>",
      "<span style='color:#4A535B'>SPR<sub>mass</sub> &ge; 0.40, SPR<sub>gonad</sub> &lt; 0.40</span>"
    ),
    ann_b_line = "Target 0.40",
    xc = "Empirical gonad SPR (SPR<sub>gonad</sub>, *F/M* = 1.25)",
    yc = "Equilibrium YPR change vs. *c*<sub>0</sub> (%)",
    ann_c_safe = "True SPR<sub>gonad</sub> &ge; 0.40 safe zone",
    lc_traj = "Seine &rarr; gillnet fleet-mix path",
    ann_c_s26 = "<span style='color:#B84A39'><b>100% seine</b><br>(26 cm, fails)</span>",
    ann_c_mix = "50% gillnet mix",
    ann_c_s28 = "Seine 28 cm",
    ann_c_g305 = "<b>Tuned gillnet (30.5 cm)</b>",
    ann_c_sl26 = "Slot 26–33 cm",
    ann_c_sl27 = "Slot 27–34 cm",
    ann_c_g344 = "<span style='color:#111111'><b>Current gillnet (34.4 cm)</b></span><br><span style='color:#4A535B'>+3.8%, conservative</span>",
    xd = "Reproductive protection at iso-yield (+20% YPR, %)",
    ld_spr = "Total SPR<sub>gonad</sub> (%)",
    ld_mega = "Mega-spawner (&ge;32 cm) (%)",
    hd_fm = "Req. *F/M*",
    d_labels = c(
      min_26     = "Min. 26 cm",
      min_27     = "Min. 27 cm",
      min_28     = "Min. 28 cm",
      slot_25_33 = "Slot 25–33 cm",
      slot_26_33 = "Slot 26–33 cm",
      slot_26_34 = "Slot 26–34 cm"
    )
  )
)
T <- TXT[[LANG]]

# ------------------------------------------------------------------------------
# 2. Load Frozen Source Data CSVs
# ------------------------------------------------------------------------------
df_6a_cur <- read.csv(file.path(DATA_DIR, "fig6a_curves.csv"))
df_6a_emp <- read.csv(file.path(DATA_DIR, "fig6a_emp_stage4.csv"))
df_6a_met <- read.csv(file.path(DATA_DIR, "fig6a_meta.csv"))
df_6b     <- read.csv(file.path(DATA_DIR, "fig6b_spr_grid.csv"))
df_6c     <- read.csv(file.path(DATA_DIR, "fig6c_gear_fixed125.csv"))
df_6d     <- read.csv(file.path(DATA_DIR, "fig6d_isoyield.csv"))

build_fig6 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  # ============================================================================
  # Panel a: Maternal Gonad Hyperallometry vs Somatic Allometry
  # ============================================================================
  L_ref <- df_6a_met$L_ref[1]
  r35_g <- df_6a_met$r35_g[1]
  r35_s <- df_6a_met$r35_s[1]

  df_6a_lines <- rbind(
    data.frame(L_cm = df_6a_cur$L_cm, val = df_6a_cur$rel_gon, series = "gon_fit"),
    data.frame(L_cm = df_6a_cur$L_cm, val = df_6a_cur$rel_som, series = "som_fit")
  )
  df_6a_lines$series <- factor(df_6a_lines$series, levels = c("gon_fit", "som_fit"))

  df_6a_pts <- rbind(
    data.frame(L_bin = df_6a_emp$L_bin, val = df_6a_emp$rel_gon_mean, pt_grp = "gon_emp"),
    data.frame(L_bin = df_6a_emp$L_bin, val = df_6a_emp$rel_som_mean, pt_grp = "som_emp")
  )
  df_6a_pts$pt_grp <- factor(df_6a_pts$pt_grp, levels = c("gon_emp", "som_emp"))

  p_a <- ggplot() +
    geom_vline(xintercept = L_ref, linetype = "dotted", colour = PAL$muted, linewidth = 0.42) +
    geom_hline(yintercept = 1.0,   linetype = "dotted", colour = PAL$muted, linewidth = 0.42) +
    geom_ribbon(
      data = df_6a_cur,
      aes(x = L_cm, ymin = rel_gon_lo, ymax = rel_gon_hi),
      fill = PAL$fill_red, alpha = 0.72
    ) +
    geom_line(
      data = df_6a_lines,
      aes(x = L_cm, y = val, colour = series, linetype = series),
      linewidth = 0.90
    ) +
    geom_errorbar(
      data = df_6a_emp,
      aes(x = L_bin, ymin = rel_gon_mean - rel_gon_se, ymax = rel_gon_mean + rel_gon_se),
      colour = PAL$red, width = 0.24, linewidth = 0.44
    ) +
    # Single clean legend for empirical markers (zero duplication!)
    geom_point(
      data = df_6a_pts[df_6a_pts$pt_grp == "gon_emp", ],
      aes(x = L_bin, y = val, shape = pt_grp),
      fill = PAL$red, colour = "white", size = 2.35, stroke = 0.42
    ) +
    geom_point(
      data = df_6a_pts[df_6a_pts$pt_grp == "som_emp", ],
      aes(x = L_bin, y = val, shape = pt_grp),
      fill = "white", colour = PAL$blue, size = 2.00, stroke = 0.65
    ) +
    # Double-headed gap indicator at 35 cm (2.33x -> 3.34x)
    annotate(
      "segment", x = 35.0, xend = 35.0, y = r35_s + 0.08, yend = r35_g - 0.08,
      colour = PAL$red, linewidth = 0.55,
      arrow = arrow(ends = "both", length = unit(1.3, "mm"), type = "closed")
    ) +
    annotate(
      "curve", x = 32.3, y = 0.92, xend = 34.88, yend = 2.82,
      curvature = 0.24, colour = PAL$red, linewidth = 0.48,
      arrow = arrow(length = unit(1.6, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 28.0, y = 0.58, label = T$ann_a,
      family = FAM, size = 2.52, hjust = 0, vjust = 0.5,
      fill = alpha("white", 0.92), label.color = NA,
      label.padding = unit(c(1.5, 2.5, 1.5, 2.5), "pt")
    ) +
    scale_colour_manual(
      name   = "fit",
      values = c(gon_fit = PAL$red, som_fit = PAL$blue),
      labels = c(gon_fit = T$la_gon_fit, som_fit = T$la_som_fit)
    ) +
    scale_linetype_manual(
      name   = "fit",
      values = c(gon_fit = "solid", som_fit = "42"),
      labels = c(gon_fit = T$la_gon_fit, som_fit = T$la_som_fit)
    ) +
    scale_shape_manual(
      name   = "emp",
      values = c(gon_emp = 21, som_emp = 22),
      labels = c(gon_emp = T$la_gon_emp, som_emp = T$la_som_emp)
    ) +
    guides(
      colour   = guide_legend(order = 1, override.aes = list(linewidth = 0.85)),
      linetype = guide_legend(order = 1),
      shape    = guide_legend(order = 2, override.aes = list(
        fill   = c(PAL$red, "white"),
        colour = c(PAL$red, PAL$blue),
        size   = c(2.25, 1.95),
        stroke = c(0.45, 0.65)
      ))
    ) +
    scale_x_continuous(breaks = seq(24, 38, 2), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.5, 4.5, 0.5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(23.3, 38.0), ylim = c(0.25, 4.75)) +
    labs(x = T$xa, y = T$ya) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.03, 0.98),
      legend.justification = c(0, 1),
      legend.background    = element_rect(fill = alpha("white", 0.92), colour = NA),
      legend.spacing.y     = unit(0.5, "pt"),
      legend.key.height    = unit(8.8, "pt")
    )

  # ============================================================================
  # Panel b: Somatic SPR_mass vs Gonad SPR_gonad False-Compliance Zone
  # ============================================================================
  df_6b_long <- rbind(
    data.frame(Lc_cm = df_6b$Lc_cm[df_6b$FM == 1.00], spr = df_6b$SPR_mass_mean[df_6b$FM == 1.00],  grp = "m100"),
    data.frame(Lc_cm = df_6b$Lc_cm[df_6b$FM == 1.00], spr = df_6b$SPR_gonad_mean[df_6b$FM == 1.00], grp = "g100"),
    data.frame(Lc_cm = df_6b$Lc_cm[df_6b$FM == 1.25], spr = df_6b$SPR_mass_mean[df_6b$FM == 1.25],  grp = "m125"),
    data.frame(Lc_cm = df_6b$Lc_cm[df_6b$FM == 1.25], spr = df_6b$SPR_gonad_mean[df_6b$FM == 1.25], grp = "g125")
  )
  df_6b_long$grp <- factor(df_6b_long$grp, levels = c("m100", "g100", "m125", "g125"))

  p_b <- ggplot() +
    annotate(
      "rect", xmin = 25.6, xmax = 27.9, ymin = -Inf, ymax = Inf,
      fill = PAL$fill_cream, alpha = 0.90
    ) +
    geom_ribbon(
      data = df_6b[df_6b$FM == 1.00, ],
      aes(x = Lc_cm, ymin = SPR_gonad_lo, ymax = SPR_gonad_hi),
      fill = PAL$fill_blue, alpha = 0.65
    ) +
    geom_ribbon(
      data = df_6b[df_6b$FM == 1.25, ],
      aes(x = Lc_cm, ymin = SPR_gonad_lo, ymax = SPR_gonad_hi),
      fill = PAL$fill_red, alpha = 0.55
    ) +
    geom_hline(yintercept = 0.40, linetype = "dotted", colour = PAL$green, linewidth = 0.65) +
    annotate(
      "text", x = 20.3, y = 0.411, label = T$ann_b_line,
      family = FAM, size = 2.45, colour = PAL$green, fontface = "bold", hjust = 0, vjust = 0
    ) +
    geom_line(
      data = df_6b_long,
      aes(x = Lc_cm, y = spr, colour = grp, linetype = grp),
      linewidth = 0.84
    ) +
    geom_point(
      data = df_6b_long[df_6b_long$grp %in% c("g100", "g125"), ],
      aes(x = Lc_cm, y = spr, fill = grp, shape = grp),
      colour = "white", size = 2.25, stroke = 0.42
    ) +
    annotate(
      "curve", x = 27.6, y = 0.262, xend = 26.82, yend = 0.376,
      curvature = -0.15, colour = "#8E5B13", linewidth = 0.50,
      arrow = arrow(length = unit(1.6, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 27.6, y = 0.230, label = T$ann_b_zone,
      family = FAM, size = 2.48, hjust = 0.5, vjust = 0.5,
      fill = alpha("white", 0.90), label.color = NA,
      label.padding = unit(c(1.5, 2.5, 1.5, 2.5), "pt")
    ) +
    scale_colour_manual(
      values = c(m100 = PAL$blue, g100 = PAL$blue, m125 = PAL$red, g125 = PAL$red),
      labels = c(m100 = T$lb_m100, g100 = T$lb_g100, m125 = T$lb_m125, g125 = T$lb_g125)
    ) +
    scale_linetype_manual(
      values = c(m100 = "42", g100 = "solid", m125 = "42", g125 = "solid"),
      labels = c(m100 = T$lb_m100, g100 = T$lb_g100, m125 = T$lb_m125, g125 = T$lb_g125)
    ) +
    scale_fill_manual(
      values = c(m100 = NA, g100 = PAL$blue, m125 = NA, g125 = PAL$red),
      guide  = "none"
    ) +
    scale_shape_manual(
      values = c(m100 = NA, g100 = 21, m125 = NA, g125 = 24),
      guide  = "none"
    ) +
    guides(
      colour = guide_legend(override.aes = list(
        shape    = c(NA, 21, NA, 24),
        fill     = c(NA, PAL$blue, NA, PAL$red),
        linetype = c("42", "solid", "42", "solid"),
        size     = 2.15
      )),
      linetype = "none"
    ) +
    scale_x_continuous(breaks = seq(20, 30, 2), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.2, 0.6, 0.1), expand = c(0, 0)) +
    coord_cartesian(xlim = c(20.0, 31.2), ylim = c(0.18, 0.64)) +
    labs(x = T$xb, y = T$yb) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.03, 0.98),
      legend.justification = c(0, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.key.height    = unit(8.8, "pt")
    )

  # ============================================================================
  # Panel c: Fixed-Effort (F/M = 1.25) Multi-Gear Trade-Off
  # ============================================================================
  rownames(df_6c) <- df_6c$key
  mix_keys <- c("seine_26", "mix_75_25", "mix_50_50", "mix_25_75", "gillnet_305")
  df_mix   <- df_6c[mix_keys, ]

  bench_keys <- c("seine_26", "seine_28", "slot_26_33", "slot_27_34", "gillnet_305", "gillnet_344")
  df_bench   <- df_6c[bench_keys, ]
  df_bench$col_pt <- c(PAL$red, PAL$blue, PAL$green, PAL$green, PAL$gold, PAL$ink)
  df_bench$shp_pt <- c(4, 22, 23, 23, 24, 25)

  p_c <- ggplot() +
    annotate(
      "rect", xmin = 0.40, xmax = 0.544, ymin = 0, ymax = 37.8,
      fill = PAL$fill_green, alpha = 0.72
    ) +
    geom_vline(xintercept = 0.40, linetype = "dashed", colour = PAL$green, linewidth = 0.65) +
    annotate(
      "richtext", x = 0.405, y = 36.6, label = T$ann_c_safe,
      family = FAM, size = 2.52, colour = PAL$green, fontface = "bold",
      hjust = 0, vjust = 1, fill = NA, label.color = NA, label.padding = unit(0, "pt")
    ) +
    geom_path(
      data = df_mix,
      aes(x = SPR_gonad_mean, y = dYPR_mean_pct, colour = "traj"),
      linewidth = 0.88
    ) +
    geom_point(
      data = df_mix[2:4, ],
      aes(x = SPR_gonad_mean, y = dYPR_mean_pct),
      shape = 21, fill = PAL$plum, colour = "white", size = 2.40, stroke = 0.45
    ) +
    geom_point(
      data = df_bench[df_bench$key != "seine_26", ],
      aes(x = SPR_gonad_mean, y = dYPR_mean_pct),
      shape = df_bench$shp_pt[df_bench$key != "seine_26"],
      fill  = df_bench$col_pt[df_bench$key != "seine_26"],
      colour = "white", size = 2.95, stroke = 0.52
    ) +
    geom_point(
      data = df_bench[df_bench$key == "seine_26", ],
      aes(x = SPR_gonad_mean, y = dYPR_mean_pct),
      shape = 4, colour = PAL$red, size = 2.9, stroke = 1.20
    ) +
    # 100% seine (stays cleanly left of x=0.40!)
    annotate(
      "richtext",
      x = df_6c["seine_26", "SPR_gonad_mean"] + 0.005,
      y = df_6c["seine_26", "dYPR_mean_pct"] + 0.8,
      label = T$ann_c_s26, family = FAM, size = 2.38, hjust = 0, vjust = 0.5,
      fill = NA, label.color = NA, label.padding = unit(0, "pt")
    ) +
    annotate(
      "curve",
      x = 0.352, y = 22.8,
      xend = df_6c["mix_50_50", "SPR_gonad_mean"] - 0.002,
      yend = df_6c["mix_50_50", "dYPR_mean_pct"] - 0.8,
      curvature = -0.18, colour = PAL$plum, linewidth = 0.42,
      arrow = arrow(length = unit(1.3, "mm"), type = "closed")
    ) +
    annotate(
      "text",
      x = 0.350, y = 21.8,
      label = T$ann_c_mix, family = FAM, size = 2.40, colour = PAL$plum, hjust = 0.5, vjust = 1
    ) +
    # Seine 28 cm
    annotate(
      "curve",
      x = 0.440, y = 25.4,
      xend = df_6c["seine_28", "SPR_gonad_mean"] + 0.004,
      yend = df_6c["seine_28", "dYPR_mean_pct"] + 0.7,
      curvature = 0.16, colour = PAL$blue, linewidth = 0.46,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "text", x = 0.442, y = 25.4, label = T$ann_c_s28,
      family = FAM, size = 2.50, colour = PAL$blue, fontface = "bold", hjust = 0, vjust = 0.5
    ) +
    # Tuned gillnet 30.5 cm
    annotate(
      "segment",
      x = 0.436, y = 19.6,
      xend = df_6c["gillnet_305", "SPR_gonad_mean"] + 0.005,
      yend = df_6c["gillnet_305", "dYPR_mean_pct"] + 0.1,
      colour = PAL$gold, linewidth = 0.46,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 0.438, y = 19.6, label = T$ann_c_g305,
      family = FAM, size = 2.50, colour = "#A86614", hjust = 0, vjust = 0.5,
      fill = NA, label.color = NA, label.padding = unit(0, "pt")
    ) +
    # Harvest slots
    annotate(
      "text",
      x = df_6c["slot_26_33", "SPR_gonad_mean"] + 0.006,
      y = df_6c["slot_26_33", "dYPR_mean_pct"] + 0.4,
      label = T$ann_c_sl26, family = FAM, size = 2.45, colour = PAL$green, hjust = 0, vjust = 0
    ) +
    annotate(
      "text",
      x = df_6c["slot_27_34", "SPR_gonad_mean"] + 0.007,
      y = df_6c["slot_27_34", "dYPR_mean_pct"] - 0.1,
      label = T$ann_c_sl27, family = FAM, size = 2.45, colour = PAL$green, fontface = "bold", hjust = 0, vjust = 0.5
    ) +
    # Current empirical gillnet 34.4 cm (clean space above curved arrow!)
    annotate(
      "curve",
      x = 0.482, y = 5.2,
      xend = df_6c["gillnet_344", "SPR_gonad_mean"] - 0.005,
      yend = df_6c["gillnet_344", "dYPR_mean_pct"] + 0.5,
      curvature = -0.15, colour = PAL$ink, linewidth = 0.46,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 0.468, y = 7.4, label = T$ann_c_g344,
      family = FAM, size = 2.42, hjust = 0.5, vjust = 0.5,
      fill = NA, label.color = NA, label.padding = unit(0, "pt")
    ) +
    scale_colour_manual(values = c(traj = PAL$plum), labels = c(traj = T$lc_traj)) +
    scale_x_continuous(breaks = seq(0.35, 0.50, 0.05), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 35, 5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0.318, 0.544), ylim = c(0, 37.8)) +
    labs(x = T$xc, y = T$yc) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.02, 0.03),
      legend.justification = c(0, 0),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA)
    )

  # ============================================================================
  # Panel d (Q9): Cleveland Dumbbell Plot at Iso-Yield (+20% YPR)
  # ============================================================================
  df_6d$label   <- unname(T$d_labels[df_6d$key])
  df_6d$label_f <- factor(df_6d$label, levels = rev(df_6d$label))

  df_6d_pts <- rbind(
    data.frame(label_f = df_6d$label_f, val = df_6d$SPR_gonad_pct,  metric = "spr"),
    data.frame(label_f = df_6d$label_f, val = df_6d$mega32_ret_pct, metric = "mega")
  )
  df_6d_pts$metric <- factor(df_6d_pts$metric, levels = c("spr", "mega"))

  p_d <- ggplot() +
    geom_hline(yintercept = 1:6, colour = PAL$hair, linewidth = 0.35) +
    geom_hline(yintercept = 3.5, linetype = "dashed", colour = "#B0BCC6", linewidth = 0.45) +
    geom_vline(xintercept = 40, linetype = "dotted", colour = PAL$green, linewidth = 0.65) +
    annotate(
      "text", x = 40.7, y = 0.50, label = "40%",
      family = "Arial", size = 2.40, colour = PAL$green, fontface = "bold", hjust = 0, vjust = 0
    ) +
    geom_segment(
      data = df_6d,
      aes(x = mega32_ret_pct, xend = SPR_gonad_pct, y = label_f, yend = label_f),
      colour = "#8C9AA6", linewidth = 1.05, lineend = "round"
    ) +
    geom_point(
      data = df_6d_pts,
      aes(x = val, y = label_f, fill = metric, shape = metric),
      colour = "white", size = 3.30, stroke = 0.55
    ) +
    geom_text(
      data = df_6d,
      aes(x = mega32_ret_pct - 1.5, y = label_f, label = sprintf("%.1f%%", mega32_ret_pct)),
      family = "Arial", size = 2.52, colour = "#A86614", fontface = "bold", hjust = 1, vjust = 0.5
    ) +
    geom_text(
      data = df_6d,
      aes(x = SPR_gonad_pct + 1.5, y = label_f, label = sprintf("%.1f%%", SPR_gonad_pct)),
      family = "Arial", size = 2.52, colour = PAL$blue, fontface = "bold", hjust = 0, vjust = 0.5
    ) +
    annotate(
      "richtext", x = 62.5, y = 6.55, label = T$hd_fm,
      family = FAM, size = 2.40, colour = PAL$muted, hjust = 0.5, vjust = 0.5,
      fill = NA, label.color = NA, label.padding = unit(0, "pt")
    ) +
    geom_text(
      data = df_6d,
      aes(x = 62.5, y = label_f, label = sprintf("%.2f", required_apical_FM)),
      family = "Arial", size = 2.48, colour = PAL$muted, hjust = 0.5, vjust = 0.5
    ) +
    scale_fill_manual(
      values = c(spr = PAL$blue, mega = PAL$gold),
      labels = c(spr = T$ld_spr, mega = T$ld_mega)
    ) +
    scale_shape_manual(
      values = c(spr = 21, mega = 23),
      labels = c(spr = T$ld_spr, mega = T$ld_mega)
    ) +
    scale_x_continuous(breaks = seq(15, 55, 10), expand = c(0, 0)) +
    scale_y_discrete(expand = expansion(add = c(0.65, 0.88))) +
    coord_cartesian(xlim = c(14, 67.0), clip = "off") +
    labs(x = T$xd, y = NULL) +
    theme_nature_open(base_size = 8.2, lang = LANG, device = device) +
    theme(
      axis.line.y          = element_blank(),
      axis.ticks.y         = element_blank(),
      axis.text.y          = element_text(family = FAM, size = 7.6, colour = PAL$ink, margin = margin(r = 4)),
      legend.position      = "top",
      legend.justification = c(0.35, 0),
      legend.direction     = "horizontal",
      legend.margin        = margin(t = 0, b = 2, r = 6),
      legend.key.width     = unit(9, "pt"),
      legend.spacing.x     = unit(5, "pt")
    )

  # Assemble 2x2 Master Figure with Pixel-Exact patchwork Alignment
  (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1, 1.04), heights = c(1, 1.02)) +
    plot_annotation(tag_levels = "a") &
    theme(
      plot.tag = element_text(family = "Arial", face = "bold", size = 10.5, colour = PAL$ink)
    )
}

fig6_ragg <- build_fig6("ragg")
fig6_pdf  <- build_fig6("cairo_pdf")
save_nature_fig(fig6_ragg, stem = T$stem, width_in = 7.205, height_in = 5.85, plot_pdf = fig6_pdf)
