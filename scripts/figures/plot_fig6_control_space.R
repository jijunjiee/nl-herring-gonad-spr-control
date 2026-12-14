# ==============================================================================
# Figure 5 (Nature Minimal Low-Saturation Style — R ggplot2 + patchwork)
# Unified Gonad-Based (SPR_gonad) Coupled YPR-SPR Control Space
# Upgrades (Q3):
#   - 0.5 cm dense smooth 2D grid (zero stair-step jaggedness!)
#   - Modern soft ocean-mist perceptual gradient (goodbye dated YlGnBu)
#   - External slim vertical colorbar on the right of Panel c (zero occlusion!)
#   - DFO legal TL conversion band (27.9-29.8 cm) + exact F/M >= 0.58 callout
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
    stem = "Fig6_YPR_SPR_ControlSpace_ZH",
    x_lc = "50% 选择全长 *L*<sub>c</sub> (cm)",
    ya = "相对历史基准 *c*<sub>0</sub> 的 YPR 变化 (%)",
    yb = "产卵潜力比 (SPR<sub>gonad</sub> / SPR<sub>mass</sub>)",
    yc = "相对捕捞死亡率 (*F/M*)",
    xd = "相对捕捞死亡率 (*F/M*)",
    yd = "相对历史 *c*<sub>0</sub> 的均衡 YPR 变化 (%)",
    la_low  = "低压力 *F/M* = 0.21 (后验 CrI)",
    la_hi   = "固定高压 *F/M* = 0.95 (条件 CrI)",
    la_c0   = "历史基准 *c*<sub>0</sub> (30.5 cm，0%)",
    la_cY   = "无约束峰值 *c*<sub>Y</sub> (18 cm，+55.3%)",
    la_cL   = "LBB *L*<sub>c,opt</sub> (22 cm，+51.6%，未达标)",
    la_copt = "安全最优 *c** (26 cm，+35.5%，达标)",
    lb_low  = "*F/M* = 0.21 (SPR<sub>gonad</sub>)",
    lb_hi   = "*F/M* = 0.95 (SPR<sub>gonad</sub>，联合 CrI)",
    lb_mass = "*F/M* = 0.95 (体重 SPR<sub>mass</sub>)",
    ann_b40 = "目标线 0.40", ann_b30 = "下限线 0.30", ann_bsafe = "达标域 (&ge;26 cm)",
    cbar_t  = "归一化\nYPR",
    lc_cL   = "LBB *L*<sub>c,opt</sub>",
    lc_gon  = "性腺安全最优 *c** (95%)",
    lc_mass = "传统体重 95% 边界 (SPR<sub>mass</sub>)",
    lc_lm50 = "雌鱼 *L*<sub>m50</sub> (25.7 cm)",
    ann_dfo = "<span style='color:#8E5B13'><b>DFO 法规带<br>27.9–29.8 cm</b></span>",
    ld_cL   = "无约束 *L*<sub>c,opt</sub> (*F/M* &ge; 0.58 未达标)",
    ld_30   = "SPR<sub>gonad</sub> &ge; 0.30 约束最优 *c**",
    ld_40   = "SPR<sub>gonad</sub> &ge; 0.40 约束最优 *c** (95% CrI)",
    ann_d   = "<span style='color:#B84A39'><b>LBB *L*<sub>c,opt</sub> 低于<br>SPR<sub>gonad</sub> = 0.40<br>(*F/M* &ge; 0.58)</b></span>"
  ),
  EN = list(
    stem = "Fig6_YPR_SPR_ControlSpace_EN",
    x_lc = "50% selection length *L*<sub>c</sub> (cm)",
    ya = "Equilibrium YPR change vs. *c*<sub>0</sub> (%)",
    yb = "Spawning potential ratio (SPR<sub>gonad</sub> / SPR<sub>mass</sub>)",
    yc = "Relative fishing mortality (*F/M*)",
    xd = "Relative fishing mortality (*F/M*)",
    yd = "Equilibrium YPR change vs. *c*<sub>0</sub> (%)",
    la_low  = "Low *F/M* = 0.21 (posterior CrI)",
    la_hi   = "High *F/M* = 0.95 (conditional CrI)",
    la_c0   = "Historical *c*<sub>0</sub> (30.5 cm, 0%)",
    la_cY   = "Unconstrained *c*<sub>Y</sub> (18 cm, +55.3%)",
    la_cL   = "LBB *L*<sub>c,opt</sub> (22 cm, +51.6%, fails)",
    la_copt = "Safe optimal *c** (26 cm, +35.5%, passes)",
    lb_low  = "*F/M* = 0.21 (SPR<sub>gonad</sub>)",
    lb_hi   = "*F/M* = 0.95 (SPR<sub>gonad</sub>, joint CrI)",
    lb_mass = "*F/M* = 0.95 (somatic SPR<sub>mass</sub>)",
    ann_b40 = "Target 0.40", ann_b30 = "Limit 0.30", ann_bsafe = "Safe (&ge;26 cm)",
    cbar_t  = "Norm.\nYPR",
    lc_cL   = "LBB *L*<sub>c,opt</sub>",
    lc_gon  = "Gonad safe *c** (95%)",
    lc_mass = "Somatic 95% bound (SPR<sub>mass</sub>)",
    lc_lm50 = "Female *L*<sub>m50</sub> (25.7 cm)",
    ann_dfo = "<span style='color:#8E5B13'><b>DFO legal<br>27.9–29.8 cm</b></span>",
    ld_cL   = "Unconstrained *L*<sub>c,opt</sub> (fails *F/M* &ge; 0.58)",
    ld_30   = "SPR<sub>gonad</sub> &ge; 0.30 constrained *c**",
    ld_40   = "SPR<sub>gonad</sub> &ge; 0.40 constrained *c** (95% CrI)",
    ann_d   = "<span style='color:#B84A39'><b>LBB *L*<sub>c,opt</sub> falls below<br>SPR<sub>gonad</sub> = 0.40<br>(*F/M* &ge; 0.58)</b></span>"
  )
)
T <- TXT[[LANG]]

df_ab   <- read.csv(file.path(DATA_DIR, "fig5ab_curves.csv"))
df_surf <- read.csv(file.path(DATA_DIR, "fig5c_surface_dense.csv"))
df_copt <- read.csv(file.path(DATA_DIR, "fig5c_opt_smooth.csv"))
df_d    <- read.csv(file.path(DATA_DIR, "fig5d_pressure_slices.csv"))

# Exact marker coordinates on F/M = 0.95 curves
pick_pt <- function(c_target) df_ab[which.min(abs(df_ab$c_cm - c_target)), ]
pt_c0   <- pick_pt(30.5)
pt_cY   <- pick_pt(18.0)
pt_cL   <- pick_pt(22.0)
pt_copt <- pick_pt(26.0)

pts_ab <- data.frame(
  c_cm = c(pt_c0$c_cm, pt_cY$c_cm, pt_cL$c_cm, pt_copt$c_cm),
  y_a  = c(pt_c0$g_hi_mean, pt_cY$g_hi_mean, pt_cL$g_hi_mean, pt_copt$g_hi_mean),
  y_b  = c(pt_c0$sg_hi_mean, pt_cY$sg_hi_mean, pt_cL$sg_hi_mean, pt_copt$sg_hi_mean),
  grp  = factor(c("c0", "cY", "cL", "copt"), levels = c("c0", "cY", "cL", "copt"))
)

build_fig5 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  # ---- Panel a: Equilibrium YPR Change (%) vs L_c ----
  df_a_lines <- rbind(
    data.frame(c_cm = df_ab$c_cm, y = df_ab$g_low_mean, grp = "low"),
    data.frame(c_cm = df_ab$c_cm, y = df_ab$g_hi_mean,  grp = "hi")
  )
  df_a_lines$grp <- factor(df_a_lines$grp, levels = c("low", "hi"))

  p_a <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dotted", colour = PAL$muted, linewidth = 0.45) +
    geom_ribbon(data = df_ab, aes(x = c_cm, ymin = g_low_lo, ymax = g_low_hi), fill = PAL$fill_blue, alpha = 0.55) +
    geom_ribbon(data = df_ab, aes(x = c_cm, ymin = g_hi_lo,  ymax = g_hi_hi),  fill = PAL$fill_green, alpha = 0.65) +
    geom_line(data = df_a_lines, aes(x = c_cm, y = y, colour = grp, linetype = grp), linewidth = 0.88) +
    geom_point(
      data = pts_ab,
      aes(x = c_cm, y = y_a, shape = grp, fill = grp),
      colour = "white", size = 2.75, stroke = 0.48
    ) +
    scale_colour_manual(name = "l", values = c(low = "#4B759A", hi = PAL$blue), labels = c(low = T$la_low, hi = T$la_hi)) +
    scale_linetype_manual(name = "l", values = c(low = "42", hi = "solid"), labels = c(low = T$la_low, hi = T$la_hi)) +
    scale_shape_manual(
      name   = "p",
      values = c(c0 = 21, cY = 24, cL = 22, copt = 23),
      labels = c(c0 = T$la_c0, cY = T$la_cY, cL = T$la_cL, copt = T$la_copt)
    ) +
    scale_fill_manual(
      name   = "p",
      values = c(c0 = PAL$ink, cY = PAL$gold, cL = PAL$red, copt = PAL$green),
      labels = c(c0 = T$la_c0, cY = T$la_cY, cL = T$la_cL, copt = T$la_copt)
    ) +
    guides(
      colour   = guide_legend(order = 1),
      linetype = guide_legend(order = 1),
      shape    = guide_legend(order = 2, override.aes = list(size = 2.4, colour = "white")),
      fill     = guide_legend(order = 2)
    ) +
    scale_x_continuous(breaks = seq(20, 35, 5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(-25, 150, 25), expand = c(0, 0)) +
    coord_cartesian(xlim = c(16.6, 37.4), ylim = c(-34, 162)) +
    labs(x = T$x_lc, y = T$ya) +
    theme_nature_open(base_size = 8.1, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.99, 0.99),
      legend.justification = c(1, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.spacing.y     = unit(0.2, "pt"),
      legend.key.height    = unit(8.0, "pt")
    )

  # ---- Panel b: SPR_gonad vs SPR_mass Response Curves ----
  df_b_lines <- rbind(
    data.frame(c_cm = df_ab$c_cm, y = df_ab$sg_low_mean, grp = "low"),
    data.frame(c_cm = df_ab$c_cm, y = df_ab$sg_hi_mean,  grp = "hi"),
    data.frame(c_cm = df_ab$c_cm, y = df_ab$sm_hi_mean,  grp = "mass")
  )
  df_b_lines$grp <- factor(df_b_lines$grp, levels = c("low", "hi", "mass"))

  p_b <- ggplot() +
    annotate("rect", xmin = 26.0, xmax = 37.4, ymin = 0.12, ymax = 1.24, fill = PAL$fill_green, alpha = 0.45) +
    annotate("richtext", x = 37.0, y = 0.16, label = T$ann_bsafe, family = FAM, size = 2.32, colour = PAL$green, fontface = "bold", hjust = 1, vjust = 0, fill = NA, label.color = NA, label.padding = unit(0, "pt")) +
    geom_ribbon(data = df_ab, aes(x = c_cm, ymin = sg_low_lo, ymax = sg_low_hi), fill = PAL$fill_blue, alpha = 0.50) +
    geom_ribbon(data = df_ab, aes(x = c_cm, ymin = sg_hi_j_lo, ymax = sg_hi_j_hi), fill = PAL$fill_green, alpha = 0.65) +
    geom_hline(yintercept = 0.40, linetype = "dotted", colour = PAL$green, linewidth = 0.65) +
    geom_hline(yintercept = 0.30, linetype = "dashed", colour = PAL$red, linewidth = 0.56) +
    annotate("text", x = 16.9, y = 0.415, label = T$ann_b40, family = FAM, size = 2.30, colour = PAL$green, fontface = "bold", hjust = 0, vjust = 0) +
    annotate("text", x = 16.9, y = 0.312, label = T$ann_b30, family = FAM, size = 2.30, colour = PAL$red, fontface = "bold", hjust = 0, vjust = 0) +
    geom_line(data = df_b_lines, aes(x = c_cm, y = y, colour = grp, linetype = grp), linewidth = 0.86) +
    geom_point(
      data = pts_ab,
      aes(x = c_cm, y = y_b),
      shape  = c(21, 24, 22, 23),
      fill   = c(PAL$ink, PAL$gold, PAL$red, PAL$green),
      colour = "white", size = 2.75, stroke = 0.48
    ) +
    scale_colour_manual(values = c(low = "#4B759A", hi = PAL$blue, mass = PAL$plum), labels = c(low = T$lb_low, hi = T$lb_hi, mass = T$lb_mass)) +
    scale_linetype_manual(values = c(low = "42", hi = "solid", mass = "4111"), labels = c(low = T$lb_low, hi = T$lb_hi, mass = T$lb_mass)) +
    scale_x_continuous(breaks = seq(20, 35, 5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.2, 1.2, 0.2), expand = c(0, 0)) +
    coord_cartesian(xlim = c(16.6, 37.4), ylim = c(0.12, 1.26)) +
    labs(x = T$x_lc, y = T$yb) +
    theme_nature_open(base_size = 8.1, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.03, 0.98),
      legend.justification = c(0, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.key.height    = unit(8.8, "pt")
    )

  # ---- Panel c (Q3 UPGRADE: Smooth 0.5 cm 2D Surface + External Slim Colorbar!) ----
  # Compute smooth 95% contour paths directly on 0.5 cm grid
  p_c <- ggplot() +
    geom_raster(data = df_surf, aes(x = Lc_cm, y = FM, fill = YPR_norm), interpolate = TRUE) +
    geom_contour(data = df_surf, aes(x = Lc_cm, y = FM, z = YPR_norm), breaks = seq(0.4, 0.95, 0.1), colour = alpha("white", 0.35), linewidth = 0.32) +
    # Translucent warm-ochre DFO legal TL conversion band (27.9 - 29.8 cm)
    annotate("rect", xmin = 27.9, xmax = 29.8, ymin = 0.20, ymax = 2.00, fill = PAL$fill_cream, alpha = 0.55) +
    geom_vline(xintercept = c(27.9, 29.8), colour = PAL$gold, linewidth = 0.45, alpha = 0.88) +
    # Female Lm50 reference
    geom_vline(xintercept = 25.67, linetype = "dotted", colour = PAL$ink, linewidth = 0.58) +
    # Smooth 95% Pr(SPR_mass >= 0.40) contour (plum dash-dot, sits ~1 cm left!)
    geom_contour(
      data = df_surf,
      aes(x = Lc_cm, y = FM, z = Pr40_mass, colour = "mass", linetype = "mass"),
      breaks = 0.95, linewidth = 0.85
    ) +
    # Smooth 0.5 cm 95% Pr(SPR_gonad >= 0.40) optimal c* curve (sage green solid!)
    geom_path(
      data = df_copt,
      aes(x = c40_gonad_smooth_cm, y = FM, colour = "gon", linetype = "gon"),
      linewidth = 0.98
    ) +
    geom_point(
      data = df_copt[seq(1, nrow(df_copt), 2), ],
      aes(x = c40_gonad_smooth_cm, y = FM),
      shape = 23, fill = PAL$green, colour = "white", size = 2.15, stroke = 0.40
    ) +
    # LBB L_c,opt curve (terracotta dashed!)
    geom_path(
      data = df_copt,
      aes(x = cL_raw_cm, y = FM, colour = "cL", linetype = "cL"),
      linewidth = 0.82
    ) +
    geom_point(
      data = df_copt[seq(1, nrow(df_copt), 2), ],
      aes(x = cL_raw_cm, y = FM),
      shape = 22, fill = PAL$red, colour = "white", size = 1.95, stroke = 0.35
    ) +
    # Direct DFO band callout at top-right open area
    annotate(
      "richtext", x = 30.2, y = 1.88, label = T$ann_dfo,
      family = FAM, size = 2.28, hjust = 0, vjust = 1,
      fill = alpha("white", 0.86), label.color = NA, label.padding = unit(c(1.5, 2, 1.5, 2), "pt")
    ) +
    # Invisible dummy for Lm50 legend entry (horizontal line key glyph!)
    geom_vline(aes(xintercept = 25.67, colour = "lm50", linetype = "lm50"), linewidth = 0.58, alpha = 0, key_glyph = draw_key_path) +
    scale_fill_gradientn(
      colours = c("#F7FBF9", "#DCEEEB", "#9AC6D1", "#4B84A8", "#1F4E79"),
      limits  = c(0.30, 1.00),
      breaks  = c(0.4, 0.6, 0.8, 1.0),
      oob     = scales::squish,
      name    = T$cbar_t
    ) +
    scale_colour_manual(
      name   = NULL,
      values = c(cL = PAL$red, gon = PAL$green, mass = PAL$plum, lm50 = PAL$ink),
      labels = if (LANG == "ZH") {
        c(
          cL   = expression("LBB " * italic(L)[c*","*opt]),
          gon  = expression("性腺安全最优 " * italic(c)^"*" * " (95%)"),
          mass = expression("传统体重 95% 边界 (SPR"[mass]*")"),
          lm50 = expression("雌鱼 " * italic(L)[m50] * " (25.7 cm)")
        )
      } else {
        c(
          cL   = expression("LBB " * italic(L)[c*","*opt]),
          gon  = expression("Gonad safe " * italic(c)^"*" * " (95%)"),
          mass = expression("Somatic 95% (SPR"[mass]*")"),
          lm50 = expression("Female " * italic(L)[m50] * " (25.7 cm)")
        )
      },
      breaks = c("cL", "gon", "mass", "lm50")
    ) +
    scale_linetype_manual(
      name   = NULL,
      values = c(cL = "42", gon = "solid", mass = "4111", lm50 = "dotted"),
      breaks = c("cL", "gon", "mass", "lm50")
    ) +
    guides(
      fill = guide_colorbar(
        position = "right",
        theme = theme(
          legend.title.position = "top",
          legend.key.width  = unit(6.5, "pt"),
          legend.key.height = unit(3.8, "cm"),
          legend.ticks      = element_line(colour = PAL$ink, linewidth = 0.35),
          legend.frame      = element_rect(colour = PAL$ink, linewidth = 0.35),
          legend.title      = element_text(family = FAM, size = 7.0, colour = PAL$ink, hjust = 0.5, lineheight = 1.05, margin = margin(b = 3)),
          legend.text       = element_text(family = "Arial", size = 7.0, colour = PAL$ink),
          legend.background = element_rect(fill = "transparent", colour = NA)
        )
      ),
      colour = guide_legend(
        title = NULL,
        position = "inside",
        override.aes = list(
          alpha     = 1,
          linewidth = 0.82,
          linetype  = c("42", "solid", "4111", "dotted"),
          shape     = c(22, 23, NA, NA),
          fill      = c(PAL$red, PAL$green, NA, NA),
          size      = 2.1
        ),
        theme = theme(
          legend.title      = element_blank(),
          legend.text       = element_text(family = FAM, size = 7.3, colour = PAL$ink),
          legend.background = element_rect(fill = alpha("white", 0.92), colour = NA),
          legend.key.height = unit(9.0, "pt"),
          legend.key.width  = unit(16, "pt"),
          legend.margin     = margin(2.5, 4, 2.5, 4)
        )
      ),
      linetype = "none"
    ) +
    scale_x_continuous(breaks = seq(17.5, 35, 2.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0.25, 2.0, 0.25), expand = c(0, 0)) +
    coord_cartesian(xlim = c(17.0, 36.0), ylim = c(0.20, 2.00)) +
    labs(x = T$x_lc, y = T$yc) +
    theme_nature_box(base_size = 8.1, lang = LANG, device = device, legend_markdown = FALSE) +
    theme(
      legend.position.inside      = c(0.98, 0.03),
      legend.justification.inside = c(1, 0),
      legend.box.spacing          = unit(3, "pt")
    )

  # ---- Panel d: Equilibrium YPR Gain Across F/M + Exact F/M = 0.58 Callout ----
  df_d_lines <- rbind(
    data.frame(FM = df_d$FM, val = df_d$gain_cL_pct,          grp = "cL"),
    data.frame(FM = df_d$FM, val = df_d$gain_SPR30_gonad_pct, grp = "s30"),
    data.frame(FM = df_d$FM, val = df_d$gain_SPR40_gonad_pct, grp = "s40")
  )
  df_d_lines$grp <- factor(df_d_lines$grp, levels = c("cL", "s30", "s40"))

  p_d <- ggplot() +
    geom_hline(yintercept = 0, linetype = "dotted", colour = PAL$hair, linewidth = 0.45) +
    geom_vline(xintercept = 0.58, linetype = "dotted", colour = PAL$red, linewidth = 0.62) +
    geom_ribbon(
      data = df_d,
      aes(x = FM, ymin = gain_SPR40_gonad_lo, ymax = gain_SPR40_gonad_hi),
      fill = PAL$fill_green, alpha = 0.72
    ) +
    geom_line(data = df_d_lines, aes(x = FM, y = val, colour = grp, linetype = grp), linewidth = 0.86) +
    geom_point(
      data = df_d_lines,
      aes(x = FM, y = val, fill = grp, shape = grp),
      colour = "white", size = 2.30, stroke = 0.40
    ) +
    # Clean callout sitting in wide open space below the legend (ZERO overlap!)
    annotate(
      "curve", x = 0.88, y = 92, xend = 0.60, yend = 72,
      curvature = 0.18, colour = PAL$red, linewidth = 0.46,
      arrow = arrow(length = unit(1.5, "mm"), type = "closed")
    ) +
    annotate(
      "richtext", x = 0.90, y = 92, label = T$ann_d,
      family = FAM, size = 2.38, hjust = 0, vjust = 0.5,
      fill = alpha("white", 0.90), label.color = NA, label.padding = unit(c(1.5, 2, 1.5, 2), "pt")
    ) +
    scale_colour_manual(values = c(cL = PAL$red, s30 = PAL$gold, s40 = PAL$green), labels = c(cL = T$ld_cL, s30 = T$ld_30, s40 = T$ld_40)) +
    scale_linetype_manual(values = c(cL = "42", s30 = "4111", s40 = "solid"), labels = c(cL = T$ld_cL, s30 = T$ld_30, s40 = T$ld_40)) +
    scale_fill_manual(values = c(cL = PAL$red, s30 = PAL$gold, s40 = PAL$green), labels = c(cL = T$ld_cL, s30 = T$ld_30, s40 = T$ld_40)) +
    scale_shape_manual(values = c(cL = 22, s30 = 24, s40 = 23), labels = c(cL = T$ld_cL, s30 = T$ld_30, s40 = T$ld_40)) +
    scale_x_continuous(breaks = seq(0.25, 2.0, 0.25), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 140, 20), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0.15, 2.06), ylim = c(-8, 154)) +
    labs(x = T$xd, y = T$yd) +
    theme_nature_open(base_size = 8.1, lang = LANG, device = device) +
    theme(
      legend.position      = c(0.99, 0.99),
      legend.justification = c(1, 1),
      legend.background    = element_rect(fill = alpha("white", 0.90), colour = NA),
      legend.key.height    = unit(8.8, "pt")
    )

  (p_a | p_b) / (p_c | p_d) +
    plot_layout(widths = c(1.06, 1), heights = c(1, 1.02)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(family = "Arial", face = "bold", size = 10.5, colour = PAL$ink))
}

save_nature_fig(
  build_fig5("ragg"),
  stem = T$stem, width_in = 7.205, height_in = 5.95,
  plot_pdf = build_fig5("cairo_pdf")
)
