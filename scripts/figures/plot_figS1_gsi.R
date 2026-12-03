# ==============================================================================
# Supplementary Figure S1 (Nature Minimal Low-Saturation Style — R ggplot2)
# Female Macro Maturity Stage (1-8) vs Gonadosomatic Index (GSI) Verification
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
    stem = "FigS1_Female_GSI_Verification_ZH",
    x = "雌鱼宏观性成熟度分期 (*n* = 4,896)",
    y = "性腺指数 GSI (%)",
    ann = paste0(
      "<span style='color:#111111'><b>数值：各期均长 (cm)</b></span><br>",
      "<span style='color:#5B656E'>1–2 期：未成熟 (中位 GSI 1.0%)</span><br>",
      "<span style='color:#2E7D6B'>3 期：初次成熟跃升</span><br>",
      "<span style='color:#1F4E79'>4–8 期：发育、产卵至恢复期</span>"
    ),
    imm = "未成熟", mat = "性成熟"
  ),
  EN = list(
    stem = "FigS1_Female_GSI_Verification_EN",
    x = "Female macro maturity stage (*n* = 4,896)",
    y = "Gonadosomatic index, GSI (%)",
    ann = paste0(
      "<span style='color:#111111'><b>Values: mean TL (cm)</b></span><br>",
      "<span style='color:#5B656E'>Stages 1–2: immature (median 1.0%)</span><br>",
      "<span style='color:#2E7D6B'>Stage 3: maturation onset</span><br>",
      "<span style='color:#1F4E79'>Stages 4–8: ripening to spent</span>"
    ),
    imm = "Immature", mat = "Mature"
  )
)
T <- TXT[[LANG]]

df_s1_raw <- read.csv(file.path(DATA_DIR, "figS1_gsi_raw.csv"))
df_s1_sum <- read.csv(file.path(DATA_DIR, "figS1_gsi_summary.csv"))

build_figS1 <- function(device = "ragg") {
  FAM <- get_font_family(LANG, device = device)

  df_s1_sum$grp <- ifelse(df_s1_sum$Stage <= 2, "imm", ifelse(df_s1_sum$Stage == 3, "onset", "mat"))
  df_s1_raw$grp <- ifelse(df_s1_raw$Stage <= 2, "imm", ifelse(df_s1_raw$Stage == 3, "onset", "mat"))

  ggplot() +
    annotate("rect", xmin = 0.45, xmax = 2.50, ymin = -Inf, ymax = Inf, fill = "#F4F6F8", alpha = 0.90) +
    geom_vline(xintercept = 2.5, linetype = "dashed", colour = PAL$red, linewidth = 0.62) +
    # Subtle jittered raw points beneath clean IQR bars + white-halos medians
    geom_jitter(
      data = df_s1_raw,
      aes(x = Stage, y = GSI_pct, colour = grp),
      width = 0.16, height = 0, alpha = 0.12, size = 0.65, shape = 16
    ) +
    geom_segment(
      data = df_s1_sum,
      aes(x = Stage, xend = Stage, y = q25, yend = q75, colour = grp),
      linewidth = 2.1, lineend = "round"
    ) +
    geom_point(
      data = df_s1_sum,
      aes(x = Stage, y = median, fill = grp),
      shape = 21, colour = "white", size = 3.2, stroke = 0.60
    ) +
    geom_text(
      data = df_s1_sum,
      aes(x = Stage, y = q75 + 1.4, label = sprintf("%.1f", mean_L)),
      family = "Arial", size = 2.55, colour = PAL$ink, fontface = "bold", vjust = 0
    ) +
    annotate(
      "richtext", x = 2.75, y = 34.5, label = T$ann,
      family = FAM, size = 2.42, hjust = 0, vjust = 1,
      fill = alpha("white", 0.92), label.color = NA, label.padding = unit(c(2, 3, 2, 3), "pt")
    ) +
    scale_colour_manual(values = c(imm = PAL$muted, onset = PAL$green, mat = PAL$blue), guide = "none") +
    scale_fill_manual(values = c(imm = PAL$muted, onset = PAL$green, mat = PAL$blue), guide = "none") +
    scale_x_continuous(breaks = 1:8, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 35, 5), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0.45, 8.55), ylim = c(-0.8, 36.5)) +
    labs(x = T$x, y = T$y) +
    theme_nature_open(base_size = 8.4, lang = LANG, device = device)
}

save_nature_fig(
  build_figS1("ragg"),
  stem = T$stem, width_in = 5.10, height_in = 3.40,
  plot_pdf = build_figS1("cairo_pdf")
)
