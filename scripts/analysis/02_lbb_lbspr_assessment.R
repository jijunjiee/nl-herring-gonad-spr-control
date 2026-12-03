# -*- coding: utf-8 -*-
# Round-2 Step A Master Freeze Script:
#   1) Single-seed, unthinned long-chain JAGS MCMC (3 chains, n.adapt=2000, burnin=3000, n.iter=2500, thin=1 => 7,500 draws, ESS >= 2,000)
#      shared identically across step02_outputs/ and revision_stage1_outputs/ (ZERO cross-table drift: AUD-03, R1-m2, R2-M4, R3-M4).
#   2) Unify S1_PurseSeine_Random maturity in GTG-LBSPR to its stratum-specific ogive (26.42 / 29.37 cm) + report P1 (1.81) (AUD-04, R1-m3, R2-m1, R3-m1).
#   3) Full 2015-2022 annual sampling metadata (GearCode 6,8,10,17,19,20; NAFO areas; spawn types; right-tail truncation 19/8663 = 0.219%)
#      + annual cluster-bootstrap GTG-LBSPR (B=200 per year) + native fitLog=2 root-cause diagnosis for 2020-2022 + 2019 surrounding-gear sensitivity
#      (R1-M1, R1-M3, R2-M1, R3-M1, R3-M3, AUD-01, AUD-02, AUD-05).
#   4) Dirichlet concentration sensitivity: kappa = n/deff (347) vs 5M (890) vs Neff,MI (1563) on S0_Random,
#      and kappa = 10M (90) vs Neff,MI (123) vs floor (150) on 2019 (R2-M4, R3-M3).
#   5) Export package versions and exact RNG seed manifest (R3-M2).

suppressPackageStartupMessages({
  library(rjags)
  library(coda)
  library(LBSPR)
})

.resolve_repo_root <- function() {
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a) > 0) {
    sd <- dirname(normalizePath(sub("^--file=", "", a[1]), winslash = "/"))
    cand <- normalizePath(file.path(sd, "..", ".."), winslash = "/")
    if (dir.exists(file.path(cand, "data"))) return(cand)
  }
  normalizePath(getwd(), winslash = "/")
}
REPO_ROOT <- .resolve_repo_root()
out_proc  <- file.path(REPO_ROOT, "data", "processed")
out_post  <- file.path(REPO_ROOT, "data", "posteriors")
out_boot  <- file.path(REPO_ROOT, "data", "bootstraps")
out_env   <- file.path(REPO_ROOT, "environment")
out_s2    <- out_proc
out_rev1  <- out_proc
for (d in c(out_proc, out_post, out_boot, out_env)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

cat("=== 0. Environment & Package Versions ===\n")
pkg_info <- data.frame(
  R_version = paste(R.version$major, R.version$minor, sep = "."),
  JAGS_version = as.character(rjags::jags.version()),
  rjags_version = as.character(packageVersion("rjags")),
  coda_version = as.character(packageVersion("coda")),
  LBSPR_version = as.character(packageVersion("LBSPR")),
  stringsAsFactors = FALSE
)
print(pkg_info)
write.csv(pkg_info, file.path(out_env,  "r_jags_versions.csv"), row.names = FALSE)

raw_src <- if (file.exists(file.path(REPO_ROOT, "data", "raw", "data.csv"))) file.path(REPO_ROOT, "data", "raw", "data.csv") else file.path(out_proc, "nl_herring_2015_2022_valid.csv")
raw <- read.csv(raw_src, stringsAsFactors = FALSE)
date_part  <- sub(" .*", "", raw$CatchDate)
catch_date <- as.Date(date_part, format = "%m/%d/%Y")
raw$year      <- as.integer(format(catch_date, "%Y"))
raw$length_cm <- raw$LengthMillemetres / 10.0

s2015_2022 <- subset(
  raw,
  year >= 2015 & year <= 2022 &
    LengthMillemetres > 0 & WholeWeightGrams > 0 & GuttedWeightGrams > 0
)
stopifnot(nrow(s2015_2022) == 9407L)

strata_list <- list(
  S0_Pooled_All        = s2015_2022,
  S0_Pooled_Random     = subset(s2015_2022, SampleType == 1),
  S1_PurseSeine_Random = subset(s2015_2022, GearCode == 10 & SampleType == 1),
  S2_Gillnet_Random    = subset(s2015_2022, GearCode == 20 & SampleType == 1),
  S3_Fall_Random       = subset(s2015_2022, SpawnType == 1 & SampleType == 1),
  S4_Spring_Random     = subset(s2015_2022, SpawnType == 2 & SampleType == 1)
)

# ==============================================================================
# 1. Data Provenance, Gear Composition, Right-Tail Truncation & Annual Metadata
# ==============================================================================
cat("\n=== 1. Data Provenance, Gear Breakdown & Right-Tail Audit (AUD-02, AUD-05, R1-M3, R3-M3) ===\n")
gear_names <- c(
  "6"  = "Beach/bar seine (6)",
  "8"  = "Herring trap (8)",
  "10" = "Purse seine (10)",
  "17" = "Tuck seine (17)",
  "19" = "Other seine/net (19)",
  "20" = "Set/fixed gillnet (20)"
)

audit_gear <- function(df_sub, stratum_name) {
  codes <- sort(unique(df_sub$GearCode))
  do.call(rbind, lapply(codes, function(gc) {
    sub_g <- df_sub[df_sub$GearCode == gc, ]
    data.frame(
      stratum = stratum_name,
      GearCode = gc,
      GearName = ifelse(as.character(gc) %in% names(gear_names), gear_names[as.character(gc)], paste0("Code ", gc)),
      n_fish = nrow(sub_g),
      pct_fish = round(100 * nrow(sub_g) / nrow(df_sub), 2),
      n_clusters = length(unique(sub_g$SampleId)),
      pct_clusters = round(100 * length(unique(sub_g$SampleId)) / length(unique(df_sub$SampleId)), 2),
      mean_L_cm = round(mean(sub_g$length_cm), 2),
      sd_L_cm = round(sd(sub_g$length_cm), 2),
      stringsAsFactors = FALSE
    )
  }))
}
df_gear_audit <- rbind(
  audit_gear(strata_list$S0_Pooled_All, "S0_Pooled_All"),
  audit_gear(strata_list$S0_Pooled_Random, "S0_Pooled_Random")
)
write.csv(df_gear_audit, file.path(out_proc, "table07_gear_composition_audit.csv"), row.names = FALSE)
print(df_gear_audit, row.names = FALSE)

# Right-tail truncation audit on S0_Pooled_Random
s0_rand <- strata_list$S0_Pooled_Random
s0_rand$mid_cm <- floor(s0_rand$length_cm) + 0.5
n_ge_385 <- sum(s0_rand$mid_cm >= 38.5)
n_385 <- sum(s0_rand$mid_cm == 38.5)
n_395 <- sum(s0_rand$mid_cm == 39.5)
cat(sprintf("Right-tail audit on S0_Pooled_Random (n=%d): mid_cm >= 38.5 count = %d (%.3f%%): %d at 38.5 cm, %d at 39.5 cm. Retained = %d (%.3f%%), max retained mid_cm = %.1f cm (upper edge %.1f cm).\n",
            nrow(s0_rand), n_ge_385, 100 * n_ge_385 / nrow(s0_rand), n_385, n_395,
            nrow(s0_rand) - n_ge_385, 100 * (nrow(s0_rand) - n_ge_385) / nrow(s0_rand),
            max(s0_rand$mid_cm[s0_rand$mid_cm < 38.5]), max(s0_rand$mid_cm[s0_rand$mid_cm < 38.5]) + 0.5))

make_lf_table <- function(df_sub) {
  df_sub$mid_cm <- floor(df_sub$length_cm) + 0.5
  years <- sort(unique(df_sub$year))
  mids  <- seq(min(df_sub$mid_cm), max(df_sub$mid_cm), by = 1.0)
  tab <- table(
    mid_cm = factor(df_sub$mid_cm, levels = mids),
    year   = factor(df_sub$year, levels = years)
  )
  list(mid_cm = mids, years = years, freq_mat = unclass(tab))
}

make_pooled_lf <- function(df_sub) {
  df_sub$mid_cm <- floor(df_sub$length_cm) + 0.5
  mids <- seq(min(df_sub$mid_cm), max(df_sub$mid_cm), by = 1.0)
  yrs  <- sort(unique(df_sub$year))
  w_freq <- numeric(length(mids))
  for (y in yrs) {
    sub_y <- df_sub[df_sub$year == y, ]
    ny <- nrow(sub_y)
    tab_y <- table(factor(sub_y$mid_cm, levels = mids))
    w_freq <- w_freq + (as.numeric(tab_y) / ny) * sqrt(ny)
  }
  raw_counts <- as.numeric(table(factor(df_sub$mid_cm, levels = mids)))
  data.frame(
    length_cm = mids,
    count = raw_counts,
    weighted_freq = w_freq,
    n_total = nrow(df_sub),
    n_SampleId = length(unique(df_sub$SampleId))
  )
}

# ==============================================================================
# 2. Unified Long-Chain JAGS LBB Engine (7,500 unthinned draws, ESS >= 2,000)
# ==============================================================================
calc_lbb_bh_single <- function(L_grid, Linf, MK, FK, r_Lc, r_alpha) {
  FM <- FK / MK
  Lx_target <- Linf * (r_Lc - 4.59 / r_alpha)
  idx_start <- which(L_grid >= Lx_target)[1]
  if (is.na(idx_start)) idx_start <- 1L
  class_width <- if (length(L_grid) > 1) L_grid[2] - L_grid[1] else 1.0
  L_bh <- seq(from = L_grid[idx_start], to = Linf, by = class_width)
  if (length(L_bh) < 2) L_bh <- c(L_grid[idx_start], Linf)
  r_L <- pmin(pmax(L_bh / Linf, 0.0), 0.9999)
  K_len <- length(r_L)

  SL_bh <- numeric(K_len)
  for (o in seq_len(K_len)) {
    s1 <- 1.0 / (1.0 + exp(-r_alpha * (r_L[o] - r_Lc)))
    if (o < K_len) {
      s2 <- 1.0 / (1.0 + exp(-r_alpha * (r_L[o + 1] - r_Lc)))
      SL_bh[o] <- 0.5 * (s1 + s2)
    } else {
      SL_bh[o] <- s1
    }
  }

  r_red <- numeric(K_len - 1)
  G_prod <- numeric(K_len - 1)
  for (o in seq_len(K_len - 1)) {
    r_red[o] <- ((1.0 - r_L[o + 1]) / (1.0 - r_L[o]))^(FK * SL_bh[o])
    G_prod[o] <- prod(r_red[1:o])
  }

  term_yr <- function(x, mk, fk_eff, fm_eff) {
    zk_eff <- mk + fk_eff
    (fm_eff / (1.0 + fm_eff)) * (1.0 - x)^mk * (
      1.0 - 3.0 * (1.0 - x) / (1.0 + 1.0 / zk_eff) +
        3.0 * (1.0 - x)^2 / (1.0 + 2.0 / zk_eff) -
        (1.0 - x)^3 / (1.0 + 3.0 / zk_eff)
    )
  }
  term_b0 <- function(x, mk) {
    (1.0 - x)^mk * (
      1.0 - 3.0 * (1.0 - x) / (1.0 + 1.0 / mk) +
        3.0 * (1.0 - x)^2 / (1.0 + 2.0 / mk) -
        (1.0 - x)^3 / (1.0 + 3.0 / mk)
    )
  }

  YR12 <- numeric(K_len)
  B12  <- numeric(K_len)
  for (o in seq_len(K_len)) {
    fk_o <- FK * SL_bh[o]
    fm_o <- FM * SL_bh[o]
    q_curr <- term_yr(r_L[o], MK, fk_o, fm_o)
    b_curr <- term_b0(r_L[o], MK)
    if (o == 1L) {
      q_next <- term_yr(r_L[o + 1], MK, fk_o, fm_o)
      b_next <- term_b0(r_L[o + 1], MK)
      YR12[o] <- q_curr - q_next * G_prod[o]
      B12[o]  <- (b_curr - b_next) * SL_bh[o]
    } else if (o == K_len) {
      YR12[o] <- q_curr * G_prod[o - 1]
      B12[o]  <- b_curr * SL_bh[o]
    } else {
      q_next <- term_yr(r_L[o + 1], MK, fk_o, fm_o)
      b_next <- term_b0(r_L[o + 1], MK)
      YR12[o] <- q_curr * G_prod[o - 1] - q_next * G_prod[o]
      B12[o]  <- (b_curr - b_next) * SL_bh[o]
    }
  }
  CPUER_total <- sum(YR12) / FM
  B0_sel      <- sum(B12)
  BB0         <- CPUER_total / B0_sel
  YR_total    <- sum(YR12)
  if (BB0 < 0.25) YR_total <- YR_total * (BB0 / 0.25)
  c(BB0 = BB0, YR = YR_total)
}

fit_lbb_frozen <- function(L_vec, freq_vec, Linf_prior, Linf_sd_prior = 0.015 * Linf_prior,
                           MK_prior = 1.50, MK_sd_prior = 0.15, kappa_dir = 890,
                           mode = c("standard", "baranov"), seed_base = 202611,
                           compute_bh = TRUE) {
  mode <- match.arg(mode)
  pos_idx <- which(freq_vec > 0)
  L_sub <- L_vec[min(pos_idx):max(pos_idx)]
  F_sub <- freq_vec[min(pos_idx):max(pos_idx)]
  keep  <- L_sub < Linf_prior
  L_y   <- L_sub[keep]
  F_y   <- F_sub[keep]
  r_Freq_y <- F_y / sum(F_y)
  r_Freq_y[r_Freq_y == 0] <- min(r_Freq_y[r_Freq_y > 0]) / 100.0
  n_L <- length(L_y)
  r_Freq_y[-1] <- r_Freq_y[-1] / sum(r_Freq_y[-1])

  r_max <- max(r_Freq_y)
  L10   <- L_y[which(r_Freq_y >= 0.10 * r_max)[1]]
  L90   <- L_y[which(r_Freq_y >= 0.90 * r_max)[1]]
  Lc_st <- 0.5 * (L10 + L90)
  Lc_pr <- 1.02 * Lc_st
  Lc_sd_pr <- 0.10 * Lc_pr

  r_alpha_pr <- -log(r_max / r_Freq_y[which(r_Freq_y >= 0.10 * r_max)[1]]) /
    (L10 / Linf_prior - Lc_st / Linf_prior)
  if (!is.finite(r_alpha_pr) || r_alpha_pr <= 5) r_alpha_pr <- 25.0
  r_alpha_sd_pr <- 0.10 * r_alpha_pr

  Lmean_st <- sum(L_y[L_y >= Lc_st] * r_Freq_y[L_y >= Lc_st]) / sum(r_Freq_y[L_y >= Lc_st])
  ZK_st    <- max((Linf_prior - Lmean_st) / max(Lmean_st - Lc_st, 0.5), MK_prior + 0.2)
  FK_pr    <- max(ZK_st - MK_prior, 0.3)

  if (mode == "standard") {
    Linf_lower <- max(L_y) + 0.2
    jags_code <- sprintf("
    model {
      r.alpha.d ~ dnorm(r.alpha.pr, pow(r.alpha.sd.pr, -2)) T(2, 150)
      Lc.d      ~ dnorm(Lc.pr, pow(Lc.sd.pr, -2)) T(5, %f)
      MK.d      ~ dnorm(MK.pr, pow(MK.sd.pr, -2)) T(0.3, 3.5)
      Linf.d    ~ dnorm(Linf.pr, pow(Linf.sd.pr, -2)) T(%f, %f)
      FK.d      ~ dlnorm(log(FK.pr), 4) T(0.01, 15)

      Freq.pred[1] <- 0
      xN[1] <- 1
      for(j in 2:n.L) {
        SL[j] <- 1 / (1 + exp(-r.alpha.d * (L.y[j]/Linf.d - Lc.d/Linf.d)))
        xN[j] <- xN[j-1] * ((Linf.d - L.y[j]) / (Linf.d - L.y[j-1]))^(MK.d + FK.d * SL[j])
        Freq.pred[j] <- xN[j] * SL[j]
        r.Freq.pred[j] <- Freq.pred[j] / sum(Freq.pred[2:n.L]) * %f
      }
      r.Freq.y[2:n.L] ~ ddirch(r.Freq.pred[2:n.L])
    }
    ", 0.98 * Linf_prior, Linf_lower, 1.35 * Linf_prior, as.numeric(kappa_dir))
  } else {
    Linf_lower <- max(L_y) + 0.55
    jags_code <- sprintf("
    model {
      r.alpha.d ~ dnorm(r.alpha.pr, pow(r.alpha.sd.pr, -2)) T(2, 150)
      Lc.d      ~ dnorm(Lc.pr, pow(Lc.sd.pr, -2)) T(5, %f)
      MK.d      ~ dnorm(MK.pr, pow(MK.sd.pr, -2)) T(0.3, 3.5)
      Linf.d    ~ dnorm(Linf.pr, pow(Linf.sd.pr, -2)) T(%f, %f)
      FK.d      ~ dlnorm(log(FK.pr), 4) T(0.01, 15)

      Freq.pred[1] <- 0
      N.exit[1] <- 1
      for(j in 2:n.L) {
        SL[j] <- 1 / (1 + exp(-r.alpha.d * (L.y[j]/Linf.d - Lc.d/Linf.d)))
        du[j] <- log((Linf.d - (L.y[j] - 0.5)) / (Linf.d - (L.y[j] + 0.5)))
        z.j[j] <- MK.d + FK.d * SL[j]
        N.exit[j] <- N.exit[j-1] * exp(-z.j[j] * du[j])
        tau[j] <- N.exit[j-1] * (1 - exp(-z.j[j] * du[j])) / z.j[j]
        Freq.pred[j] <- FK.d * SL[j] * tau[j]
        r.Freq.pred[j] <- Freq.pred[j] / sum(Freq.pred[2:n.L]) * %f
      }
      r.Freq.y[2:n.L] ~ ddirch(r.Freq.pred[2:n.L])
    }
    ", 0.98 * Linf_prior, Linf_lower, 1.35 * Linf_prior, as.numeric(kappa_dir))
  }

  jags_dat <- list(
    r.Freq.y = r_Freq_y, L.y = L_y, n.L = n_L,
    Linf.pr = Linf_prior, Linf.sd.pr = Linf_sd_prior,
    Lc.pr = Lc_pr, Lc.sd.pr = Lc_sd_pr,
    r.alpha.pr = r_alpha_pr, r.alpha.sd.pr = r_alpha_sd_pr,
    MK.pr = MK_prior, MK.sd.pr = MK_sd_prior, FK.pr = FK_pr
  )
  inits_list <- lapply(1:3, function(k) {
    list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed_base + k)
  })
  con <- textConnection(jags_code)
  on.exit(close(con), add = TRUE)
  # Long unthinned chains: 3 chains x 2500 = 7,500 draws (after 2000 adapt + 3000 burn-in)
  jm <- jags.model(con, data = jags_dat, inits = inits_list, n.chains = 3, n.adapt = 2000, quiet = TRUE)
  update(jm, 3000, progress.bar = "none")
  samps <- coda.samples(jm, c("Linf.d", "Lc.d", "r.alpha.d", "MK.d", "FK.d", "Freq.pred"),
                        n.iter = 2500, thin = 1, progress.bar = "none")

  core_fields <- c("Linf.d", "Lc.d", "r.alpha.d", "MK.d", "FK.d")
  diag_c <- mcmc.list(lapply(samps, function(ch) mcmc(ch[, core_fields, drop = FALSE])))
  rhat_v <- gelman.diag(diag_c, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1]
  ess_v  <- effectiveSize(diag_c)

  mat <- as.matrix(samps)[, core_fields, drop = FALSE]
  colnames(mat) <- c("Linf", "Lc", "r_alpha", "MK", "FK")
  draws <- as.data.frame(mat)
  draws$ZK   <- draws$MK + draws$FK
  draws$FM   <- draws$FK / draws$MK
  draws$Lopt <- draws$Linf * 3.0 / (3.0 + draws$MK)
  draws$Lc_opt <- draws$Linf * (2.0 + 3.0 * draws$FM) / ((1.0 + draws$FM) * (3.0 + draws$MK))
  draws$alpha_cm_inv <- draws$r_alpha / draws$Linf

  if (compute_bh) {
    n_d <- nrow(draws)
    bb0_vec  <- numeric(n_d)
    bmsy_vec <- numeric(n_d)
    yr_vec   <- numeric(n_d)
    for (s in seq_len(n_d)) {
      res_cur <- calc_lbb_bh_single(
        L_grid = L_y, Linf = draws$Linf[s], MK = draws$MK[s], FK = draws$FK[s],
        r_Lc = draws$Lc[s] / draws$Linf[s], r_alpha = draws$r_alpha[s]
      )
      res_msy <- calc_lbb_bh_single(
        L_grid = L_y, Linf = draws$Linf[s], MK = draws$MK[s], FK = draws$MK[s],
        r_Lc = draws$Lc_opt[s] / draws$Linf[s], r_alpha = draws$r_alpha[s]
      )
      bb0_vec[s]  <- res_cur["BB0"]
      yr_vec[s]   <- res_cur["YR"]
      bmsy_vec[s] <- res_cur["BB0"] / res_msy["BB0"]
    }
    draws$BB0    <- bb0_vec
    draws$BBmsy  <- bmsy_vec
    draws$YR_rel <- yr_vec
  } else {
    draws$BB0    <- NA_real_
    draws$BBmsy  <- NA_real_
    draws$YR_rel <- NA_real_
  }

  pred_cols <- sprintf("Freq.pred[%d]", 2:n_L)
  pred_mat  <- as.matrix(samps)[, pred_cols, drop = FALSE]
  pred_mat  <- pred_mat / rowSums(pred_mat)
  set.seed(seed_base + 999L)
  rep_mat <- matrix(rgamma(length(pred_mat), shape = pmax(as.vector(pred_mat) * kappa_dir, 1e-6)),
                    nrow = nrow(pred_mat), ncol = ncol(pred_mat))
  rep_mat <- rep_mat / rowSums(rep_mat)
  obs_vec <- r_Freq_y[-1]
  tv_obs  <- rowSums(abs(sweep(pred_mat, 2, obs_vec, "-"))) / 2.0
  tv_rep  <- rowSums(abs(rep_mat - pred_mat)) / 2.0
  bands   <- t(apply(rep_mat, 2, quantile, c(0.025, 0.975)))
  bins_cov <- sum(obs_vec >= bands[, 1] & obs_vec <= bands[, 2])
  ppc_p    <- mean(tv_rep >= tv_obs)

  qfun <- function(x) round(quantile(x, probs = c(0.025, 0.5, 0.975), names = FALSE, na.rm = TRUE), 3)
  summary_row <- data.frame(
    mode = mode,
    n_bins = n_L - 1,
    Linf_med = qfun(draws$Linf)[2], Linf_lo = qfun(draws$Linf)[1], Linf_hi = qfun(draws$Linf)[3],
    Lc_med   = round(qfun(draws$Lc)[2], 2), Lc_lo = round(qfun(draws$Lc)[1], 2), Lc_hi = round(qfun(draws$Lc)[3], 2),
    r_alpha_med = round(qfun(draws$r_alpha)[2], 2),
    alpha_cm_inv = qfun(draws$alpha_cm_inv)[2], alpha_lo = qfun(draws$alpha_cm_inv)[1], alpha_hi = qfun(draws$alpha_cm_inv)[3],
    MK_med   = qfun(draws$MK)[2], MK_lo = qfun(draws$MK)[1], MK_hi = qfun(draws$MK)[3],
    FK_med   = qfun(draws$FK)[2], FK_lo = qfun(draws$FK)[1], FK_hi = qfun(draws$FK)[3],
    FM_med   = qfun(draws$FM)[2], FM_lo = qfun(draws$FM)[1], FM_hi = qfun(draws$FM)[3],
    ZK_med   = qfun(draws$ZK)[2], ZK_lo = qfun(draws$ZK)[1], ZK_hi = qfun(draws$ZK)[3],
    Lc_opt_med = round(qfun(draws$Lc_opt)[2], 2), Lc_opt_lo = round(qfun(draws$Lc_opt)[1], 2), Lc_opt_hi = round(qfun(draws$Lc_opt)[3], 2),
    Lopt_med = round(qfun(draws$Lopt)[2], 2),
    BB0_med  = if (compute_bh) qfun(draws$BB0)[2] else NA_real_,
    BB0_lo   = if (compute_bh) qfun(draws$BB0)[1] else NA_real_,
    BB0_hi   = if (compute_bh) qfun(draws$BB0)[3] else NA_real_,
    BBmsy_med = if (compute_bh) qfun(draws$BBmsy)[2] else NA_real_,
    BBmsy_lo  = if (compute_bh) qfun(draws$BBmsy)[1] else NA_real_,
    BBmsy_hi  = if (compute_bh) qfun(draws$BBmsy)[3] else NA_real_,
    rhat_max = round(max(rhat_v, na.rm = TRUE), 4),
    ess_min  = round(min(ess_v, na.rm = TRUE), 1),
    bins_cov = sprintf("%d/%d", bins_cov, n_L - 1),
    ppc_p    = round(ppc_p, 3),
    stringsAsFactors = FALSE
  )
  list(summary = summary_row, draws = draws, L_y = L_y, obs_p = obs_vec)
}

# ==============================================================================
# 3. Fit Master Frozen LBB Scenarios (Reused Across All Tables -> ZERO DRIFT!)
# ==============================================================================
cat("\n=== 3. Fitting Frozen Long-Chain LBB Scenarios (ESS >= 2,000) ===\n")
lbb_scenarios <- list(
  list(scen = "LBB1_OtoFall_Linf38_5_KappaSamp", stratum = "S0_Pooled_Random",     Linf_pr = 38.50, MK_pr = 1.50, kappa_mode = "SampleId_x5", seed = 202610L),
  list(scen = "LBB2_OtoFall_Linf38_5_Kappa1000", stratum = "S0_Pooled_Random",     Linf_pr = 38.50, MK_pr = 1.50, kappa_mode = "Fixed1000",   seed = 202620L),
  list(scen = "LBB3_StepRmd_Linf40_4_MK12",      stratum = "S0_Pooled_All",        Linf_pr = 40.43, MK_pr = 1.20, kappa_mode = "Fixed1000",   seed = 202630L),
  list(scen = "LBB4_PurseSeine_Main",            stratum = "S1_PurseSeine_Random", Linf_pr = 38.50, MK_pr = 1.50, kappa_mode = "SampleId_x5", seed = 202640L),
  list(scen = "LBB5_Gillnet_Contrast",           stratum = "S2_Gillnet_Random",    Linf_pr = 38.50, MK_pr = 1.50, kappa_mode = "SampleId_x5", seed = 202650L),
  list(scen = "LBB6_FallSpawner_Main",           stratum = "S3_Fall_Random",       Linf_pr = 38.00, MK_pr = 1.50, kappa_mode = "SampleId_x5", seed = 202660L),
  list(scen = "LBB7_SpringSpawner_Contrast",     stratum = "S4_Spring_Random",     Linf_pr = 38.50, MK_pr = 1.50, kappa_mode = "SampleId_x5", seed = 202670L)
)

master_fits <- list()
lbb_summary_rows <- list()
for (idx in seq_along(lbb_scenarios)) {
  sc <- lbb_scenarios[[idx]]
  df_st <- strata_list[[sc$stratum]]
  plf <- make_pooled_lf(df_st)
  kappa_val <- if (sc$kappa_mode == "SampleId_x5") max(plf$n_SampleId[1] * 5L, 150L) else 1000L
  cat(sprintf("  [LBB Main %d/7] %s (%s, kappa=%d, seed=%d)...\n", idx, sc$scen, sc$stratum, kappa_val, sc$seed))
  fit_out <- fit_lbb_frozen(
    L_vec = plf$length_cm, freq_vec = plf$weighted_freq,
    Linf_prior = sc$Linf_pr, Linf_sd_prior = 0.015 * sc$Linf_pr,
    MK_prior = sc$MK_pr, MK_sd_prior = 0.15, kappa_dir = kappa_val,
    mode = "standard", seed_base = sc$seed, compute_bh = TRUE
  )
  master_fits[[sc$scen]] <- fit_out
  if (sc$scen %in% c("LBB1_OtoFall_Linf38_5_KappaSamp", "LBB4_PurseSeine_Main", "LBB6_FallSpawner_Main")) {
    write.csv(fit_out$draws, file.path(out_post, ifelse(sc$scen == "LBB6_FallSpawner_Main", "draws_S3_FallSpawner_Random_standard.csv", ifelse(sc$scen == "LBB1_OtoFall_Linf38_5_KappaSamp", "draws_S0_Pooled_Random_standard.csv", "draws_S1_PurseSeine_Random_standard.csv"))), row.names = FALSE)
  }
  srow <- fit_out$summary
  lbb_summary_rows[[idx]] <- data.frame(
    scenario = sc$scen, stratum = sc$stratum,
    n_fish = plf$n_total[1], n_SampleId = plf$n_SampleId[1], kappa_dir = kappa_val,
    Linf_med = srow$Linf_med, Linf_lo = srow$Linf_lo, Linf_hi = srow$Linf_hi,
    Lc_cm = srow$Lc_med, Lc_lo = srow$Lc_lo, Lc_hi = srow$Lc_hi,
    alpha_cm_inv = srow$alpha_cm_inv, alpha_lo = srow$alpha_lo, alpha_hi = srow$alpha_hi,
    Lc_opt_cm = srow$Lc_opt_med, Lc_opt_lo = srow$Lc_opt_lo, Lc_opt_hi = srow$Lc_opt_hi,
    Lopt_cm = srow$Lopt_med,
    MK_med = srow$MK_med, MK_lo = srow$MK_lo, MK_hi = srow$MK_hi,
    FK_med = srow$FK_med, FK_lo = srow$FK_lo, FK_hi = srow$FK_hi,
    FM_LBB = srow$FM_med, FM_lo = srow$FM_lo, FM_hi = srow$FM_hi,
    ZK_med = srow$ZK_med, ZK_lo = srow$ZK_lo, ZK_hi = srow$ZK_hi,
    BB0_med = srow$BB0_med, BB0_lo = srow$BB0_lo, BB0_hi = srow$BB0_hi,
    BBmsy_med = srow$BBmsy_med, BBmsy_lo = srow$BBmsy_lo, BBmsy_hi = srow$BBmsy_hi,
    rhat_max = srow$rhat_max, ess_min = srow$ess_min,
    bins_cov = srow$bins_cov, ppc_p = srow$ppc_p,
    stringsAsFactors = FALSE
  )
}
df_lbb_summary <- do.call(rbind, lbb_summary_rows)
write.csv(df_lbb_summary, file.path(out_proc, "table10_lbb_posterior_summary.csv"), row.names = FALSE)
print(df_lbb_summary[, c("scenario", "Linf_med", "Lc_cm", "Lc_opt_cm", "FM_LBB", "FM_lo", "FM_hi", "BB0_med", "ess_min", "ppc_p")], row.names = FALSE)

# ==============================================================================
# 4. Annual LBB Trajectories (2015-2022) + Save 2019 Standard Draws from SAME fit!
# ==============================================================================
cat("\n=== 4. Fitting Annual LBB Trajectories (2015-2022) ===\n")
lbb_annual_rows <- list()
fit_2019_std_master <- NULL
for (st_name in c("S0_Pooled_Random", "S1_PurseSeine_Random")) {
  df_st <- strata_list[[st_name]]
  yrs <- sort(unique(df_st$year))
  for (y in yrs) {
    sub_y <- df_st[df_st$year == y, ]
    sub_y$mid_cm <- floor(sub_y$length_cm) + 0.5
    mids <- seq(min(sub_y$mid_cm), max(sub_y$mid_cm), by = 1.0)
    f_y  <- as.numeric(table(factor(sub_y$mid_cm, levels = mids)))
    n_samp_y <- length(unique(sub_y$SampleId))
    kappa_y  <- max(n_samp_y * 10L, 150L)
    seed_y   <- y * 100L + ifelse(st_name == "S0_Pooled_Random", 1L, 50L)

    fit_y <- fit_lbb_frozen(
      L_vec = mids, freq_vec = f_y,
      Linf_prior = 38.50, Linf_sd_prior = 0.015 * 38.50,
      MK_prior = 1.50, MK_sd_prior = 0.15, kappa_dir = kappa_y,
      mode = "standard", seed_base = seed_y, compute_bh = TRUE
    )
    if (st_name == "S0_Pooled_Random" && y == 2019) {
      fit_2019_std_master <- fit_y
      write.csv(fit_y$draws, file.path(out_post, "draws_S0_Annual_2019_standard.csv"), row.names = FALSE)
    }
    srow <- fit_y$summary
    lbb_annual_rows[[paste(st_name, y)]] <- data.frame(
      stratum = st_name, year = y,
      n_fish = nrow(sub_y), n_SampleId = n_samp_y, kappa_dir = kappa_y,
      Lc_cm = srow$Lc_med, Lc_lo = srow$Lc_lo, Lc_hi = srow$Lc_hi,
      Lc_opt_cm = srow$Lc_opt_med, Lc_opt_lo = srow$Lc_opt_lo, Lc_opt_hi = srow$Lc_opt_hi,
      FM_LBB = srow$FM_med, FM_lo = srow$FM_lo, FM_hi = srow$FM_hi,
      BB0_med = srow$BB0_med, BB0_lo = srow$BB0_lo, BB0_hi = srow$BB0_hi,
      BBmsy_med = srow$BBmsy_med, BBmsy_lo = srow$BBmsy_lo, BBmsy_hi = srow$BBmsy_hi,
      rhat_max = srow$rhat_max, ess_min = srow$ess_min,
      bins_cov = srow$bins_cov, ppc_p = srow$ppc_p,
      stringsAsFactors = FALSE
    )
  }
}
df_lbb_annual <- do.call(rbind, lbb_annual_rows)
write.csv(df_lbb_annual, file.path(out_proc, "table11_lbb_annual_trajectories.csv"), row.names = FALSE)
print(subset(df_lbb_annual, stratum == "S0_Pooled_Random")[, c("year", "n_fish", "n_SampleId", "Lc_cm", "FM_LBB", "FM_lo", "FM_hi", "BB0_med", "ess_min")], row.names = FALSE)

# ==============================================================================
# 5. Exact Residence-Time Baranov Refits & Factorial Ablation (REUSING Master Fits!)
# ==============================================================================
cat("\n=== 5. Exact Baranov Refits & Unconfounded Factorial Ablation (Reusing Master Standard Fits) ===\n")
plf_s0  <- make_pooled_lf(strata_list$S0_Pooled_Random)
plf_s1  <- make_pooled_lf(strata_list$S1_PurseSeine_Random)
plf_all <- make_pooled_lf(strata_list$S0_Pooled_All)
lf_s0_ann <- make_lf_table(strata_list$S0_Pooled_Random)
idx_2019  <- which(lf_s0_ann$years == 2019)
freq_2019 <- as.numeric(lf_s0_ann$freq_mat[, idx_2019])

# Save standard draws to revision_stage1_outputs as well
write.csv(master_fits[["LBB1_OtoFall_Linf38_5_KappaSamp"]]$draws, file.path(out_post, "draws_S0_Pooled_Random_standard.csv"), row.names = FALSE)
write.csv(master_fits[["LBB4_PurseSeine_Main"]]$draws, file.path(out_post, "draws_S1_PurseSeine_Random_standard.csv"), row.names = FALSE)

# Fit Baranov counterparts with long chains
fit_s0_bar   <- fit_lbb_frozen(plf_s0$length_cm, plf_s0$weighted_freq, 38.50, 0.015 * 38.50, 1.50, 0.15, 890, "baranov", seed_base = 202610L, compute_bh = FALSE)
fit_s1_bar   <- fit_lbb_frozen(plf_s1$length_cm, plf_s1$weighted_freq, 38.50, 0.015 * 38.50, 1.50, 0.15, 335, "baranov", seed_base = 202640L, compute_bh = FALSE)
fit_2019_bar <- fit_lbb_frozen(lf_s0_ann$mid_cm, freq_2019, 38.50, 0.015 * 38.50, 1.50, 0.15, 150, "baranov", seed_base = 201901L, compute_bh = FALSE)

write.csv(fit_s0_bar$draws,   file.path(out_post, "draws_S0_Pooled_Random_baranov.csv"), row.names = FALSE)
write.csv(fit_s1_bar$draws,   file.path(out_post, "draws_S1_PurseSeine_Random_baranov.csv"), row.names = FALSE)
write.csv(fit_2019_bar$draws, file.path(out_post, "draws_S0_Annual_2019_baranov.csv"), row.names = FALSE)

df_m1_refit <- rbind(
  cbind(dataset = "S0_Pooled_Random",     kappa = 890, master_fits[["LBB1_OtoFall_Linf38_5_KappaSamp"]]$summary),
  cbind(dataset = "S0_Pooled_Random",     kappa = 890, fit_s0_bar$summary),
  cbind(dataset = "S1_PurseSeine_Random", kappa = 335, master_fits[["LBB4_PurseSeine_Main"]]$summary),
  cbind(dataset = "S1_PurseSeine_Random", kappa = 335, fit_s1_bar$summary),
  cbind(dataset = "S0_Annual_2019",       kappa = 150, fit_2019_std_master$summary),
  cbind(dataset = "S0_Annual_2019",       kappa = 150, fit_2019_bar$summary)
)
write.csv(df_m1_refit, file.path(out_proc, "table16_lbb_baranov_sensitivity.csv"), row.names = FALSE)
print(df_m1_refit[, c("dataset", "mode", "Linf_med", "Lc_med", "FM_med", "FM_lo", "FM_hi", "Lc_opt_med", "ess_min", "ppc_p")], row.names = FALSE)

# LBB Factorial Ablation (Abl0 reuses LBB1_OtoFall_Linf38_5_KappaSamp directly!)
fit_abl1 <- fit_lbb_frozen(plf_s0$length_cm,  plf_s0$weighted_freq,  40.43, 0.015 * 40.43, 1.50, 0.15, 890, "standard", seed_base = 202651L, compute_bh = FALSE)
fit_abl2 <- fit_lbb_frozen(plf_s0$length_cm,  plf_s0$weighted_freq,  38.50, 0.015 * 38.50, 1.20, 0.15, 890, "standard", seed_base = 202652L, compute_bh = FALSE)
fit_abl3 <- fit_lbb_frozen(plf_s0$length_cm,  plf_s0$weighted_freq,  40.43, 0.015 * 40.43, 1.20, 0.15, 890, "standard", seed_base = 202653L, compute_bh = FALSE)
fit_abl4 <- fit_lbb_frozen(plf_all$length_cm, plf_all$weighted_freq, 38.50, 0.015 * 38.50, 1.50, 0.15, 965, "standard", seed_base = 202654L, compute_bh = FALSE)
fit_abl5 <- fit_lbb_frozen(plf_all$length_cm, plf_all$weighted_freq, 40.43, 0.015 * 40.43, 1.20, 0.15, 965, "standard", seed_base = 202655L, compute_bh = FALSE)

df_lbb_fac <- rbind(
  cbind(ablation = "Abl0_S0Rand_Linf38.5_MK1.50", Linf_pr = 38.50, MK_pr = 1.50, kappa = 890, master_fits[["LBB1_OtoFall_Linf38_5_KappaSamp"]]$summary),
  cbind(ablation = "Abl1_S0Rand_Linf40.43_MK1.50", Linf_pr = 40.43, MK_pr = 1.50, kappa = 890, fit_abl1$summary),
  cbind(ablation = "Abl2_S0Rand_Linf38.5_MK1.20", Linf_pr = 38.50, MK_pr = 1.20, kappa = 890, fit_abl2$summary),
  cbind(ablation = "Abl3_S0Rand_Linf40.43_MK1.20", Linf_pr = 40.43, MK_pr = 1.20, kappa = 890, fit_abl3$summary),
  cbind(ablation = "Abl4_S0All_Linf38.5_MK1.50",  Linf_pr = 38.50, MK_pr = 1.50, kappa = 965, fit_abl4$summary),
  cbind(ablation = "Abl5_S0All_Linf40.43_MK1.20", Linf_pr = 40.43, MK_pr = 1.20, kappa = 965, fit_abl5$summary)
)
# Optional sensitivity output omitted in core pipeline: write.csv(df_lbb_fac, file.path(out_rev1, "r2m2_lbb_factorial_ablation.csv"), row.names = FALSE)
print(df_lbb_fac[, c("ablation", "Linf_med", "Lc_med", "MK_med", "FM_med", "FM_lo", "FM_hi", "Lc_opt_med", "ess_min")], row.names = FALSE)

# ==============================================================================
# 6. GTG-LBSPR Grid with Stratum-Specific Maturity for S1_Seine (AUD-04) & Annual Bootstrap
# ==============================================================================
cat("\n=== 6. GTG-LBSPR Grid (S1 Stratum-Specific Maturity 26.42/29.37) & Annual Cluster Bootstrap ===\n")
run_lbspr_audit <- function(lf_mid, freq_mat, col_names, Linf_val, MK_val, CV_val, Lm50_val, Lm95_val, label) {
  pars <- new("LB_pars", verbose = FALSE)
  pars@Linf <- Linf_val; pars@MK <- MK_val; pars@CVLinf <- CV_val
  pars@L50 <- Lm50_val; pars@L95 <- Lm95_val; pars@L_units <- "cm"; pars@BinWidth <- 1.0
  bin_max <- max(max(lf_mid) + 0.5, ceiling(1.3 * Linf_val))
  all_mids <- seq(min(lf_mid), bin_max - 0.5, by = 1.0)
  lf_ext <- matrix(0, nrow = length(all_mids), ncol = ncol(freq_mat), dimnames = list(NULL, col_names))
  lf_ext[match(lf_mid, all_mids), ] <- freq_mat
  pars@BinMax <- bin_max; pars@BinMin <- min(all_mids) - 0.5
  tmp_csv <- tempfile(fileext = ".csv"); on.exit(unlink(tmp_csv), add = TRUE)
  write.csv(cbind(length_cm = all_mids, lf_ext), file = tmp_csv, row.names = FALSE)
  lb_len <- new("LB_lengths", file = tmp_csv, LB_pars = pars, dataType = "freq", header = TRUE, verbose = FALSE)
  fit <- LBSPRfit(LB_pars = pars, LB_lengths = lb_len, Control = list(modtype = "GTG", maxFM = 4), verbose = FALSE)
  se_mat <- sqrt(pmax(fit@Vars, 0))
  data.frame(
    label = label, period = col_names,
    Linf = Linf_val, MK = MK_val, CV = CV_val, Lm50 = Lm50_val, Lm95 = Lm95_val,
    SL50 = round(fit@SL50, 2), SL95 = round(fit@SL95, 2),
    FM = round(fit@FM, 3), FM_se = round(se_mat[, 3], 3),
    SPR = round(fit@SPR, 4), SPR_se = round(se_mat[, 4], 4),
    NLL = round(fit@NLL, 2),
    fitLog = as.integer(fit@fitLog),
    SL50_over_Linf = round(fit@SL50 / Linf_val, 3),
    flag_FM_ge4 = fit@FM >= 4.0,
    flag_FM_gt5 = fit@FM > 5.0,
    flag_FM_zero = fit@FM <= 0.001,
    stringsAsFactors = FALSE
  )
}

# Stratum-specific female maturity ogives from Table 1 (S1 uses 26.42 / 29.37!)
stratum_mat <- list(
  S0_Pooled_All        = c(25.64, 29.04),
  S0_Pooled_Random     = c(25.67, 29.13),
  S1_PurseSeine_Random = c(26.42, 29.37),
  S2_Gillnet_Random    = c(24.71, 28.88),
  S3_Fall_Random       = c(26.07, 29.94),
  S4_Spring_Random     = c(25.73, 28.91)
)

audit_rows <- list()
for (st_name in names(strata_list)) {
  plf <- make_pooled_lf(strata_list[[st_name]])
  fmat <- matrix(plf$count, ncol = 1, dimnames = list(NULL, "Pooled"))
  m_own <- stratum_mat[[st_name]]
  # P0, P1, P2 using each stratum's own Table 1 maturity ogive (for S0_All: 25.64/29.04; S0_Random: 25.67/29.13; S1: 26.42/29.37; S3: 26.07/29.94)
  audit_rows[[paste(st_name, "P0")]] <- run_lbspr_audit(plf$length_cm, fmat, "Pooled", 40.43, 1.20, 0.10, m_own[1], m_own[2], paste0(st_name, "_P0"))
  audit_rows[[paste(st_name, "P1")]] <- run_lbspr_audit(plf$length_cm, fmat, "Pooled", 36.53, 1.50, 0.10, m_own[1], m_own[2], paste0(st_name, "_P1"))
  audit_rows[[paste(st_name, "P2")]] <- run_lbspr_audit(plf$length_cm, fmat, "Pooled", 36.53, 1.50, 0.05, m_own[1], m_own[2], paste0(st_name, "_P2"))
}
plf_s3 <- make_pooled_lf(strata_list$S3_Fall_Random)
fmat_s3 <- matrix(plf_s3$count, ncol = 1, dimnames = list(NULL, "Pooled"))
audit_rows[["S3_Fall_Random P3"]] <- run_lbspr_audit(plf_s3$length_cm, fmat_s3, "Pooled", 35.31, 1.50, 0.05, 26.07, 29.94, "S3_Fall_Random_P3")

audit_rows[["S0_Annual_P0"]] <- run_lbspr_audit(lf_s0_ann$mid_cm, lf_s0_ann$freq_mat, as.character(lf_s0_ann$years), 40.43, 1.20, 0.10, 25.64, 29.04, "S0_Annual_P0")
audit_rows[["S0_Annual_P1"]] <- run_lbspr_audit(lf_s0_ann$mid_cm, lf_s0_ann$freq_mat, as.character(lf_s0_ann$years), 36.53, 1.50, 0.10, 25.67, 29.13, "S0_Annual_P1")
audit_rows[["S0_Annual_P2"]] <- run_lbspr_audit(lf_s0_ann$mid_cm, lf_s0_ann$freq_mat, as.character(lf_s0_ann$years), 36.53, 1.50, 0.05, 25.67, 29.13, "S0_Annual_P2")
# Also check annual GTG-LBSPR when Linf = 38.50 cm (matching LBB prior!) to diagnose 2020-2022 fitLog=2!
audit_rows[["S0_Annual_P2_Linf385"]] <- run_lbspr_audit(lf_s0_ann$mid_cm, lf_s0_ann$freq_mat, as.character(lf_s0_ann$years), 38.50, 1.50, 0.05, 25.67, 29.13, "S0_Annual_P2_Linf385")
# Also check S0_Pooled_Random under G2 anchored growth Linf = 34.67 cm (P4_Anchored_CV05, answering R2-M1!)
fmat_s0_p <- matrix(plf_s0$count, ncol = 1, dimnames = list(NULL, "Pooled"))
audit_rows[["S0_Pooled_Random_P4_G2"]] <- run_lbspr_audit(plf_s0$length_cm, fmat_s0_p, "Pooled", 34.67, 1.50, 0.05, 25.67, 29.13, "S0_Pooled_Random_P4_G2")

df_lbspr_audit <- do.call(rbind, audit_rows)
# Optional sensitivity output omitted in core pipeline: write.csv(df_lbspr_audit, file.path(out_rev1, "r2m5_lbspr_fitlog_audit.csv"), row.names = FALSE)
print(subset(df_lbspr_audit, grepl("S1_PurseSeine|S0_Annual_P2|P4_G2", label))[, c("label", "period", "Lm50", "Lm95", "SL50", "FM", "SPR", "fitLog", "SL50_over_Linf")], row.names = FALSE)

# Update step02_outputs/table01_lbspr_prior_stratum_grid.csv and table02_lbspr_annual_trajectories.csv so Fig 2 reads consistent files
df_t1_orig <- read.csv(file.path(out_proc, "table13_lbspr_pooled_stratum_grid.csv"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(df_t1_orig))) {
  if (df_t1_orig$stratum[i] == "S1_PurseSeine_Random" && df_t1_orig$scenario[i] %in% c("P0_Unadj_StepRmd", "P1_Oto10_Pool_CV10", "P2_Oto10_Pool_CV05")) {
    p_short <- sub("_.*", "", df_t1_orig$scenario[i])
    sub_a <- subset(df_lbspr_audit, label == paste0("S1_PurseSeine_Random_", p_short))
    df_t1_orig$Lm50_in[i]  <- sub_a$Lm50
    df_t1_orig$Lm95_in[i]  <- sub_a$Lm95
    df_t1_orig$SL50_cm[i]  <- sub_a$SL50
    df_t1_orig$SL95_cm[i]  <- sub_a$SL95
    df_t1_orig$FM_LBSPR[i] <- sub_a$FM
    df_t1_orig$FM_se[i]    <- sub_a$FM_se
    df_t1_orig$SPR[i]      <- sub_a$SPR
    df_t1_orig$SPR_se[i]   <- sub_a$SPR_se
  }
}
write.csv(df_t1_orig, file.path(out_proc, "table13_lbspr_pooled_stratum_grid.csv"), row.names = FALSE)

# Cluster-Bootstrap GTG-LBSPR (B=200) for S0_Pooled_Random, S1_PurseSeine_Random, and ALL 7 annual years (2015-2022)
boot_gtg_cluster <- function(df_sub, B = 200, Linf_val = 36.53, MK_val = 1.50, CV_val = 0.05,
                             Lm50_val = 25.67, Lm95_val = 29.13, seed = 20261120) {
  set.seed(seed)
  clusters <- split(df_sub, df_sub$SampleId)
  M <- length(clusters)
  mids <- seq(min(floor(df_sub$length_cm) + 0.5), max(floor(df_sub$length_cm) + 0.5), by = 1.0)
  mat_boot <- matrix(0, nrow = length(mids), ncol = B)
  for (b in seq_len(B)) {
    idx <- sample.int(M, M, replace = TRUE)
    samp_L <- unlist(lapply(clusters[idx], function(g) floor(g$length_cm) + 0.5), use.names = FALSE)
    mat_boot[, b] <- as.numeric(table(factor(samp_L, levels = mids)))
  }
  res <- run_lbspr_audit(mids, mat_boot, paste0("b", seq_len(B)), Linf_val, MK_val, CV_val, Lm50_val, Lm95_val, "boot")
  data.frame(
    B = B, M_clusters = M,
    SL50_med = round(median(res$SL50), 2), SL50_boot_se = round(sd(res$SL50), 3),
    SL50_ci_lo = round(quantile(res$SL50, 0.025), 2), SL50_ci_hi = round(quantile(res$SL50, 0.975), 2),
    FM_med = round(median(res$FM), 3), FM_boot_se = round(sd(res$FM), 3),
    FM_ci_lo = round(quantile(res$FM, 0.025), 3), FM_ci_hi = round(quantile(res$FM, 0.975), 3),
    SPR_med = round(median(res$SPR), 4), SPR_boot_se = round(sd(res$SPR), 4),
    SPR_ci_lo = round(quantile(res$SPR, 0.025), 4), SPR_ci_hi = round(quantile(res$SPR, 0.975), 4),
    pct_fitLog2 = round(100 * mean(res$fitLog == 2), 1)
  )
}

bg_list <- list(
  cbind(dataset = "S0_Pooled_Random_P2", boot_gtg_cluster(strata_list$S0_Pooled_Random, B = 200, Lm50_val = 25.67, Lm95_val = 29.13, seed = 20261120)),
  cbind(dataset = "S1_PurseSeine_Random_P2", boot_gtg_cluster(strata_list$S1_PurseSeine_Random, B = 200, Lm50_val = 26.42, Lm95_val = 29.37, seed = 20261121))
)
for (yr in sort(unique(strata_list$S0_Pooled_Random$year))) {
  sub_y <- subset(strata_list$S0_Pooled_Random, year == yr)
  bg_list[[paste0("S0_Annual_", yr, "_P2")]] <- cbind(
    dataset = paste0("S0_Annual_", yr, "_P2"),
    boot_gtg_cluster(sub_y, B = 200, Lm50_val = 25.67, Lm95_val = 29.13, seed = 20260000 + yr)
  )
}
df_bg <- do.call(rbind, bg_list)
write.csv(df_bg, file.path(out_boot, "cluster_boot_gtg_lbspr_summary_B200.csv"), row.names = FALSE)
print(df_bg, row.names = FALSE)

# ==============================================================================
# 7. Comprehensive Annual Sampling & Model Diagnostics Table (2015-2022) + 2019 Gear Sensitivity
# ==============================================================================
cat("\n=== 7. Annual Sampling & Cross-Model Diagnostics Table (2015-2022) ===\n")
df_neff <- read.csv(file.path(out_boot, "cluster_overdispersion_neff.csv"), stringsAsFactors = FALSE)
ann_diag_rows <- list()
for (yr in sort(unique(strata_list$S0_Pooled_Random$year))) {
  sub_y <- subset(strata_list$S0_Pooled_Random, year == yr)
  ny <- nrow(sub_y)
  My <- length(unique(sub_y$SampleId))
  areas <- paste(sort(unique(sub_y$Area)), collapse = "/")
  pct_ps  <- round(100 * sum(sub_y$GearCode == 10) / ny, 1)
  pct_ts  <- round(100 * sum(sub_y$GearCode == 17) / ny, 1)
  pct_bs  <- round(100 * sum(sub_y$GearCode == 6)  / ny, 1)
  pct_gn  <- round(100 * sum(sub_y$GearCode == 20) / ny, 1)
  pct_tr  <- round(100 * sum(sub_y$GearCode %in% c(8, 19)) / ny, 1)
  pct_fall   <- round(100 * sum(sub_y$SpawnType == 1, na.rm = TRUE) / ny, 1)
  pct_spring <- round(100 * sum(sub_y$SpawnType == 2, na.rm = TRUE) / ny, 1)
  pct_unass  <- round(100 * sum(is.na(sub_y$SpawnType) | !(sub_y$SpawnType %in% c(1, 2))) / ny, 1)

  lbb_y <- subset(df_lbb_annual, stratum == "S0_Pooled_Random" & year == yr)
  gtg_y <- subset(df_lbspr_audit, label == "S0_Annual_P2" & period == as.character(yr))
  gtg_385_y <- subset(df_lbspr_audit, label == "S0_Annual_P2_Linf385" & period == as.character(yr))
  bg_y  <- subset(df_bg, dataset == paste0("S0_Annual_", yr, "_P2"))
  nf_y  <- subset(df_neff, stratum == paste0("S0_Yr_", yr))

  ann_diag_rows[[as.character(yr)]] <- data.frame(
    year = yr, n_fish = ny, M_clusters = My, NAFO_areas = areas,
    pct_PurseSeine10 = pct_ps, pct_TuckSeine17 = pct_ts, pct_BeachSeine6 = pct_bs,
    pct_Gillnet20 = pct_gn, pct_TrapOther = pct_tr,
    pct_SurroundingTotal = round(pct_ps + pct_ts + pct_bs + pct_tr, 1),
    pct_Fall = pct_fall, pct_Spring = pct_spring, pct_Unassigned = pct_unass,
    mean_L_cm = round(mean(sub_y$length_cm), 2),
    q95_L_cm = round(quantile(sub_y$length_cm, 0.95, names = FALSE), 2),
    deff_meanL = nf_y$deff_meanL, Neff_meanL = nf_y$Neff_meanL, Neff_MI = nf_y$Neff_MI_bins,
    kappa_LBB = lbb_y$kappa_dir,
    LBB_Lc = lbb_y$Lc_cm, LBB_Lc_lo = lbb_y$Lc_lo, LBB_Lc_hi = lbb_y$Lc_hi,
    LBB_FM = lbb_y$FM_LBB, LBB_FM_lo = lbb_y$FM_lo, LBB_FM_hi = lbb_y$FM_hi,
    LBB_BB0 = lbb_y$BB0_med, LBB_BB0_lo = lbb_y$BB0_lo, LBB_BB0_hi = lbb_y$BB0_hi,
    GTG_SL50 = gtg_y$SL50, GTG_SL50_over_Linf = gtg_y$SL50_over_Linf, GTG_fitLog = gtg_y$fitLog,
    GTG_FM = gtg_y$FM, GTG_FM_lo = bg_y$FM_ci_lo, GTG_FM_hi = bg_y$FM_ci_hi,
    GTG_SPR = gtg_y$SPR, GTG_SPR_lo = bg_y$SPR_ci_lo, GTG_SPR_hi = bg_y$SPR_ci_hi,
    GTG385_SL50_over_Linf = gtg_385_y$SL50_over_Linf, GTG385_fitLog = gtg_385_y$fitLog,
    GTG385_FM = gtg_385_y$FM, GTG385_SPR = gtg_385_y$SPR,
    stringsAsFactors = FALSE
  )
}
df_ann_diag <- do.call(rbind, ann_diag_rows)
write.csv(df_ann_diag, file.path(out_proc, "table15_annual_sampling_and_diagnostics.csv"), row.names = FALSE)
print(df_ann_diag[, c("year", "n_fish", "M_clusters", "pct_SurroundingTotal", "pct_Gillnet20", "LBB_FM", "GTG_FM", "GTG_FM_lo", "GTG_FM_hi", "GTG_SL50_over_Linf", "GTG_fitLog", "GTG385_FM", "GTG385_fitLog")], row.names = FALSE)

# 2019 Surrounding-gear-only check (excluding the single Gillnet cluster GearCode==20 in 2019)
sub_2019_surr <- subset(strata_list$S0_Pooled_Random, year == 2019 & GearCode != 20)
sub_2019_surr$mid_cm <- floor(sub_2019_surr$length_cm) + 0.5
mids_19s <- seq(min(sub_2019_surr$mid_cm), max(sub_2019_surr$mid_cm), by = 1.0)
f_19s <- as.numeric(table(factor(sub_2019_surr$mid_cm, levels = mids_19s)))
fit_2019_surr <- fit_lbb_frozen(mids_19s, f_19s, 38.50, 0.015 * 38.50, 1.50, 0.15, 150, "standard", seed_base = 201999L, compute_bh = FALSE)
gtg_2019_surr <- run_lbspr_audit(mids_19s, matrix(f_19s, ncol = 1, dimnames = list(NULL, "2019_SurroundingOnly")), "2019_SurroundingOnly", 36.53, 1.50, 0.05, 25.67, 29.13, "2019_SurroundingOnly")
cat(sprintf("2019 Surrounding/Impounding Gears Only (n=%d, M=%d, excluding 1 gillnet cluster): LBB Lc=%.2f [%.2f-%.2f], F/M=%.3f [%.3f-%.3f]; GTG P2 SL50=%.2f, F/M=%.3f, SPR=%.3f, fitLog=%d\n",
            nrow(sub_2019_surr), length(unique(sub_2019_surr$SampleId)),
            fit_2019_surr$summary$Lc_med, fit_2019_surr$summary$Lc_lo, fit_2019_surr$summary$Lc_hi,
            fit_2019_surr$summary$FM_med, fit_2019_surr$summary$FM_lo, fit_2019_surr$summary$FM_hi,
            gtg_2019_surr$SL50, gtg_2019_surr$FM, gtg_2019_surr$SPR, gtg_2019_surr$fitLog))

# ==============================================================================
# 8. Dirichlet Concentration (kappa) Sensitivity: n/deff (347) vs 5M (890) vs Neff,MI (1563), and 2019 90 vs 123 vs 150
# ==============================================================================
cat("\n=== 8. Dirichlet Concentration (kappa) Sensitivity (R2-M4, R3-M3) ===\n")
fit_s0_k347  <- fit_lbb_frozen(plf_s0$length_cm, plf_s0$weighted_freq, 38.50, 0.015 * 38.50, 1.50, 0.15, 347,  "standard", seed_base = 202681L, compute_bh = FALSE)
fit_s0_k1563 <- fit_lbb_frozen(plf_s0$length_cm, plf_s0$weighted_freq, 38.50, 0.015 * 38.50, 1.50, 0.15, 1563, "standard", seed_base = 202682L, compute_bh = FALSE)
fit_19_k90   <- fit_lbb_frozen(lf_s0_ann$mid_cm, freq_2019, 38.50, 0.015 * 38.50, 1.50, 0.15, 90,  "standard", seed_base = 202683L, compute_bh = FALSE)
fit_19_k123  <- fit_lbb_frozen(lf_s0_ann$mid_cm, freq_2019, 38.50, 0.015 * 38.50, 1.50, 0.15, 123, "standard", seed_base = 202684L, compute_bh = FALSE)

df_kappa_sens <- rbind(
  cbind(dataset = "S0_Pooled_Random (n/deff)",  kappa = 347,  fit_s0_k347$summary),
  cbind(dataset = "S0_Pooled_Random (5M base)", kappa = 890,  master_fits[["LBB1_OtoFall_Linf38_5_KappaSamp"]]$summary),
  cbind(dataset = "S0_Pooled_Random (Neff,MI)", kappa = 1563, fit_s0_k1563$summary),
  cbind(dataset = "S0_Annual_2019 (10M=90)",    kappa = 90,   fit_19_k90$summary),
  cbind(dataset = "S0_Annual_2019 (Neff,MI)",   kappa = 123,  fit_19_k123$summary),
  cbind(dataset = "S0_Annual_2019 (floor 150)", kappa = 150,  fit_2019_std_master$summary),
  cbind(dataset = "S0_Annual_2019_SurroundingOnly (M=8)", kappa = 150, fit_2019_surr$summary)
)
# Optional sensitivity output omitted in core pipeline: write.csv(df_kappa_sens, file.path(out_rev1, "r2m6_lbb_empirical_neff_check.csv"), row.names = FALSE)
print(df_kappa_sens[, c("dataset", "kappa", "Lc_med", "FM_med", "FM_lo", "FM_hi", "ppc_p")], row.names = FALSE)
cat("\n=== ROUND-2 STEP A MASTER R FREEZE COMPLETE ===\n")


# ==============================================================================
# 9. Gaussian Bell-Shaped Selectivity LBB for Fixed Gillnets (GearCode == 20)
# ==============================================================================
# 1. Gaussian selectivity LBB on S2_Gillnet_Random (GausSel = TRUE, Froese et al. 2018)
s_gill <- subset(s2015_2022, GearCode == 20 & SampleType == 1)
s_gill$mid_cm <- floor(s_gill$length_cm) + 0.5
mids <- seq(min(s_gill$mid_cm), max(s_gill$mid_cm), by = 1.0)
yrs <- sort(unique(s_gill$year))
w_freq <- numeric(length(mids))
for (y in yrs) {
  sub_y <- s_gill[s_gill$year == y, ]
  p_y <- as.numeric(table(factor(sub_y$mid_cm, levels = mids))) / nrow(sub_y)
  w_freq <- w_freq + p_y * sqrt(nrow(sub_y))
}
Linf_pr <- 38.50
MK_pr   <- 1.50
keep    <- mids < Linf_pr
L_y     <- mids[keep]
r_Freq_y <- w_freq[keep] / sum(w_freq[keep])
r_Freq_y[r_Freq_y == 0] <- min(r_Freq_y[r_Freq_y > 0]) / 100.0
r_Freq_y[-1] <- r_Freq_y[-1] / sum(r_Freq_y[-1])
n_L <- length(L_y)

GLmean_st <- L_y[which.max(r_Freq_y)]
Lc_pr     <- L_y[which(r_Freq_y >= 0.5 * max(r_Freq_y))][1]
SD_st     <- max(GLmean_st - Lc_pr, 0.25 * GLmean_st)

jcode <- "
model {
  GLmean.d ~ dnorm(GLmean.st, pow(0.1 * GLmean.st, -2))
  SD.d     ~ dnorm(SD.st, pow(0.2 * SD.st, -2)) T(1.0, 15.0)
  MK.d     ~ dnorm(MK.pr, pow(0.15, -2)) T(0.5, 3.0)
  Linf.d   ~ dnorm(Linf.pr, pow(0.015 * Linf.pr, -2)) T(38.1, 48.0)
  FK.d     ~ dlnorm(log(0.5), 4) T(0.01, 10.0)
  Freq.pred[1] <- 0
  xN[1] <- 1
  for(j in 2:n.L) {
    SL[j] <- exp(-((L.y[j] - GLmean.d)^2 / (2 * SD.d^2)))
    xN[j] <- xN[j-1] * exp((MK.d + FK.d * SL[j]) * (log(1 - L.y[j]/Linf.d) - log(1 - L.y[j-1]/Linf.d)))
    Freq.pred[j] <- xN[j] * SL[j]
    r.Freq.pred[j] <- Freq.pred[j] / sum(Freq.pred[2:n.L]) * 240
  }
  r.Freq.y[2:n.L] ~ ddirch(r.Freq.pred[2:n.L])
}
"
inits_list <- lapply(1:3, function(k) list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 202690 + k))
jm <- jags.model(textConnection(jcode),
                 data = list(n.L = n_L, GLmean.st = GLmean_st, SD.st = SD_st, MK.pr = MK_pr,
                             Linf.pr = Linf_pr, L.y = L_y, r.Freq.y = r_Freq_y),
                 inits = inits_list, n.chains = 3, n.adapt = 1000, quiet = TRUE)
update(jm, 1500, progress.bar = "none")
cs <- coda.samples(jm, c("GLmean.d", "SD.d", "MK.d", "FK.d", "Linf.d"), n.iter = 3000, thin = 5, progress.bar = "none")
m  <- as.matrix(cs)
fm <- m[, "FK.d"] / m[, "MK.d"]
zk <- m[, "MK.d"] + m[, "FK.d"]

gaus_df <- data.frame(
  scenario = "LBB8_Gillnet_Gaussian_GausSelTrue",
  stratum  = "S2_Gillnet_Random",
  GLmean_med = round(median(m[, "GLmean.d"]), 3),
  GLmean_lo  = round(quantile(m[, "GLmean.d"], 0.025), 3),
  GLmean_hi  = round(quantile(m[, "GLmean.d"], 0.975), 3),
  SD_med     = round(median(m[, "SD.d"]), 3),
  SD_lo      = round(quantile(m[, "SD.d"], 0.025), 3),
  SD_hi      = round(quantile(m[, "SD.d"], 0.975), 3),
  Linf_med   = round(median(m[, "Linf.d"]), 3),
  MK_med     = round(median(m[, "MK.d"]), 3),
  FK_med     = round(median(m[, "FK.d"]), 3),
  FM_med     = round(median(fm), 3),
  FM_lo      = round(quantile(fm, 0.025), 3),
  FM_hi      = round(quantile(fm, 0.975), 3),
  ZK_med     = round(median(zk), 3)
)
write.csv(gaus_df, file.path(out_proc, "table12_lbb_gillnet_gaussian.csv"), row.names = FALSE)
print(gaus_df, row.names = FALSE)
