# -*- coding: utf-8 -*-
"""
04_gonad_control_space_and_hcr.py
---------------------------------
Reproduces Section 3.3.2, Section 3.3.3, Table 4, Supplementary Table S1 (Group B),
and pressure-slice control metrics for Figure 5 under the unified empirical
maternal gonad hyperallometry benchmark (beta_gonad = 3.890, S = 7,500 draws).

Inputs:
  - data/posteriors/draws_S0_Pooled_Random_standard.csv
  - data/posteriors/draws_S0_Annual_2019_standard.csv
  - data/posteriors/draws_S0_Annual_2019_baranov.csv

Outputs:
  - data/processed/table17_ypr_spr_gonad_control_space.csv
  - data/processed/table18_hcr_gonad_comparison.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
POST_DIR = REPO_ROOT / "data" / "posteriors"
PROC_DIR = REPO_ROOT / "data" / "processed"
PROC_DIR.mkdir(parents=True, exist_ok=True)

BETA_GONAD = 3.890
BETA_GONAD_EXACT = 3.8897504286090983  # Exact Stage 4-6 ANCOVA slope from 03_gonad_allometry_and_gear_control.py
B_WHOLE = 2.855046
LM50_BASE = 25.67
LM95_BASE = 29.13
RECRUIT_CM = 16.5


def eval_ugrid_both(draws_df, c_grid, f_pressures, lm50=LM50_BASE, lm95=LM95_BASE, n_u=180):
    """Exact Section 2.4 u-grid integral from u_r to u_max = -ln(0.005)."""
    n_f, n_d, n_c = len(f_pressures), len(draws_df), len(c_grid)
    ypr_arr = np.empty((n_f, n_d, n_c), dtype=float)
    spr_mass_arr = np.empty((n_f, n_d, n_c), dtype=float)
    spr_gon_arr = np.empty((n_f, n_d, n_c), dtype=float)
    ypr0_arr = np.empty((n_f, n_d), dtype=float)

    s_grid = (np.arange(n_u) + 0.5) / n_u
    u_max = -np.log(0.005)
    b1_m = np.log(19.0) / (lm95 - lm50)

    for first in range(0, n_d, 500):
        last = min(first + 500, n_d)
        part = draws_df.iloc[first:last]
        linf = part["Linf"].to_numpy()[:, None]
        mk = part["MK"].to_numpy()[:, None]
        ralp = part["r_alpha"].to_numpy()[:, None]
        c0 = part["Lc"].to_numpy()[:, None]
        fm_draw = part["FM"].to_numpy()[:, None]

        u_r = -np.log(1.0 - RECRUIT_CM / linf)
        du = (u_max - u_r) / n_u
        u_mat = u_r + (u_max - u_r) * s_grid[None, :]
        l_mat = linf * (1.0 - np.exp(-u_mat))
        mat_ogive = 1.0 / (1.0 + np.exp(-b1_m * (l_mat - lm50)))

        w_mass = np.power(l_mat, B_WHOLE)
        w_gon = np.power(l_mat, BETA_GONAD)
        p0 = np.exp(-mk * (u_mat - u_r))
        e0_mass = np.sum(mat_ogive * p0 * w_mass * du, axis=1)
        e0_gon = np.sum(mat_ogive * p0 * w_gon * du, axis=1)

        sel0 = 1.0 / (1.0 + np.exp(-ralp * (l_mat - c0) / linf))
        cum_s0 = (np.cumsum(sel0, axis=1) - 0.5 * sel0) * du
        for i, fixed_f in enumerate(f_pressures):
            fm_use = fm_draw if fixed_f is None else float(fixed_f)
            pf0 = np.exp(-mk * ((u_mat - u_r) + fm_use * cum_s0))
            ypr0_arr[i, first:last] = np.sum(fm_use * mk * sel0 * pf0 * w_mass * du, axis=1)

        for j, c_val in enumerate(c_grid):
            sel = 1.0 / (1.0 + np.exp(-ralp * (l_mat - float(c_val)) / linf))
            cum_s = (np.cumsum(sel, axis=1) - 0.5 * sel) * du
            for i, fixed_f in enumerate(f_pressures):
                fm_use = fm_draw if fixed_f is None else float(fixed_f)
                pf = np.exp(-mk * ((u_mat - u_r) + fm_use * cum_s))
                ypr_arr[i, first:last, j] = np.sum(fm_use * mk * sel * pf * w_mass * du, axis=1)
                spr_mass_arr[i, first:last, j] = np.sum(mat_ogive * pf * w_mass * du, axis=1) / e0_mass
                spr_gon_arr[i, first:last, j] = np.sum(mat_ogive * pf * w_gon * du, axis=1) / e0_gon

    return ypr_arr, ypr0_arr, spr_mass_arr, spr_gon_arr


def eval_hcr_row(dr, group, strategy, target_fm_disp, target_lc_disp, f1, c1, f0, c0, lm50=LM50_BASE, lm95=LM95_BASE, n_u=180):
    """Evaluate one HCR strategy relative to its initial state across S = 7,500 draws."""
    linf = dr["Linf"].to_numpy()[:, None]
    mk = dr["MK"].to_numpy()[:, None]
    ralp = dr["r_alpha"].to_numpy()[:, None]
    b1_m = np.log(19.0) / (lm95 - lm50)

    s_grid = (np.arange(n_u) + 0.5) / n_u
    u_r = -np.log(1.0 - RECRUIT_CM / linf)
    u_max = -np.log(0.005)
    du = (u_max - u_r) / n_u
    u_mat = u_r + (u_max - u_r) * s_grid[None, :]
    l_mat = linf * (1.0 - np.exp(-u_mat))
    mat = 1.0 / (1.0 + np.exp(-b1_m * (l_mat - lm50)))

    p0 = np.exp(-mk * (u_mat - u_r))
    wm = l_mat ** B_WHOLE
    wg = l_mat ** BETA_GONAD_EXACT
    e0m = np.sum(mat * p0 * wm * du, axis=1)
    e0g = np.sum(mat * p0 * wg * du, axis=1)

    def run_state(f_in, c_in):
        f_arr = np.full((len(dr), 1), float(f_in)) if np.isscalar(f_in) else np.asarray(f_in, dtype=float)[:, None]
        c_arr = dr["Lc"].to_numpy()[:, None] if c_in is None else np.full((len(dr), 1), float(c_in))
        sel = 1.0 / (1.0 + np.exp(-ralp * (l_mat - c_arr) / linf))
        cum_s = (np.cumsum(sel, axis=1) - 0.5 * sel) * du
        pf = np.exp(-mk * ((u_mat - u_r) + f_arr * cum_s))
        ypr = np.sum(f_arr * mk * sel * pf * wm * du, axis=1)
        spr_m = np.sum(mat * pf * wm * du, axis=1) / e0m
        spr_g = np.sum(mat * pf * wg * du, axis=1) / e0g
        eff = ypr / f_arr[:, 0]
        return ypr, eff, spr_m, spr_g

    y0, e0, _, _ = run_state(f0, c0)
    y1, e1, sm, sg = run_state(f1, c1)
    dy = 100.0 * (y1 / y0 - 1.0)
    de = 100.0 * (e1 / e0 - 1.0)
    return {
        "group": group,
        "strategy": strategy,
        "target_FM": target_fm_disp,
        "target_Lc": target_lc_disp,
        "dYPR_mean": round(float(dy.mean()), 1),
        "dYPR_lo": round(float(np.quantile(dy, 0.025)), 1),
        "dYPR_hi": round(float(np.quantile(dy, 0.975)), 1),
        "dEff_mean": round(float(de.mean()), 1),
        "SPR_gonad_mean": round(float(sg.mean()), 3),
        "SPR_gonad_lo": round(float(np.quantile(sg, 0.025)), 3),
        "SPR_gonad_hi": round(float(np.quantile(sg, 0.975)), 3),
        "Pr40_gonad": round(float((sg >= 0.40).mean() * 100.0), 1),
        "SPR_mass_mean": round(float(sm.mean()), 3),
        "Pr40_mass": round(float((sm >= 0.40).mean() * 100.0), 1),
    }


def main():
    dr_s0 = pd.read_csv(POST_DIR / "draws_S0_Pooled_Random_standard.csv")
    dr_19_std = pd.read_csv(POST_DIR / "draws_S0_Annual_2019_standard.csv")
    dr_19_bar = pd.read_csv(POST_DIR / "draws_S0_Annual_2019_baranov.csv")

    # 1. Gonad-based 2D control space pressure slices (Table 17 / Figure 5d)
    fm_grid = np.array([0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.95, 1.00, 1.15, 1.25, 1.40, 1.50, 1.75, 2.00])
    c_2d = np.arange(17.0, 36.01, 1.0)
    ypr_2d, ypr0_2d, sm_2d, sg_2d = eval_ugrid_both(dr_s0, c_2d, list(fm_grid))

    rows_ctrl = []
    for i, f_val in enumerate(fm_grid):
        q_mat = ypr_2d[i] / ypr0_2d[i][:, None]
        q_mean = q_mat.mean(axis=0)
        pr40_g = np.mean(sg_2d[i] >= 0.40, axis=0)
        pr30_g = np.mean(sg_2d[i] >= 0.30, axis=0)
        pr40_m = np.mean(sm_2d[i] >= 0.40, axis=0)

        c_l_raw = float(
            np.median(
                dr_s0["Linf"].to_numpy()
                * (2.0 + 3.0 * f_val)
                / ((1.0 + f_val) * (3.0 + dr_s0["MK"].to_numpy()))
            )
        )
        idx_cl = int(np.argmin(np.abs(c_2d - c_l_raw)))
        feas40 = np.flatnonzero(pr40_g >= 0.95)
        idx_40 = int(feas40[np.argmax(q_mean[feas40])])
        feas30 = np.flatnonzero(pr30_g >= 0.95)
        idx_30 = int(feas30[np.argmax(q_mean[feas30])])
        feas40_m = np.flatnonzero(pr40_m >= 0.95)
        idx_40m = int(feas40_m[np.argmax(q_mean[feas40_m])])

        g40_draws = 100.0 * (q_mat[:, idx_40] - 1.0)
        g40_lo, g40_hi = np.quantile(g40_draws, [0.025, 0.975])
        rows_ctrl.append(
            {
                "FM": round(float(f_val), 2),
                "cL_raw_cm": round(c_l_raw, 2),
                "c_opt_SPR40_gonad_cm": round(float(c_2d[idx_40]), 1),
                "c_opt_SPR40_mass_cm": round(float(c_2d[idx_40m]), 1),
                "c_opt_SPR30_gonad_cm": round(float(c_2d[idx_30]), 1),
                "gain_cL_pct": round(float(100.0 * (q_mat[:, idx_cl].mean() - 1.0)), 2),
                "gain_SPR30_gonad_pct": round(float(100.0 * (q_mat[:, idx_30].mean() - 1.0)), 2),
                "gain_SPR40_gonad_pct": round(float(g40_draws.mean()), 2),
                "gain_SPR40_gonad_lo": round(float(g40_lo), 2),
                "gain_SPR40_gonad_hi": round(float(g40_hi), 2),
                "SPR_gonad_at_cL": round(float(sg_2d[i, :, idx_cl].mean()), 3),
                "Pr40_gonad_at_cL": round(float(100.0 * pr40_g[idx_cl]), 1),
                "SPR_gonad_at_c40": round(float(sg_2d[i, :, idx_40].mean()), 3),
                "Pr40_gonad_at_c40": round(float(100.0 * pr40_g[idx_40]), 1),
            }
        )
    pd.DataFrame(rows_ctrl).to_csv(PROC_DIR / "table17_ypr_spr_gonad_control_space.csv", index=False)

    # 2. Table 4 + Supplementary Table S1 (Group B) unified HCR evaluation (25 rows)
    fm19_std = dr_19_std["FM"].to_numpy()
    fm19_bar = dr_19_bar["FM"].to_numpy()

    hcr_rows = [
        # Group A: Deterministic 2019 peak state (F/M = 0.95, L_c = 28.81 cm)
        eval_hcr_row(dr_s0, "A_Fixed2019", "维持现状", "0.95", 28.8, 0.95, 28.81, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "单减 20% 捕捞强度", "0.76", 28.8, 0.95 * 0.8, 28.81, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "单减 30% 捕捞强度", "0.67", 28.8, 0.95 * 0.7, 28.81, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "放宽至传统 Lc,opt", "0.95", 22.0, 0.95, 22.0, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "单设安全规格 (26 cm)", "0.95", 26.0, 0.95, 26.0, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "单设安全规格 (27 cm)", "0.95", 27.0, 0.95, 27.0, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "协同双控 (-20% F + 26 cm)", "0.76", 26.0, 0.95 * 0.8, 26.0, 0.95, 28.81),
        eval_hcr_row(dr_s0, "A_Fixed2019", "协同双控 (-20% F + 27 cm)", "0.76", 27.0, 0.95 * 0.8, 27.0, 0.95, 28.81),
        # Group B: Full 2019 standard LBB posterior uncertainty (S = 7,500)
        eval_hcr_row(dr_19_std, "B_Post2019", "标准后验：维持现状", "0.949", 28.8, fm19_std, None, fm19_std, None),
        eval_hcr_row(dr_19_std, "B_Post2019", "标准后验：协同双控 (26 cm)", "0.760", 26.0, fm19_std * 0.8, 26.0, fm19_std, None),
        eval_hcr_row(dr_19_std, "B_Post2019", "标准后验：协同双控 (27 cm)", "0.760", 27.0, fm19_std * 0.8, 27.0, fm19_std, None),
        eval_hcr_row(dr_19_std, "B_Post2019", "标准后验：协同双控 (28 cm)", "0.760", 28.0, fm19_std * 0.8, 28.0, fm19_std, None),
        eval_hcr_row(dr_19_std, "B_Post2019", "标准后验：协同双控 (29 cm)", "0.760", 29.0, fm19_std * 0.8, 29.0, fm19_std, None),
        # Group C: Heavy overfishing (F/M = 1.50, L_c = 24.0 cm) + Late maturity (+1 cm)
        eval_hcr_row(dr_s0, "C_Heavy", "重度过捕现状", "1.50", 24.0, 1.50, 24.0, 1.50, 24.0),
        eval_hcr_row(dr_s0, "C_Heavy", "单减 20% 捕捞强度", "1.20", 24.0, 1.20, 24.0, 1.50, 24.0),
        eval_hcr_row(dr_s0, "C_Heavy", "单提规格至 27 cm", "1.50", 27.0, 1.50, 27.0, 1.50, 24.0),
        eval_hcr_row(dr_s0, "C_Heavy", "协同双控 (-20% F + 28 cm)", "1.20", 28.0, 1.20, 28.0, 1.50, 24.0),
        eval_hcr_row(dr_s0, "C_Heavy", "协同双控 (-20% F + 29 cm)", "1.20", 29.0, 1.20, 29.0, 1.50, 24.0),
        eval_hcr_row(dr_s0, "C_LateMat", "晚熟+1cm 双控 (-20% F + 28 cm)", "1.20", 28.0, 1.20, 28.0, 1.50, 24.0, lm50=26.67, lm95=30.13),
        eval_hcr_row(dr_s0, "C_LateMat", "晚熟+1cm 双控 (-20% F + 29 cm)", "1.20", 29.0, 1.20, 29.0, 1.50, 24.0, lm50=26.67, lm95=30.13),
        eval_hcr_row(dr_s0, "C_LateMat", "晚熟+1cm 双控 (-20% F + 30 cm)", "1.20", 30.0, 1.20, 30.0, 1.50, 24.0, lm50=26.67, lm95=30.13),
        # Supplementary Table S1 Group B: 2019 LBB-Baranov posterior sensitivity
        eval_hcr_row(dr_19_bar, "SI_Baranov2019", "Baranov 后验：维持现状", "1.404", 28.5, fm19_bar, None, fm19_bar, None),
        eval_hcr_row(dr_19_bar, "SI_Baranov2019", "Baranov 后验：协同双控 (28 cm)", "1.123", 28.0, fm19_bar * 0.8, 28.0, fm19_bar, None),
        eval_hcr_row(dr_19_bar, "SI_Baranov2019", "Baranov 后验：协同双控 (29 cm)", "1.123", 29.0, fm19_bar * 0.8, 29.0, fm19_bar, None),
        eval_hcr_row(dr_19_bar, "SI_Baranov2019", "Baranov 后验：协同双控 (30 cm)", "1.123", 30.0, fm19_bar * 0.8, 30.0, fm19_bar, None),
    ]
    pd.DataFrame(hcr_rows).to_csv(PROC_DIR / "table18_hcr_gonad_comparison.csv", index=False)
    print("[SUCCESS] 04_gonad_control_space_and_hcr.py finished.")


if __name__ == "__main__":
    main()
