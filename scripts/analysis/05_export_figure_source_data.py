# -*- coding: utf-8 -*-
"""
05_export_figure_source_data.py
-------------------------------
Exports ALL 25 frozen Source Data CSVs for Figures 1-6 and Supplementary
Figure S1 into data/figure_source_data/ so the R 4.5.3 ggplot2 figure suite
runs cleanly without re-running MCMC or bootstrap pipelines.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW_CSV = REPO_ROOT / "data" / "raw" / "data.csv"
VALID_CSV = REPO_ROOT / "data" / "processed" / "nl_herring_2015_2022_valid.csv"
PROC_DIR = REPO_ROOT / "data" / "processed"
POST_DIR = REPO_ROOT / "data" / "posteriors"
BOOT_DIR = REPO_ROOT / "data" / "bootstraps"
OUT_DIR = REPO_ROOT / "data" / "figure_source_data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

BETA_GONAD = 3.890
B_WHOLE = 2.855046
LM50_BASE = 25.67
LM95_BASE = 29.13
RECRUIT_CM = 16.5


def eval_ugrid_both(
    draws_df,
    c_grid,
    f_pressures,
    b_whole_vec=None,
    beta_gonad_vec=None,
    lm50_vec=None,
    lm95_vec=None,
    n_u=180,
):
    n_f, n_d, n_c = len(f_pressures), len(draws_df), len(c_grid)
    ypr_arr = np.empty((n_f, n_d, n_c), dtype=float)
    spr_mass_arr = np.empty((n_f, n_d, n_c), dtype=float)
    spr_gon_arr = np.empty((n_f, n_d, n_c), dtype=float)
    ypr0_arr = np.empty((n_f, n_d), dtype=float)

    s_grid = (np.arange(n_u) + 0.5) / n_u
    u_max = -np.log(0.005)
    b_w_all = np.full(n_d, B_WHOLE) if b_whole_vec is None else np.asarray(b_whole_vec, dtype=float)
    b_g_all = np.full(n_d, BETA_GONAD) if beta_gonad_vec is None else np.asarray(beta_gonad_vec, dtype=float)
    lm50_all = np.full(n_d, LM50_BASE) if lm50_vec is None else np.asarray(lm50_vec, dtype=float)
    lm95_all = np.full(n_d, LM95_BASE) if lm95_vec is None else np.asarray(lm95_vec, dtype=float)

    for first in range(0, n_d, 500):
        last = min(first + 500, n_d)
        part = draws_df.iloc[first:last]
        linf = part["Linf"].to_numpy()[:, None]
        mk = part["MK"].to_numpy()[:, None]
        ralp = part["r_alpha"].to_numpy()[:, None]
        c0 = part["Lc"].to_numpy()[:, None]
        fm_draw = part["FM"].to_numpy()[:, None]

        bw = b_w_all[first:last, None]
        bg = b_g_all[first:last, None]
        l50 = lm50_all[first:last, None]
        l95 = lm95_all[first:last, None]
        b1_m = np.log(19.0) / np.maximum(l95 - l50, 0.5)

        u_r = -np.log(1.0 - RECRUIT_CM / linf)
        du = (u_max - u_r) / n_u
        u_mat = u_r + (u_max - u_r) * s_grid[None, :]
        l_mat = linf * (1.0 - np.exp(-u_mat))
        mat_ogive = 1.0 / (1.0 + np.exp(-b1_m * (l_mat - l50)))

        w_mass = np.power(l_mat, bw)
        w_gon = np.power(l_mat, bg)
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


def main():
    src = VALID_CSV if VALID_CSV.exists() else RAW_CSV
    raw = pd.read_csv(src, low_memory=False)
    raw["dt"] = pd.to_datetime(
        raw["CatchDate"].astype(str).str.split(" ").str[0], format="%m/%d/%Y", errors="coerce"
    )
    raw["year"] = raw["dt"].dt.year
    raw["length_cm"] = raw["LengthMillemetres"] / 10.0

    s = raw[
        raw["year"].between(2015, 2022)
        & (raw["LengthMillemetres"] > 0)
        & (raw["WholeWeightGrams"] > 0)
        & (raw["GuttedWeightGrams"] > 0)
    ].copy()

    lw_tab = pd.read_csv(PROC_DIR / "table03_weight_length_models.csv").set_index("stratum")
    mat_tab = pd.read_csv(PROC_DIR / "table05_maturity_ogives.csv")
    boot_lh = pd.read_csv(BOOT_DIR / "cluster_boot_lifehistory_B7500.csv")

    # ---- FIGURE 1 & FIGURE S1 ----
    sr_aged = s[(s["SampleType"] == 1) & (s["Age"].between(1, 10))].copy()
    fall_stats = sr_aged[sr_aged["SpawnType"] == 1].groupby("Age")["length_cm"].agg(count="count", mean="mean", sd="std").reset_index()
    spr_stats = sr_aged[sr_aged["SpawnType"] == 2].groupby("Age")["length_cm"].agg(count="count", mean="mean", sd="std").reset_index()
    fall_stats["component"] = "Fall"
    spr_stats["component"] = "Spring"
    pd.concat([fall_stats, spr_stats], ignore_index=True).to_csv(OUT_DIR / "fig1a_age_length.csv", index=False)

    t_grid = np.linspace(1.0, 10.2, 220)
    vbgf_fn = lambda t, linf, k, t0: linf * (1.0 - np.exp(-k * (t - t0)))
    pd.DataFrame(
        {
            "age": np.concatenate([t_grid, t_grid, t_grid]),
            "length_cm": np.concatenate(
                [vbgf_fn(t_grid, 34.90, 0.293, -1.50), vbgf_fn(t_grid, 33.73, 0.291, -1.50), vbgf_fn(t_grid, 36.53, 0.192, -3.16)]
            ),
            "series": ["Fall"] * len(t_grid) + ["Spring"] * len(t_grid) + ["All"] * len(t_grid),
        }
    ).to_csv(OUT_DIR / "fig1a_vbgf_curves.csv", index=False)

    df_seine = s[(s["GearCode"] == 10) & (s["SampleType"] == 1)][["length_cm", "WholeWeightGrams"]].copy()
    df_gill = s[(s["GearCode"] == 20) & (s["SampleType"] == 1)][["length_cm", "WholeWeightGrams"]].copy()
    df_seine["gear"] = "PurseSeine"
    df_gill["gear"] = "FixedGillnet"
    pd.concat([df_seine, df_gill], ignore_index=True).to_csv(OUT_DIR / "fig1b_scatter.csv", index=False)

    a_seine, b_seine, r2_seine = (
        float(lw_tab.loc["S1_PurseSeine_Random", "a_bias_corrected"]),
        float(lw_tab.loc["S1_PurseSeine_Random", "b"]),
        float(lw_tab.loc["S1_PurseSeine_Random", "r2_log"]),
    )
    a_gill, b_gill, r2_gill = (
        float(lw_tab.loc["S2_Gillnet_Random", "a_bias_corrected"]),
        float(lw_tab.loc["S2_Gillnet_Random", "b"]),
        float(lw_tab.loc["S2_Gillnet_Random", "r2_log"]),
    )
    gill_min = float(df_gill["length_cm"].min())
    l_s = np.linspace(df_seine["length_cm"].min(), df_seine["length_cm"].max(), 200)
    l_g = np.linspace(df_gill["length_cm"].min(), df_gill["length_cm"].max(), 200)
    pd.DataFrame(
        {
            "length_cm": np.concatenate([l_s, l_g]),
            "weight_g": np.concatenate([a_seine * (l_s ** b_seine), a_gill * (l_g ** b_gill)]),
            "gear": ["PurseSeine"] * len(l_s) + ["FixedGillnet"] * len(l_g),
        }
    ).to_csv(OUT_DIR / "fig1b_curves.csv", index=False)
    pd.DataFrame(
        [{"a_seine": a_seine, "b_seine": b_seine, "r2_seine": r2_seine, "a_gill": a_gill, "b_gill": b_gill, "r2_gill": r2_gill, "gill_min": gill_min}]
    ).to_csv(OUT_DIR / "fig1b_meta.csv", index=False)

    fem_rand = s[(s["SampleType"] == 1) & (s["SexCode"] == 2) & (s["Maturity"].between(1, 8))].copy()
    fem_rand["mid_cm"] = np.floor(fem_rand["length_cm"]) + 0.5
    fem_rand["mat38"] = (fem_rand["Maturity"] >= 3).astype(int)
    emp_mat = fem_rand.groupby("mid_cm").agg(n=("mat38", "size"), prop_38=("mat38", "mean")).reset_index()
    emp_mat[emp_mat["n"] >= 10].to_csv(OUT_DIR / "fig1c_emp_maturity.csv", index=False)

    m38 = mat_tab[(mat_tab["stratum"] == "S0_Pooled_Random") & (mat_tab["maturity_rule"] == "RuleA_Stage3_8")].iloc[0]
    l_seq = np.linspace(16.0, 38.8, 240)
    og_fit = expit(float(m38["intercept_b0"]) + float(m38["slope_b1_cm_inv"]) * l_seq)
    l50_b = boot_lh["Lm50_boot"].to_numpy()[:, None]
    l95_b = boot_lh["Lm95_boot"].to_numpy()[:, None]
    b1_b = np.log(19.0) / np.maximum(l95_b - l50_b, 0.5)
    og_lo, og_hi = np.quantile(expit(b1_b * (l_seq[None, :] - l50_b)), [0.025, 0.975], axis=0)
    pd.DataFrame({"L_cm": l_seq, "fit": og_fit, "ci_lo": og_lo, "ci_hi": og_hi}).to_csv(
        OUT_DIR / "fig1c_ogive_ribbon.csv", index=False
    )

    df_tuck = s[(s["GearCode"] == 17) & (s["SampleType"] == 1)][["length_cm"]].copy()
    df_tuck["gear"] = "TuckSeine"
    pd.concat([df_seine[["length_cm", "gear"]], df_tuck[["length_cm", "gear"]], df_gill[["length_cm", "gear"]]], ignore_index=True).to_csv(
        OUT_DIR / "fig1d_gear_raw_lengths.csv", index=False
    )

    fem_s = s[(s["SexCode"] == 2) & (s["Maturity"].between(1, 8)) & (s["GonadWeightGrams"] >= 0)].copy()
    fem_s["GSI_pct"] = 100.0 * fem_s["GonadWeightGrams"] / fem_s["WholeWeightGrams"]
    fem_s[["Maturity", "GSI_pct", "length_cm"]].rename(columns={"Maturity": "Stage"}).to_csv(
        OUT_DIR / "figS1_gsi_raw.csv", index=False
    )
    q_rows = []
    for st_i, grp in fem_s.groupby("Maturity"):
        q25, q50, q75 = np.percentile(grp["GSI_pct"], [25, 50, 75])
        q_rows.append(
            {"Stage": int(st_i), "n": int(len(grp)), "q25": round(float(q25), 3), "median": round(float(q50), 3), "q75": round(float(q75), 3), "mean_L": round(float(grp["length_cm"].mean()), 2)}
        )
    pd.DataFrame(q_rows).to_csv(OUT_DIR / "figS1_gsi_summary.csv", index=False)

    # ---- FIGURE 2 ----
    ann_lbb = pd.read_csv(PROC_DIR / "table11_lbb_annual_trajectories.csv")
    ann_lbb = ann_lbb[ann_lbb["stratum"] == "S0_Pooled_Random"].sort_values("year").reset_index(drop=True)
    ann_diag = pd.read_csv(PROC_DIR / "table15_annual_sampling_and_diagnostics.csv").sort_values("year").reset_index(drop=True)
    lbb_pool = pd.read_csv(PROC_DIR / "table10_lbb_posterior_summary.csv")
    lopt_ref = float(lbb_pool.loc[lbb_pool["scenario"] == "LBB1_OtoFall_Linf38_5_KappaSamp", "Lopt_cm"].iloc[0])
    df2 = ann_lbb.merge(ann_diag[["year", "mean_L_cm"]], on="year", how="left")
    df2["bmsy_proxy"] = df2["BB0_med"] / df2["BBmsy_med"]
    df2["half_bmsy_proxy"] = 0.5 * df2["bmsy_proxy"]
    df2["Lopt_ref"] = lopt_ref
    df2.to_csv(OUT_DIR / "fig2_lbb_annual.csv", index=False)

    # ---- FIGURE 3 ----
    ann_gtg = pd.read_csv(PROC_DIR / "table14_lbspr_annual_trajectories.csv")
    ann_gtg = ann_gtg[(ann_gtg["scenario"] == "P2_Oto10_Pool_CV05") & (ann_gtg["stratum"] == "S0_Pooled_Random")].copy()
    ann_gtg["year"] = ann_gtg["period"].astype(int)
    ann_gtg = ann_gtg.sort_values("year").reset_index(drop=True)
    boot = pd.read_csv(BOOT_DIR / "cluster_boot_gtg_lbspr_summary_B200.csv")
    boot_ann = boot[boot["dataset"].str.startswith("S0_Annual_")].copy()
    boot_ann["year"] = boot_ann["dataset"].str.extract(r"(\d{4})").astype(int)
    df3 = ann_gtg.merge(boot_ann, on="year", how="left")
    df3["is_clean"] = df3["year"].isin([2017, 2018, 2019])
    df3["SL95_lo"] = df3["SL95_cm"] - 1.96 * df3["SL95_se"]
    df3["SL95_hi"] = df3["SL95_cm"] + 1.96 * df3["SL95_se"]
    df3.to_csv(OUT_DIR / "fig3_lbspr_annual.csv", index=False)

    # ---- FIGURE 4 ----
    df2[["year", "BBmsy_med", "BBmsy_lo", "BBmsy_hi", "FM_LBB", "FM_lo", "FM_hi"]].to_csv(
        OUT_DIR / "fig4a_kobe_lbb.csv", index=False
    )
    df3[["year", "SPR", "SPR_ci_lo", "SPR_ci_hi", "FM_LBSPR", "FM_ci_lo", "FM_ci_hi", "is_clean"]].assign(
        SPR_rel=lambda d: d["SPR"] / 0.40,
        SPR_rel_lo=lambda d: d["SPR_ci_lo"] / 0.40,
        SPR_rel_hi=lambda d: d["SPR_ci_hi"] / 0.40,
    ).to_csv(OUT_DIR / "fig4a_kobe_gtg.csv", index=False)

    hcr = pd.read_csv(PROC_DIR / "table18_hcr_gonad_comparison.csv")
    sa = hcr[hcr["group"] == "A_Fixed2019"].copy()
    kmap4 = {
        "维持现状": "sq",
        "单减 20% 捕捞强度": "f20",
        "单减 30% 捕捞强度": "f30",
        "放宽至传统 Lc,opt": "lopt",
        "单设安全规格 (26 cm)": "sz26",
        "单设安全规格 (27 cm)": "sz27",
        "协同双控 (-20% F + 26 cm)": "dual26",
        "协同双控 (-20% F + 27 cm)": "dual27",
    }
    sa["key"] = sa["strategy"].map(kmap4)
    sa["spr_rel"] = sa["SPR_gonad_mean"] / 0.40
    sa.to_csv(OUT_DIR / "fig4b_kobe_hcr.csv", index=False)

    # ---- FIGURE 5 ----
    dr_s0 = pd.read_csv(POST_DIR / "draws_S0_Pooled_Random_standard.csv")
    c0_med = float(dr_s0["Lc"].median())
    c_curve = np.arange(17.0, 37.01, 0.5)
    ypr_ab, ypr0_ab, sm_ab, sg_ab = eval_ugrid_both(dr_s0, c_curve, [None, 0.95])
    q_low = ypr_ab[0] / ypr0_ab[0][:, None]
    q_hi = ypr_ab[1] / ypr0_ab[1][:, None]

    rng_w = np.random.default_rng(20261199)
    n_j = 2500
    dr_wide = dr_s0.iloc[:n_j].copy()
    linf_mean_s0 = float(dr_s0["Linf"].mean())
    extra_sd = np.sqrt(max((0.05 * linf_mean_s0) ** 2 - float(dr_s0["Linf"].std()) ** 2, 0.0))
    dr_wide["Linf"] = np.clip(dr_wide["Linf"].to_numpy() + rng_w.normal(0.0, extra_sd, n_j), 33.5, 46.0)
    bg_boot = np.clip(rng_w.normal(BETA_GONAD, 0.145, n_j), 3.45, 4.35)
    _, _, _, sg_joint = eval_ugrid_both(
        dr_wide,
        c_curve,
        [0.95],
        b_whole_vec=boot_lh["b_boot"].to_numpy()[:n_j],
        beta_gonad_vec=bg_boot,
        lm50_vec=boot_lh["Lm50_boot"].to_numpy()[:n_j],
        lm95_vec=boot_lh["Lm95_boot"].to_numpy()[:n_j],
    )
    sg_hi_j_lo, sg_hi_j_hi = np.quantile(sg_joint[0], [0.025, 0.975], axis=0)

    pd.DataFrame(
        {
            "c_cm": c_curve,
            "g_low_mean": 100.0 * (q_low.mean(axis=0) - 1.0),
            "g_low_lo": 100.0 * (np.quantile(q_low, 0.025, axis=0) - 1.0),
            "g_low_hi": 100.0 * (np.quantile(q_low, 0.975, axis=0) - 1.0),
            "g_hi_mean": 100.0 * (q_hi.mean(axis=0) - 1.0),
            "g_hi_lo": 100.0 * (np.quantile(q_hi, 0.025, axis=0) - 1.0),
            "g_hi_hi": 100.0 * (np.quantile(q_hi, 0.975, axis=0) - 1.0),
            "sg_low_mean": sg_ab[0].mean(axis=0),
            "sg_low_lo": np.quantile(sg_ab[0], 0.025, axis=0),
            "sg_low_hi": np.quantile(sg_ab[0], 0.975, axis=0),
            "sg_hi_mean": sg_ab[1].mean(axis=0),
            "sg_hi_j_lo": sg_hi_j_lo,
            "sg_hi_j_hi": sg_hi_j_hi,
            "sm_hi_mean": sm_ab[1].mean(axis=0),
            "c0_med": c0_med,
        }
    ).to_csv(OUT_DIR / "fig5ab_curves.csv", index=False)

    dr_sub = dr_s0.iloc[::3].reset_index(drop=True)
    fm_2d = np.round(np.arange(0.20, 2.001, 0.10), 2)
    c_2d = np.round(np.arange(17.0, 36.01, 0.5), 1)
    ypr_2d, ypr0_2d, sm_2d, sg_2d = eval_ugrid_both(dr_sub, c_2d, list(fm_2d))
    z_mean = ypr_2d.mean(axis=1)
    z_norm = z_mean / np.max(z_mean)
    p40_g = np.mean(sg_2d >= 0.40, axis=1)
    p40_m = np.mean(sm_2d >= 0.40, axis=1)

    surf_rows = [
        {"FM": f_v, "Lc_cm": c_v, "YPR_norm": round(float(z_norm[i, j]), 5), "Pr40_gonad": round(float(p40_g[i, j]), 4), "Pr40_mass": round(float(p40_m[i, j]), 4)}
        for i, f_v in enumerate(fm_2d)
        for j, c_v in enumerate(c_2d)
    ]
    pd.DataFrame(surf_rows).to_csv(OUT_DIR / "fig5c_surface_dense.csv", index=False)

    c_opt_rows = []
    for i, f_v in enumerate(fm_2d):
        q_mean = (ypr_2d[i] / ypr0_2d[i][:, None]).mean(axis=0)
        c_l_raw = float(np.median(dr_sub["Linf"].to_numpy() * (2.0 + 3.0 * f_v) / ((1.0 + f_v) * (3.0 + dr_sub["MK"].to_numpy()))))
        feas40 = np.flatnonzero(p40_g[i] >= 0.95)
        c_opt_rows.append({"FM": f_v, "cL_raw_cm": round(c_l_raw, 2), "c40_gonad_smooth_cm": float(c_2d[int(feas40[np.argmax(q_mean[feas40])])])})
    pd.DataFrame(c_opt_rows).to_csv(OUT_DIR / "fig5c_opt_smooth.csv", index=False)

    pd.read_csv(PROC_DIR / "table17_ypr_spr_gonad_control_space.csv").to_csv(OUT_DIR / "fig5d_pressure_slices.csv", index=False)

    # ---- FIGURE 6 ----
    fem = s[(s["SampleType"] == 1) & (s["SexCode"] == 2) & (s["GonadWeightGrams"] > 0)].copy()
    sub4 = fem[fem["Maturity"] == 4].copy()
    sub46 = fem[fem["Maturity"].isin([4, 5, 6])].copy()
    b4_g, a4_g = np.polyfit(np.log(sub4["length_cm"].to_numpy()), np.log(sub4["GonadWeightGrams"].to_numpy()), 1)
    b4_s, a4_s = np.polyfit(np.log(sub4["length_cm"].to_numpy()), np.log(sub4["GuttedWeightGrams"].to_numpy()), 1)
    x46 = np.column_stack(
        [
            np.log(sub46["length_cm"].to_numpy()),
            (sub46["Maturity"].to_numpy() == 5).astype(float),
            (sub46["Maturity"].to_numpy() == 6).astype(float),
            (sub46["SpawnType"].to_numpy() == 1).astype(float),
            (sub46["SpawnType"].to_numpy() == 2).astype(float),
            np.ones(len(sub46)),
        ]
    )
    beta_gonad = float(np.linalg.lstsq(x46, np.log(sub46["GonadWeightGrams"].to_numpy()), rcond=None)[0][0])
    beta_som = float(np.linalg.lstsq(x46, np.log(sub46["GuttedWeightGrams"].to_numpy()), rcond=None)[0][0])
    t09 = pd.read_csv(PROC_DIR / "table09_gonad_hyperallometry.csv")
    r46 = t09[t09["subset"] == "Stage4_6_Controlled_ANCOVA"].iloc[0]
    bg_lo, bg_hi, bs_lo, bs_hi = float(r46["beta_gonad_lo"]), float(r46["beta_gonad_hi"]), float(r46["b_gutted_lo"]), float(r46["b_gutted_hi"])

    l_ref = 25.67
    l_curve = np.linspace(23.5, 37.5, 220)
    pd.DataFrame(
        {
            "L_cm": l_curve,
            "rel_gon": (l_curve / l_ref) ** beta_gonad,
            "rel_gon_lo": (l_curve / l_ref) ** bg_lo,
            "rel_gon_hi": (l_curve / l_ref) ** bg_hi,
            "rel_som": (l_curve / l_ref) ** beta_som,
            "rel_som_lo": (l_curve / l_ref) ** bs_lo,
            "rel_som_hi": (l_curve / l_ref) ** bs_hi,
        }
    ).to_csv(OUT_DIR / "fig6a_curves.csv", index=False)

    w_gon_ref4, w_som_ref4 = np.exp(a4_g) * (l_ref ** b4_g), np.exp(a4_s) * (l_ref ** b4_s)
    sub4["L_bin"] = np.floor(sub4["length_cm"]) + 0.5
    bin4 = (
        sub4.groupby("L_bin")
        .agg(
            n=("GonadWeightGrams", "size"),
            gon_mean=("GonadWeightGrams", "mean"),
            gon_se=("GonadWeightGrams", lambda x: x.std() / np.sqrt(len(x))),
            som_mean=("GuttedWeightGrams", "mean"),
            som_se=("GuttedWeightGrams", lambda x: x.std() / np.sqrt(len(x))),
        )
        .reset_index()
    )
    bin4 = bin4[bin4["n"] >= 8].copy()
    bin4["rel_gon_mean"] = bin4["gon_mean"] / w_gon_ref4
    bin4["rel_gon_se"] = bin4["gon_se"] / w_gon_ref4
    bin4["rel_som_mean"] = bin4["som_mean"] / w_som_ref4
    bin4["rel_som_se"] = bin4["som_se"] / w_som_ref4
    bin4[["L_bin", "n", "rel_gon_mean", "rel_gon_se", "rel_som_mean", "rel_som_se"]].to_csv(
        OUT_DIR / "fig6a_emp_stage4.csv", index=False
    )
    pd.DataFrame(
        [{"beta_gonad": round(beta_gonad, 3), "bg_lo": bg_lo, "bg_hi": bg_hi, "b_som": round(beta_som, 3), "L_ref": l_ref, "r35_g": round((35.0 / l_ref) ** beta_gonad, 2), "r35_s": round((35.0 / l_ref) ** beta_som, 2)}]
    ).to_csv(OUT_DIR / "fig6a_meta.csv", index=False)

    t19 = pd.read_csv(PROC_DIR / "table19_spr_mass_vs_gonad_grid.csv")
    t19[t19["FM"].isin([1.00, 1.25])].sort_values(["FM", "Lc_cm"]).to_csv(OUT_DIR / "fig6b_spr_grid.csv", index=False)

    t20 = pd.read_csv(PROC_DIR / "table20_fixed_effort_gear_comparison.csv")
    g125 = t20[t20["FM"] == 1.25].copy()
    g125["key"] = g125["strategy"].map(
        {
            "围网单下限 26 cm": "seine_26",
            "围网单下限 27 cm": "seine_27",
            "围网单下限 28 cm": "seine_28",
            "窗式选择 26–33 cm": "slot_26_33",
            "窗式选择 26–34 cm": "slot_26_34",
            "窗式选择 27–34 cm": "slot_27_34",
            "钟形刺网 (峰长 30.5 cm)": "gillnet_305",
            "钟形刺网 (峰长 31.5 cm)": "gillnet_315",
            "现行定置刺网 (峰长 34.4 cm)": "gillnet_344",
            "混合船队 (75% 围网 + 25% 刺网)": "mix_75_25",
            "混合船队 (50% 围网 + 50% 刺网)": "mix_50_50",
            "混合船队 (25% 围网 + 75% 刺网)": "mix_25_75",
        }
    )
    g125.to_csv(OUT_DIR / "fig6c_gear_fixed125.csv", index=False)

    t21 = pd.read_csv(PROC_DIR / "table21_isoyield_gear_comparison.csv")
    t21["key"] = t21["strategy"].map(
        {
            "单下限 26 cm": "min_26",
            "单下限 27 cm": "min_27",
            "单下限 28 cm": "min_28",
            "窗式 25–33 cm": "slot_25_33",
            "窗式 26–33 cm": "slot_26_33",
            "窗式 26–34 cm": "slot_26_34",
        }
    )
    t21["SPR_gonad_pct"] = (t21["SPR_gonad"] * 100.0).round(1)
    t21["order_idx"] = np.arange(1, len(t21) + 1)
    t21.to_csv(OUT_DIR / "fig6d_isoyield.csv", index=False)

    print("[SUCCESS] Exported all 25 frozen Source Data CSVs to:", OUT_DIR)


if __name__ == "__main__":
    main()
