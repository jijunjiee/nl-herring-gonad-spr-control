# -*- coding: utf-8 -*-
"""
03_gonad_allometry_and_gear_control.py
--------------------------------------
Reproduces Section 2.2 (Eq. 3), Section 2.4 (Eqs. 14-18), Section 3.4, Table 5,
and underlying tables for Figure 6:
  1. Commercial gear immature-female catch audit (table08_gear_immature_audit.csv)
  2. Female maternal gonad hyperallometry (beta_gonad = 3.890) vs. gutted somatic
     weight exponent (b_s = 2.731) with SampleId cluster bootstrap B = 500
     (table09_gonad_hyperallometry.csv + bootstraps/cluster_boot_gonad_allometry_B500.csv)
  3. S = 7,500 posterior propagation comparing somatic SPR_mass vs. empirical
     SPR_gonad across F/M and minimum size L_c (table19_spr_mass_vs_gonad_grid.csv)
  4. Multi-gear selectivity & fleet-mix comparisons under fixed F/M = 0.95 & 1.25
     (table20_fixed_effort_gear_comparison.csv)
  5. Iso-yield (+20% YPR) quota comparisons (table21_isoyield_gear_comparison.csv)
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW_CSV = REPO_ROOT / "data" / "raw" / "data.csv"
VALID_CSV = REPO_ROOT / "data" / "processed" / "nl_herring_2015_2022_valid.csv"
PROC_DIR = REPO_ROOT / "data" / "processed"
POST_DIR = REPO_ROOT / "data" / "posteriors"
BOOT_DIR = REPO_ROOT / "data" / "bootstraps"
for d in (PROC_DIR, BOOT_DIR):
    d.mkdir(parents=True, exist_ok=True)


def load_2015_2022_valid() -> pd.DataFrame:
    src = VALID_CSV if VALID_CSV.exists() else RAW_CSV
    raw = pd.read_csv(src, low_memory=False)
    raw["dt"] = pd.to_datetime(
        raw["CatchDate"].astype(str).str.split(" ").str[0], format="%m/%d/%Y", errors="coerce"
    )
    raw["year"] = raw["dt"].dt.year
    raw["L"] = raw["LengthMillemetres"] / 10.0
    return raw[
        raw["year"].between(2015, 2022)
        & (raw["LengthMillemetres"] > 0)
        & (raw["WholeWeightGrams"] > 0)
        & (raw["GuttedWeightGrams"] > 0)
    ].copy()


def main():
    s = load_2015_2022_valid()

    # 1. Gear immature catch summary (Random commercial samples)
    gear_rows = []
    for gc, gname in [
        (10, "随机围网"),
        (17, "拖围网"),
        (6, "滩网"),
        (8, "定置鲱网"),
        (20, "定置刺网"),
    ]:
        sub = s[(s["GearCode"] == gc) & (s["SampleType"] == 1)]
        fem_sub = sub[(sub["SexCode"] == 2) & (sub["Maturity"].between(1, 8))]
        gear_rows.append(
            {
                "gear_code": gc,
                "gear_name": gname,
                "n_fish": int(len(sub)),
                "M_batches": int(sub["SampleId"].nunique()),
                "mean_L_cm": round(float(sub["L"].mean()), 2),
                "q10_L_cm": round(float(sub["L"].quantile(0.10)), 1),
                "q90_L_cm": round(float(sub["L"].quantile(0.90)), 1),
                "pct_below_Lm50": round(float((sub["L"] < 25.67).mean() * 100.0), 1),
                "pct_immature_female": round(float((fem_sub["Maturity"] <= 2).mean() * 100.0), 1),
            }
        )
    pd.DataFrame(gear_rows).to_csv(PROC_DIR / "table08_gear_immature_audit.csv", index=False)

    # 2. Female gonad hyperallometry (SampleId cluster bootstrap B=500)
    fem = s[(s["SampleType"] == 1) & (s["SexCode"] == 2) & (s["GonadWeightGrams"] > 0)].copy()

    def boot_ols(df_in, y_col, seed):
        ln_l = np.log(df_in["L"].to_numpy())
        ln_y = np.log(df_in[y_col].to_numpy())
        slope, _ = np.polyfit(ln_l, ln_y, 1)
        rng = np.random.default_rng(seed)
        cids = df_in["SampleId"].unique()
        grp = {c: df_in.index.get_indexer(idx) for c, idx in df_in.groupby("SampleId").groups.items()}
        bs = []
        for _ in range(500):
            ch = rng.choice(cids, size=len(cids), replace=True)
            ia = np.concatenate([grp[c] for c in ch])
            bs.append(np.polyfit(ln_l[ia], ln_y[ia], 1)[0])
        bs = np.array(bs)
        lo, hi = np.quantile(bs, [0.025, 0.975])
        return float(slope), float(lo), float(hi), bs

    sub4 = fem[fem["Maturity"] == 4].copy()
    sub46 = fem[fem["Maturity"].isin([4, 5, 6])].copy()

    b4_g, b4_lo, b4_hi, b4_g_draws = boot_ols(sub4, "GonadWeightGrams", seed=101)
    b4_s, b4s_lo, b4s_hi, b4_s_draws = boot_ols(sub4, "GuttedWeightGrams", seed=102)

    ln_l46 = np.log(sub46["L"].to_numpy())
    y46_g = np.log(sub46["GonadWeightGrams"].to_numpy())
    y46_s = np.log(sub46["GuttedWeightGrams"].to_numpy())
    x46 = np.column_stack(
        [
            ln_l46,
            (sub46["Maturity"].to_numpy() == 5).astype(float),
            (sub46["Maturity"].to_numpy() == 6).astype(float),
            (sub46["SpawnType"].to_numpy() == 1).astype(float),
            (sub46["SpawnType"].to_numpy() == 2).astype(float),
            np.ones(len(sub46)),
        ]
    )
    beta_gonad = float(np.linalg.lstsq(x46, y46_g, rcond=None)[0][0])
    beta_som46 = float(np.linalg.lstsq(x46, y46_s, rcond=None)[0][0])

    rng = np.random.default_rng(202606)
    cids46 = sub46["SampleId"].unique()
    grp46 = {c: sub46.index.get_indexer(idx) for c, idx in sub46.groupby("SampleId").groups.items()}
    boot_bg, boot_bs = [], []
    for _ in range(500):
        ch = rng.choice(cids46, size=len(cids46), replace=True)
        ia = np.concatenate([grp46[c] for c in ch])
        boot_bg.append(np.linalg.lstsq(x46[ia], y46_g[ia], rcond=None)[0][0])
        boot_bs.append(np.linalg.lstsq(x46[ia], y46_s[ia], rcond=None)[0][0])
    boot_bg = np.array(boot_bg)
    boot_bs = np.array(boot_bs)
    bg_lo, bg_hi = np.quantile(boot_bg, [0.025, 0.975])
    bs_lo, bs_hi = np.quantile(boot_bs, [0.025, 0.975])

    pd.DataFrame(
        [
            {
                "subset": "Stage4_Intact_OLS",
                "n_female": int(len(sub4)),
                "M_batches": int(sub4["SampleId"].nunique()),
                "beta_gonad": round(b4_g, 3),
                "beta_gonad_lo": round(b4_lo, 3),
                "beta_gonad_hi": round(b4_hi, 3),
                "b_gutted": round(b4_s, 3),
                "b_gutted_lo": round(b4s_lo, 3),
                "b_gutted_hi": round(b4s_hi, 3),
            },
            {
                "subset": "Stage4_6_Controlled_ANCOVA",
                "n_female": int(len(sub46)),
                "M_batches": int(sub46["SampleId"].nunique()),
                "beta_gonad": round(beta_gonad, 3),
                "beta_gonad_lo": round(float(bg_lo), 3),
                "beta_gonad_hi": round(float(bg_hi), 3),
                "b_gutted": round(beta_som46, 3),
                "b_gutted_lo": round(float(bs_lo), 3),
                "b_gutted_hi": round(float(bs_hi), 3),
            },
        ]
    ).to_csv(PROC_DIR / "table09_gonad_hyperallometry.csv", index=False)

    pd.DataFrame(
        {
            "replicate": np.arange(1, 501),
            "beta_gonad_stage4_6": np.round(boot_bg, 6),
            "b_gutted_stage4_6": np.round(boot_bs, 6),
            "beta_gonad_stage4": np.round(b4_g_draws, 6),
            "b_gutted_stage4": np.round(b4_s_draws, 6),
        }
    ).to_csv(BOOT_DIR / "cluster_boot_gonad_allometry_B500.csv", index=False)

    # 3. S = 7,500 Posterior Propagation: SPR_mass vs SPR_gonad & Multi-Gear Control
    draws = pd.read_csv(POST_DIR / "draws_S0_Pooled_Random_standard.csv")
    linf = draws["Linf"].to_numpy()[:, None]
    mk = draws["MK"].to_numpy()[:, None]
    ralp = draws["r_alpha"].to_numpy()[:, None]
    c0 = draws["Lc"].to_numpy()[:, None]

    b_whole = 2.855046
    lm50, lm95 = 25.67, 29.13
    b1_m = np.log(19.0) / (lm95 - lm50)
    lr = 16.5

    n_u = 180
    s_grid = (np.arange(n_u) + 0.5) / n_u
    u_r = -np.log(1.0 - lr / linf)
    u_max = -np.log(0.005)
    du = (u_max - u_r) / n_u
    u_mat = u_r + (u_max - u_r) * s_grid[None, :]
    l_mat = linf * (1.0 - np.exp(-u_mat))
    mat_ogive = 1.0 / (1.0 + np.exp(-b1_m * (l_mat - lm50)))

    p0 = np.exp(-mk * (u_mat - u_r))
    e0_mass = np.sum(mat_ogive * p0 * (l_mat ** b_whole) * du, axis=1)
    e0_gon = np.sum(mat_ogive * p0 * (l_mat ** beta_gonad) * du, axis=1)
    mega_mask = l_mat >= 32.0
    e0_mega = np.sum(mat_ogive * p0 * (l_mat ** beta_gonad) * mega_mask * du, axis=1)

    def eval_post(sel_mat, fm_val):
        cum_s = (np.cumsum(sel_mat, axis=1) - 0.5 * sel_mat) * du
        p_f = np.exp(-mk * ((u_mat - u_r) + fm_val * cum_s))
        ypr = np.sum(fm_val * mk * sel_mat * p_f * (l_mat ** b_whole) * du, axis=1)
        spr_m = np.sum(mat_ogive * p_f * (l_mat ** b_whole) * du, axis=1) / e0_mass
        spr_g = np.sum(mat_ogive * p_f * (l_mat ** beta_gonad) * du, axis=1) / e0_gon
        mega_ret = np.sum(mat_ogive * p_f * (l_mat ** beta_gonad) * mega_mask * du, axis=1) / e0_mega
        return ypr, spr_m, spr_g, mega_ret

    # 3A. Table 5 Group A: Somatic vs Gonad SPR grid
    comp_rows = []
    for fm_v in (0.75, 0.95, 1.00, 1.25, 1.50):
        sel0 = 1.0 / (1.0 + np.exp(-ralp * (l_mat - c0) / linf))
        ypr0, _, _, _ = eval_post(sel0, fm_v)
        for lc in range(20, 32):
            sel = 1.0 / (1.0 + np.exp(-ralp * (l_mat - float(lc)) / linf))
            ypr, sm_v, sg_v, mret = eval_post(sel, fm_v)
            g_pct = 100.0 * (ypr / ypr0 - 1.0)
            comp_rows.append(
                {
                    "FM": fm_v,
                    "Lc_cm": lc,
                    "dYPR_mean_pct": round(float(g_pct.mean()), 2),
                    "SPR_mass_mean": round(float(sm_v.mean()), 3),
                    "Pr40_mass_pct": round(float((sm_v >= 0.40).mean() * 100.0), 1),
                    "SPR_gonad_mean": round(float(sg_v.mean()), 3),
                    "SPR_gonad_lo": round(float(np.quantile(sg_v, 0.025)), 3),
                    "SPR_gonad_hi": round(float(np.quantile(sg_v, 0.975)), 3),
                    "Pr40_gonad_pct": round(float((sg_v >= 0.40).mean() * 100.0), 1),
                    "mega32_ret_pct": round(float(mret.mean() * 100.0), 1),
                }
            )
    pd.DataFrame(comp_rows).to_csv(PROC_DIR / "table19_spr_mass_vs_gonad_grid.csv", index=False)

    # 3B. Table 5 Group B: Fixed-effort multi-gear selectivity & fleet mix
    gear_ctrl_rows = []
    for fm_v in (0.95, 1.25):
        sel0 = 1.0 / (1.0 + np.exp(-ralp * (l_mat - c0) / linf))
        ypr0, _, _, _ = eval_post(sel0, fm_v)
        candidates = [
            ("围网单下限 26 cm", 1.0 / (1.0 + np.exp(-ralp * (l_mat - 26.0) / linf))),
            ("围网单下限 27 cm", 1.0 / (1.0 + np.exp(-ralp * (l_mat - 27.0) / linf))),
            ("围网单下限 28 cm", 1.0 / (1.0 + np.exp(-ralp * (l_mat - 28.0) / linf))),
            (
                "窗式选择 26–33 cm",
                (1.0 / (1.0 + np.exp(-ralp * (l_mat - 26.0) / linf)))
                * (1.0 / (1.0 + np.exp(ralp * (l_mat - 33.0) / linf))),
            ),
            (
                "窗式选择 26–34 cm",
                (1.0 / (1.0 + np.exp(-ralp * (l_mat - 26.0) / linf)))
                * (1.0 / (1.0 + np.exp(ralp * (l_mat - 34.0) / linf))),
            ),
            (
                "窗式选择 27–34 cm",
                (1.0 / (1.0 + np.exp(-ralp * (l_mat - 27.0) / linf)))
                * (1.0 / (1.0 + np.exp(ralp * (l_mat - 34.0) / linf))),
            ),
            ("钟形刺网 (峰长 30.5 cm)", np.exp(-0.5 * ((l_mat - 30.5) / 3.0) ** 2)),
            ("钟形刺网 (峰长 31.5 cm)", np.exp(-0.5 * ((l_mat - 31.5) / 3.2) ** 2)),
            ("现行定置刺网 (峰长 34.4 cm)", np.exp(-0.5 * ((l_mat - 34.44) / 3.64) ** 2)),
            (
                "混合船队 (75% 围网 + 25% 刺网)",
                0.75 / (1.0 + np.exp(-ralp * (l_mat - 26.0) / linf))
                + 0.25 * np.exp(-0.5 * ((l_mat - 30.5) / 3.0) ** 2),
            ),
            (
                "混合船队 (50% 围网 + 50% 刺网)",
                0.50 / (1.0 + np.exp(-ralp * (l_mat - 26.0) / linf))
                + 0.50 * np.exp(-0.5 * ((l_mat - 30.5) / 3.0) ** 2),
            ),
            (
                "混合船队 (25% 围网 + 75% 刺网)",
                0.25 / (1.0 + np.exp(-ralp * (l_mat - 26.0) / linf))
                + 0.75 * np.exp(-0.5 * ((l_mat - 30.5) / 3.0) ** 2),
            ),
        ]
        for label, sel_m in candidates:
            ypr, sm_v, sg_v, mret = eval_post(sel_m, fm_v)
            g_pct = 100.0 * (ypr / ypr0 - 1.0)
            gear_ctrl_rows.append(
                {
                    "FM": fm_v,
                    "strategy": label,
                    "dYPR_mean_pct": round(float(g_pct.mean()), 2),
                    "dYPR_lo_pct": round(float(np.quantile(g_pct, 0.025)), 2),
                    "dYPR_hi_pct": round(float(np.quantile(g_pct, 0.975)), 2),
                    "SPR_mass_mean": round(float(sm_v.mean()), 3),
                    "SPR_gonad_mean": round(float(sg_v.mean()), 3),
                    "SPR_gonad_lo": round(float(np.quantile(sg_v, 0.025)), 3),
                    "SPR_gonad_hi": round(float(np.quantile(sg_v, 0.975)), 3),
                    "Pr40_gonad_pct": round(float((sg_v >= 0.40).mean() * 100.0), 1),
                    "mega32_ret_pct": round(float(mret.mean() * 100.0), 1),
                }
            )
    pd.DataFrame(gear_ctrl_rows).to_csv(PROC_DIR / "table20_fixed_effort_gear_comparison.csv", index=False)

    # 3C. Table 5 Group C: Iso-yield (+20% YPR vs 2019 status quo at posterior mean)
    linf_m = float(draws["Linf"].mean())
    mk_m = float(draws["MK"].mean())
    ralp_m = float(draws["r_alpha"].mean())
    c0_m = float(draws["Lc"].mean())
    u_r_m = -np.log(1.0 - lr / linf_m)
    du_m = (u_max - u_r_m) / 300
    u_1d = u_r_m + (u_max - u_r_m) * ((np.arange(300) + 0.5) / 300)
    l_1d = linf_m * (1.0 - np.exp(-u_1d))
    m_1d = 1.0 / (1.0 + np.exp(-b1_m * (l_1d - lm50)))
    p0_1d = np.exp(-mk_m * (u_1d - u_r_m))
    mega_1d = l_1d >= 32.0

    def run_1d(sel_1d, fm_1d):
        cs = (np.cumsum(sel_1d) - 0.5 * sel_1d) * du_m
        p_f = np.exp(-mk_m * ((u_1d - u_r_m) + fm_1d * cs))
        ypr = np.sum(fm_1d * mk_m * sel_1d * p_f * (l_1d ** b_whole) * du_m)
        spr_g = np.sum(m_1d * p_f * (l_1d ** beta_gonad) * du_m) / np.sum(m_1d * p0_1d * (l_1d ** beta_gonad) * du_m)
        mret = np.sum(m_1d[mega_1d] * p_f[mega_1d] * (l_1d[mega_1d] ** beta_gonad) * du_m) / np.sum(
            m_1d[mega_1d] * p0_1d[mega_1d] * (l_1d[mega_1d] ** beta_gonad) * du_m
        )
        return ypr, spr_g, mret

    ypr_base_1d, _, _ = run_1d(1.0 / (1.0 + np.exp(-ralp_m * (l_1d - c0_m) / linf_m)), 0.95)
    target_ypr = 1.20 * ypr_base_1d
    iso_specs = [
        ("单下限 26 cm", 1.0 / (1.0 + np.exp(-ralp_m * (l_1d - 26.0) / linf_m))),
        ("单下限 27 cm", 1.0 / (1.0 + np.exp(-ralp_m * (l_1d - 27.0) / linf_m))),
        ("单下限 28 cm", 1.0 / (1.0 + np.exp(-ralp_m * (l_1d - 28.0) / linf_m))),
        (
            "窗式 25–33 cm",
            (1.0 / (1.0 + np.exp(-ralp_m * (l_1d - 25.0) / linf_m)))
            * (1.0 / (1.0 + np.exp(ralp_m * (l_1d - 33.0) / linf_m))),
        ),
        (
            "窗式 26–33 cm",
            (1.0 / (1.0 + np.exp(-ralp_m * (l_1d - 26.0) / linf_m)))
            * (1.0 / (1.0 + np.exp(ralp_m * (l_1d - 33.0) / linf_m))),
        ),
        (
            "窗式 26–34 cm",
            (1.0 / (1.0 + np.exp(-ralp_m * (l_1d - 26.0) / linf_m)))
            * (1.0 / (1.0 + np.exp(ralp_m * (l_1d - 34.0) / linf_m))),
        ),
    ]
    iso_rows = []
    for lbl, s1d in iso_specs:
        fm_req = brentq(lambda x: run_1d(s1d, x)[0] - target_ypr, 0.05, 6.0)
        _, sg_iso, mret_iso = run_1d(s1d, fm_req)
        iso_rows.append(
            {
                "strategy": lbl,
                "required_apical_FM": round(float(fm_req), 2),
                "SPR_gonad": round(float(sg_iso), 3),
                "mega32_ret_pct": round(float(mret_iso * 100.0), 1),
            }
        )
    pd.DataFrame(iso_rows).to_csv(PROC_DIR / "table21_isoyield_gear_comparison.csv", index=False)
    print("[SUCCESS] 03_gonad_allometry_and_gear_control.py finished.")


if __name__ == "__main__":
    main()
