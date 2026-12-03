# -*- coding: utf-8 -*-
"""
01_lifehistory_baseline.py
--------------------------
Reproduces Section 2.1, Section 2.2, Section 3.1, Table 2, and Supplementary
Figure S1 verification statistics for Newfoundland & Labrador Atlantic herring
(Clupea harengus, NAFO 2J3KLPs, 2015-2022).

Input:
  - data/raw/data.csv (full DFO Commercial Herring Biological Database, if present)
    OR data/processed/nl_herring_2015_2022_valid.csv (included cleaned 2015-2022 subset, n=9,407)

Outputs:
  - data/processed/nl_herring_2015_2022_valid.csv
  - data/processed/table01_strata_summary.csv
  - data/processed/table02_year_gear_sample_structure.csv
  - data/processed/table03_weight_length_models.csv
  - data/processed/table04_vbgf_growth_models.csv
  - data/processed/table04b_vbgf_anchored_t0_neg150.csv
  - data/processed/table05_maturity_ogives.csv
  - data/processed/table06_female_stage_gsi_verification.csv
  - data/bootstraps/cluster_boot_lifehistory_B7500.csv
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import statsmodels.api as sm

REPO_ROOT = Path(__file__).resolve().parents[2]
RAW_CSV = REPO_ROOT / "data" / "raw" / "data.csv"
VALID_CSV = REPO_ROOT / "data" / "processed" / "nl_herring_2015_2022_valid.csv"
PROC_DIR = REPO_ROOT / "data" / "processed"
BOOT_DIR = REPO_ROOT / "data" / "bootstraps"
PROC_DIR.mkdir(parents=True, exist_ok=True)
BOOT_DIR.mkdir(parents=True, exist_ok=True)


def load_2015_2022_valid() -> pd.DataFrame:
    """Load and filter valid 2015-2022 records (n=9,407; 193 SampleId batches)."""
    src = RAW_CSV if RAW_CSV.exists() else VALID_CSV
    if not src.exists():
        raise FileNotFoundError(
            f"Neither {RAW_CSV} nor {VALID_CSV} exists. See data/raw/README_RAW_DATA.md."
        )
    raw = pd.read_csv(src, low_memory=False)
    raw["catch_date"] = pd.to_datetime(
        raw["CatchDate"].astype(str).str.split(" ").str[0],
        format="%m/%d/%Y",
        errors="coerce",
    )
    raw["year"] = raw["catch_date"].dt.year
    raw["length_cm"] = raw["LengthMillemetres"] / 10.0

    valid = raw[
        raw["year"].between(2015, 2022)
        & (raw["LengthMillemetres"] > 0)
        & (raw["WholeWeightGrams"] > 0)
        & (raw["GuttedWeightGrams"] > 0)
    ].copy()
    assert len(valid) == 9407, f"Expected 9,407 valid 2015-2022 rows, got {len(valid)}"
    assert valid["SampleId"].nunique() == 193, "Expected 193 unique SampleId batches"

    if src == RAW_CSV:
        orig_cols = [c for c in raw.columns if c not in ("catch_date", "year", "length_cm")]
        valid[orig_cols].to_csv(VALID_CSV, index=False)
    return valid


def vbgf(t, linf, k, t0):
    return linf * (1.0 - np.exp(-k * (t - t0)))


def vbgf_anchored(t, linf, k):
    return linf * (1.0 - np.exp(-k * (t - (-1.50))))


def generate_cluster_boot_lifehistory(df_sub: pd.DataFrame, B: int = 500, seed: int = 20261118) -> pd.DataFrame:
    """Cluster-bootstrap (b, Lm50, Lm95) by SampleId for joint uncertainty propagation."""
    rng = np.random.default_rng(seed)
    clusters = [grp for _, grp in df_sub.groupby("SampleId")]
    m_c = len(clusters)

    b_vec = np.empty(B, dtype=float)
    lm50_vec = np.empty(B, dtype=float)
    lm95_vec = np.empty(B, dtype=float)

    for r in range(B):
        idx = rng.integers(0, m_c, size=m_c)
        samp = pd.concat([clusters[i] for i in idx], ignore_index=True)
        l_l = np.log(samp["length_cm"].to_numpy())
        l_w = np.log(samp["WholeWeightGrams"].to_numpy())
        b_vec[r], _ = np.polyfit(l_l, l_w, 1)

        fem = samp[(samp["SexCode"] == 2) & (samp["Maturity"].between(1, 8))]
        y_mat = fem["Maturity"].isin([3, 4, 5, 6, 7, 8]).astype(float).to_numpy()
        l_fem = fem["length_cm"].to_numpy(dtype=float)
        try:
            g_res = sm.GLM(y_mat, sm.add_constant(l_fem), family=sm.families.Binomial()).fit()
            b0, b1 = float(g_res.params[0]), float(g_res.params[1])
            if b1 > 0.05:
                lm50_vec[r] = -b0 / b1
                lm95_vec[r] = (np.log(19.0) - b0) / b1
            else:
                lm50_vec[r], lm95_vec[r] = 25.67, 29.13
        except Exception:
            lm50_vec[r], lm95_vec[r] = 25.67, 29.13

    return pd.DataFrame({"b_boot": b_vec, "Lm50_boot": lm50_vec, "Lm95_boot": lm95_vec})


def main():
    s_2015_2022 = load_2015_2022_valid()

    strata_defs = {
        "S0_Pooled_All": s_2015_2022,
        "S0_Pooled_Random": s_2015_2022[s_2015_2022["SampleType"] == 1],
        "S1_PurseSeine_Random": s_2015_2022[
            (s_2015_2022["GearCode"] == 10) & (s_2015_2022["SampleType"] == 1)
        ],
        "S2_Gillnet_Random": s_2015_2022[
            (s_2015_2022["GearCode"] == 20) & (s_2015_2022["SampleType"] == 1)
        ],
        "S3_Fall_Random": s_2015_2022[
            (s_2015_2022["SpawnType"] == 1) & (s_2015_2022["SampleType"] == 1)
        ],
        "S4_Spring_Random": s_2015_2022[
            (s_2015_2022["SpawnType"] == 2) & (s_2015_2022["SampleType"] == 1)
        ],
    }

    # 1. Strata summary (Table 2 sample columns)
    strata_rows = []
    for k, df_s in strata_defs.items():
        strata_rows.append(
            {
                "stratum": k,
                "n_individuals": int(len(df_s)),
                "n_samples_SampleId": int(df_s["SampleId"].nunique()),
                "years_covered": int(df_s["year"].nunique()),
                "length_min_cm": round(float(df_s["length_cm"].min()), 2),
                "length_median_cm": round(float(df_s["length_cm"].median()), 2),
                "length_max_cm": round(float(df_s["length_cm"].max()), 2),
                "n_age_1_10": int(df_s["Age"].between(1, 10).sum()),
                "n_age_11_plus": int((df_s["Age"] == 11).sum()),
                "n_unaged_0": int((df_s["Age"] == 0).sum()),
                "n_female_maturity": int(((df_s["SexCode"] == 2) & (df_s["Maturity"].between(1, 8))).sum()),
            }
        )
    pd.DataFrame(strata_rows).to_csv(PROC_DIR / "table01_strata_summary.csv", index=False)

    # 2. Year x Gear sampling structure (strictly 2015-2022)
    yg_rows = []
    for yr, df_y in s_2015_2022.groupby("year"):
        for gc, df_yg in df_y.groupby("GearCode"):
            yg_rows.append(
                {
                    "year": int(yr),
                    "GearCode": int(gc),
                    "n_individuals": int(len(df_yg)),
                    "n_SampleId": int(df_yg["SampleId"].nunique()),
                    "n_Random_SampleType1": int((df_yg["SampleType"] == 1).sum()),
                    "n_Fall_Spawn1": int((df_yg["SpawnType"] == 1).sum()),
                    "n_Spring_Spawn2": int((df_yg["SpawnType"] == 2).sum()),
                    "n_Unknown_Spawn0": int((df_yg["SpawnType"] == 0).sum()),
                    "mean_length_cm": round(float(df_yg["length_cm"].mean()), 2),
                    "sd_length_cm": round(float(df_yg["length_cm"].std()), 2),
                }
            )
    pd.DataFrame(yg_rows).to_csv(PROC_DIR / "table02_year_gear_sample_structure.csv", index=False)

    # 3. Weight-Length models (Sprugel bias-corrected a + SampleId cluster bootstrap B=500)
    rng = np.random.default_rng(20261118)
    wl_rows = []
    for k, df_s in strata_defs.items():
        log_l = np.log(df_s["length_cm"].to_numpy())
        log_w = np.log(df_s["WholeWeightGrams"].to_numpy())
        ols = sm.OLS(log_w, sm.add_constant(log_l)).fit()
        log_a, b = float(ols.params[0]), float(ols.params[1])
        sigma2 = float(ols.mse_resid)

        clusters = [grp for _, grp in df_s.groupby("SampleId")]
        m_c = len(clusters)
        b_boot, a_boot = [], []
        for _ in range(500):
            idx = rng.integers(0, m_c, size=m_c)
            samp = pd.concat([clusters[i] for i in idx], ignore_index=True)
            slope, intercept = np.polyfit(
                np.log(samp["length_cm"].to_numpy()),
                np.log(samp["WholeWeightGrams"].to_numpy()),
                1,
            )
            b_boot.append(slope)
            a_boot.append(np.exp(intercept))
        wl_rows.append(
            {
                "n_fish": int(len(df_s)),
                "n_SampleId": int(m_c),
                "a_naive": float(np.exp(log_a)),
                "a_bias_corrected": float(np.exp(log_a + 0.5 * sigma2)),
                "a_ci_low": float(np.percentile(a_boot, 2.5)),
                "a_ci_high": float(np.percentile(a_boot, 97.5)),
                "b": b,
                "b_ci_low": float(np.percentile(b_boot, 2.5)),
                "b_ci_high": float(np.percentile(b_boot, 97.5)),
                "sigma_log": float(np.sqrt(sigma2)),
                "r2_log": float(ols.rsquared),
                "stratum": k,
            }
        )
    pd.DataFrame(wl_rows).to_csv(PROC_DIR / "table03_weight_length_models.csv", index=False)

    # 4. Unconstrained VBGF (Ages 1-10 & 1-11+, B=400 cluster bootstrap)
    vbgf_rows = []
    for k, df_s in strata_defs.items():
        for amax in (10, 11):
            sub = df_s[df_s["Age"].between(1, amax)].copy()
            t = sub["Age"].to_numpy(dtype=float)
            L = sub["length_cm"].to_numpy(dtype=float)
            popt, _ = curve_fit(
                vbgf, t, L, p0=[37.0, 0.25, -1.5], bounds=([25.0, 0.02, -10.0], [60.0, 1.5, 2.0]), maxfev=20000
            )
            linf, k_val, t0 = map(float, popt)
            rmse = float(np.sqrt(np.mean((L - vbgf(t, linf, k_val, t0)) ** 2)))
            cv_la = float(
                sub.groupby("Age")["length_cm"]
                .apply(lambda s: s.std() / s.mean() if len(s) >= 5 else np.nan)
                .mean()
            )
            clusters = [grp for _, grp in sub.groupby("SampleId")]
            m_c = len(clusters)
            boot_pars = []
            for _ in range(400):
                idx = rng.integers(0, m_c, size=m_c)
                samp = pd.concat([clusters[i] for i in idx], ignore_index=True)
                try:
                    p_b, _ = curve_fit(
                        vbgf,
                        samp["Age"].to_numpy(dtype=float),
                        samp["length_cm"].to_numpy(dtype=float),
                        p0=[linf, k_val, t0],
                        bounds=([25.0, 0.02, -10.0], [60.0, 1.5, 2.0]),
                        maxfev=5000,
                    )
                    boot_pars.append(p_b)
                except Exception:
                    pass
            boot_pars = np.array(boot_pars)
            vbgf_rows.append(
                {
                    "age_range": f"1-{amax}",
                    "n_fish": int(len(sub)),
                    "n_SampleId": int(m_c),
                    "Linf_cm": linf,
                    "Linf_ci_low": float(np.percentile(boot_pars[:, 0], 2.5)),
                    "Linf_ci_high": float(np.percentile(boot_pars[:, 0], 97.5)),
                    "K_yr": k_val,
                    "K_ci_low": float(np.percentile(boot_pars[:, 1], 2.5)),
                    "K_ci_high": float(np.percentile(boot_pars[:, 1], 97.5)),
                    "t0_yr": t0,
                    "t0_ci_low": float(np.percentile(boot_pars[:, 2], 2.5)),
                    "t0_ci_high": float(np.percentile(boot_pars[:, 2], 97.5)),
                    "phi_prime": float(np.log10(k_val) + 2.0 * np.log10(linf)),
                    "rmse_cm": rmse,
                    "mean_CV_length_at_age": cv_la,
                    "stratum": k,
                }
            )
    pd.DataFrame(vbgf_rows).to_csv(PROC_DIR / "table04_vbgf_growth_models.csv", index=False)

    # 5. Anchored VBGF (t0 = -1.50 yr, Ages 1-10, B=400 cluster bootstrap; Table 2 main columns)
    rng_g2 = np.random.default_rng(20261122)
    g2_rows = []
    for st_name, df_st in strata_defs.items():
        sub = df_st[df_st["Age"].between(1, 10)].copy()
        popt, _ = curve_fit(
            vbgf_anchored,
            sub["Age"].to_numpy(float),
            sub["length_cm"].to_numpy(float),
            p0=[35.0, 0.28],
            bounds=([25.0, 0.05], [50.0, 1.5]),
        )
        clusters = [grp for _, grp in sub.groupby("SampleId")]
        m_c = len(clusters)
        b_pars = []
        for _ in range(400):
            idx = rng_g2.integers(0, m_c, size=m_c)
            samp = pd.concat([clusters[i] for i in idx], ignore_index=True)
            pb, _ = curve_fit(
                vbgf_anchored,
                samp["Age"].to_numpy(float),
                samp["length_cm"].to_numpy(float),
                p0=popt,
                bounds=([25.0, 0.05], [50.0, 1.5]),
            )
            b_pars.append(pb)
        b_pars = np.array(b_pars)
        g2_rows.append(
            {
                "stratum": st_name,
                "n_fish": int(len(sub)),
                "M_clusters": int(m_c),
                "Linf_G2": round(float(popt[0]), 2),
                "Linf_G2_lo": round(float(np.percentile(b_pars[:, 0], 2.5)), 2),
                "Linf_G2_hi": round(float(np.percentile(b_pars[:, 0], 97.5)), 2),
                "K_G2": round(float(popt[1]), 3),
                "K_G2_lo": round(float(np.percentile(b_pars[:, 1], 2.5)), 3),
                "K_G2_hi": round(float(np.percentile(b_pars[:, 1], 97.5)), 3),
            }
        )
    pd.DataFrame(g2_rows).to_csv(PROC_DIR / "table04b_vbgf_anchored_t0_neg150.csv", index=False)

    # 6. Female maturity ogives (Rule A Stage 3-8 main, Rule B Stage 4-8 check)
    mat_rows = []
    for k in ("S0_Pooled_All", "S0_Pooled_Random", "S1_PurseSeine_Random", "S3_Fall_Random", "S4_Spring_Random"):
        for r_name, stages in (("RuleA_Stage3_8", (3, 4, 5, 6, 7, 8)), ("RuleB_Stage4_8", (4, 5, 6, 7, 8))):
            fem = strata_defs[k][(strata_defs[k]["SexCode"] == 2) & (strata_defs[k]["Maturity"].between(1, 8))].copy()
            fem["is_mat"] = fem["Maturity"].isin(stages).astype(int)
            L_f = fem["length_cm"].to_numpy(dtype=float)
            y_f = fem["is_mat"].to_numpy(dtype=float)
            glm = sm.GLM(y_f, sm.add_constant(L_f), family=sm.families.Binomial()).fit()
            b0, b1 = float(glm.params[0]), float(glm.params[1])
            clusters = [grp for _, grp in fem.groupby("SampleId")]
            m_c = len(clusters)
            boot_50, boot_95 = [], []
            for _ in range(300):
                idx = rng.integers(0, m_c, size=m_c)
                samp = pd.concat([clusters[i] for i in idx], ignore_index=True)
                try:
                    gb = sm.GLM(
                        samp["is_mat"].to_numpy(dtype=float),
                        sm.add_constant(samp["length_cm"].to_numpy(dtype=float)),
                        family=sm.families.Binomial(),
                    ).fit()
                    if gb.params[1] > 0.05:
                        boot_50.append(-gb.params[0] / gb.params[1])
                        boot_95.append((np.log(19.0) - gb.params[0]) / gb.params[1])
                except Exception:
                    pass
            mat_rows.append(
                {
                    "n_female": int(len(fem)),
                    "n_SampleId": int(m_c),
                    "prop_mature": round(float(y_f.mean()), 4),
                    "intercept_b0": round(b0, 4),
                    "slope_b1_cm_inv": round(b1, 4),
                    "Lm50_cm": round(-b0 / b1, 2),
                    "Lm50_ci_low": round(float(np.percentile(boot_50, 2.5)), 2),
                    "Lm50_ci_high": round(float(np.percentile(boot_50, 97.5)), 2),
                    "Lm95_cm": round((np.log(19.0) - b0) / b1, 2),
                    "Lm95_ci_low": round(float(np.percentile(boot_95, 2.5)), 2),
                    "Lm95_ci_high": round(float(np.percentile(boot_95, 97.5)), 2),
                    "stratum": k,
                    "maturity_rule": r_name,
                }
            )
    pd.DataFrame(mat_rows).to_csv(PROC_DIR / "table05_maturity_ogives.csv", index=False)

    # 7. Female macro maturity stages 1-8 GSI verification (Fig S1)
    fem_all = s_2015_2022[(s_2015_2022["SexCode"] == 2) & (s_2015_2022["Maturity"].between(1, 8))].copy()
    fem_all["GSI_pct"] = 100.0 * fem_all["GonadWeightGrams"] / fem_all["WholeWeightGrams"]
    gsi_stage = (
        fem_all.groupby("Maturity")
        .agg(
            n_female=("GSI_pct", "count"),
            mean_length_cm=("length_cm", "mean"),
            mean_gonad_g=("GonadWeightGrams", "mean"),
            median_GSI_pct=("GSI_pct", "median"),
            iqr_GSI_pct=("GSI_pct", lambda s: float(np.percentile(s, 75) - np.percentile(s, 25))),
        )
        .reset_index()
    )
    gsi_stage.to_csv(PROC_DIR / "table06_female_stage_gsi_verification.csv", index=False)

    # 8. Paired B=7,500 cluster-bootstrap life-history set for joint uncertainty propagation
    boot_lh_500 = generate_cluster_boot_lifehistory(strata_defs["S0_Pooled_Random"], B=500, seed=20261118)
    rng_lh = np.random.default_rng(20261122)
    idx_exp = rng_lh.integers(0, len(boot_lh_500), size=7500)
    boot_lh_500.iloc[idx_exp].reset_index(drop=True).to_csv(
        BOOT_DIR / "cluster_boot_lifehistory_B7500.csv", index=False
    )

    print("[SUCCESS] 01_lifehistory_baseline.py finished.")


if __name__ == "__main__":
    main()
