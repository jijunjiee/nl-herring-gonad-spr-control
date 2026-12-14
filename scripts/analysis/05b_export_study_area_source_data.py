# -*- coding: utf-8 -*-
"""
Export frozen Study Area & Sampling Source Data CSVs (2015-2022, n = 9,407, M = 193)
for the Nature-style Newfoundland & Labrador Study Area Map (New Figure 1).
Coordinates for all 26 DFO Coastal Statistical Areas (A01-I35, O51) correspond to
the marine midpoints of the official coastal sectors defined in data-dictionary.csv.
"""
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = REPO_ROOT / "data" / "figure_source_data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Exact marine midpoints (lon, lat) for the 26 active DFO statistical areas
# defined in DFO data-dictionary.csv (verified in coastal bay waters against NE 1:10m land).
AREA_COORDS = {
    # 2J (Southern Labrador)
    "O51": (-55.48, 52.35, "2J", "拉布拉多南部", "S. Labrador", "Southern Labrador (2J)"),
    # 3K (White Bay & Notre Dame Bay)
    "A01": (-55.66, 51.63, "3K", "白湾", "White Bay", "Pistolet Bay"),
    "A02": (-55.44, 51.38, "3K", "白湾", "White Bay", "St. Anthony"),
    "A04": (-56.40, 50.25, "3K", "白湾", "White Bay", "White Bay"),
    "A05": (-55.98, 50.10, "3K", "白湾", "White Bay", "Baie Verte"),
    "B06": (-55.56, 49.68, "3K", "圣母湾", "Notre Dame Bay", "W. Notre Dame Bay"),
    "B07": (-54.82, 49.68, "3K", "圣母湾", "Notre Dame Bay", "Twillingate"),
    "B08": (-54.08, 49.74, "3K", "圣母湾", "Notre Dame Bay", "Fogo Island"),
    # 3L (Bonavista Bay, Trinity Bay, Conception Bay)
    "C10": (-53.45, 49.08, "3L", "博纳维斯塔湾", "Bonavista Bay", "N. Outer Bonavista"),
    "C11": (-53.72, 48.86, "3L", "博纳维斯塔湾", "Bonavista Bay", "N. Inner Bonavista"),
    "C12": (-53.52, 48.74, "3L", "博纳维斯塔湾", "Bonavista Bay", "S. Inner Bonavista"),
    "C13": (-53.26, 48.72, "3L", "博纳维斯塔湾", "Bonavista Bay", "S. Outer Bonavista"),
    "D15": (-53.00, 48.40, "3L", "特里尼蒂湾", "Trinity Bay", "N. Outer Trinity"),
    "D16": (-53.40, 48.20, "3L", "特里尼蒂湾", "Trinity Bay", "E. Inner Trinity"),
    "D17": (-53.62, 47.92, "3L", "特里尼蒂湾", "Trinity Bay", "Head of Trinity Bay"),
    "D18": (-53.52, 47.82, "3L", "特里尼蒂湾", "Trinity Bay", "W. Inner Trinity"),
    "D19": (-53.18, 48.08, "3L", "特里尼蒂湾", "Trinity Bay", "S. Outer Trinity"),
    "E20": (-52.88, 48.03, "3L", "康塞普申湾", "Conception Bay", "Outer Conception"),
    "E21": (-53.07, 47.80, "3L", "康塞普申湾", "Conception Bay", "W. Conception Bay"),
    "E22": (-53.03, 47.58, "3L", "康塞普申湾", "Conception Bay", "Head of Conception"),
    # 3Ps (St. Mary's Bay, Placentia Bay, Fortune Bay)
    "G28": (-53.72, 46.88, "3Ps", "圣玛丽湾", "St. Mary's Bay", "St. Mary's Bay"),
    "H29": (-54.25, 47.06, "3Ps", "普拉森舍湾", "Placentia Bay", "E. Placentia Bay"),
    "H30": (-54.22, 47.34, "3Ps", "普拉森舍湾", "Placentia Bay", "N. Placentia Bay"),
    "H31": (-54.68, 47.26, "3Ps", "普拉森舍湾", "Placentia Bay", "W. Placentia Bay"),
    "I34": (-55.14, 47.52, "3Ps", "福琼湾", "Fortune Bay", "Bottom of Fortune Bay"),
    "I35": (-55.78, 47.46, "3Ps", "福琼湾", "Fortune Bay", "N. Fortune Bay"),
}


def main():
    raw_src = (REPO_ROOT / "data" / "raw" / "data.csv") if (REPO_ROOT / "data" / "raw" / "data.csv").exists() else (REPO_ROOT / "data" / "processed" / "nl_herring_2015_2022_valid.csv")
    raw = pd.read_csv(raw_src, low_memory=False)
    dt = pd.to_datetime(raw["CatchDate"].astype(str).str.split(" ").str[0], format="%m/%d/%Y", errors="coerce")
    raw["year"] = dt.dt.year
    raw["L"] = raw["LengthMillemetres"] / 10.0

    s = raw[
        raw["year"].between(2015, 2022)
        & (raw["LengthMillemetres"] > 0)
        & (raw["WholeWeightGrams"] > 0)
        & (raw["GuttedWeightGrams"] > 0)
    ].copy()
    assert len(s) == 9407
    s["nafo_norm"] = s["NafoArea"].astype(str).str.strip().replace({"3PS": "3Ps"})

    # 1. NAFO Division summary (2J, 3K, 3L, 3Ps -> exact n = 9,407, M = 193)
    nafo_rows = []
    for div in ["2J", "3K", "3L", "3Ps"]:
        sub = s[s["nafo_norm"] == div]
        nafo_rows.append(
            {
                "nafo_div": div,
                "n_total": int(len(sub)),
                "M_batches": int(sub["SampleId"].nunique()),
                "n_random": int((sub["SampleType"] == 1).sum()),
                "n_fall": int((sub["SpawnType"] == 1).sum()),
                "n_spring": int((sub["SpawnType"] == 2).sum()),
                "n_unassigned": int((~sub["SpawnType"].isin([1, 2])).sum()),
                "pct_fall": round(100.0 * (sub["SpawnType"] == 1).mean(), 1),
                "pct_spring": round(100.0 * (sub["SpawnType"] == 2).mean(), 1),
                "mean_L_cm": round(float(sub["L"].mean()), 2),
            }
        )
    df_nafo = pd.DataFrame(nafo_rows)
    assert int(df_nafo["n_total"].sum()) == 9407
    df_nafo.to_csv(OUT_DIR / "fig0_nafo_summary.csv", index=False)

    # 2. All 26 coded DFO Statistical Areas (plus 2J uncoded bait batch folded cleanly into O51/2J_S note or separate row)
    s["area_clean"] = s["Area"].fillna("2J_UNCODED").astype(str).str.strip()
    area_rows = []
    for code, (lon, lat, nafo_main, bay_zh, bay_en, sector_en) in AREA_COORDS.items():
        sub = s[s["area_clean"] == code]
        # Note: include the 48 uncoded 2J specimens in 2J Southern Labrador summary row or track separately
        if len(sub) == 0:
            continue
        n_tot = len(sub)
        n_f = int((sub["SpawnType"] == 1).sum())
        n_sp = int((sub["SpawnType"] == 2).sum())
        n_un = int(n_tot - n_f - n_sp)
        area_rows.append(
            {
                "area_code": code,
                "nafo_div": nafo_main,
                "bay_zh": bay_zh,
                "bay_en": bay_en,
                "sector_en": sector_en,
                "lon": lon,
                "lat": lat,
                "n_total": int(n_tot),
                "M_batches": int(sub["SampleId"].nunique()),
                "n_fall": n_f,
                "n_spring": n_sp,
                "n_unassigned": n_un,
                "pct_fall": round(100.0 * n_f / n_tot, 1),
                "pct_spring": round(100.0 * n_sp / n_tot, 1),
                "pct_unassigned": round(100.0 * n_un / n_tot, 1),
                "mean_L_cm": round(float(sub["L"].mean()), 2),
                "zoom_panel": "b_3L" if nafo_main == "3L" else ("c_3Ps" if nafo_main == "3Ps" else "a_north"),
            }
        )

    # Also add the single 2J uncoded batch (n=48, M=1, SampleId=2021154) at S. Labrador offshore
    sub_2j_na = s[s["area_clean"] == "2J_UNCODED"]
    if len(sub_2j_na) > 0:
        n_tot = len(sub_2j_na)
        n_f = int((sub_2j_na["SpawnType"] == 1).sum())
        n_sp = int((sub_2j_na["SpawnType"] == 2).sum())
        n_un = int(n_tot - n_f - n_sp)
        area_rows.append(
            {
                "area_code": "2J*",
                "nafo_div": "2J",
                "bay_zh": "拉布拉多南部",
                "bay_en": "S. Labrador",
                "sector_en": "2J Uncoded",
                "lon": -55.35,
                "lat": 52.85,
                "n_total": int(n_tot),
                "M_batches": int(sub_2j_na["SampleId"].nunique()),
                "n_fall": n_f,
                "n_spring": n_sp,
                "n_unassigned": n_un,
                "pct_fall": round(100.0 * n_f / n_tot, 1),
                "pct_spring": round(100.0 * n_sp / n_tot, 1),
                "pct_unassigned": round(100.0 * n_un / n_tot, 1),
                "mean_L_cm": round(float(sub_2j_na["L"].mean()), 2),
                "zoom_panel": "a_north",
            }
        )

    df_area = pd.DataFrame(area_rows)
    assert int(df_area["n_total"].sum()) == 9407, f"Sum mismatch: {df_area['n_total'].sum()}"
    assert int(df_area["M_batches"].sum()) == 193, f"Batch mismatch: {df_area['M_batches'].sum()}"
    df_area.to_csv(OUT_DIR / "fig0_area_sampling.csv", index=False)

    print("=== NAFO Summary ===")
    print(df_nafo.to_string(index=False))
    print(f"\n[SUCCESS] Exported fig0_nafo_summary.csv & fig0_area_sampling.csv (n={df_area['n_total'].sum()}, M={df_area['M_batches'].sum()})")


if __name__ == "__main__":
    main()
