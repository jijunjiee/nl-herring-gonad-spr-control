# Newfoundland & Labrador Atlantic Herring (2015–2022): Maternal Gonad Hyperallometry, Multi-Model Stock Assessment & Multi-Gear Selectivity Control

**母体性腺超异速与多渔具选择性视角下的数据受限渔业资源评估与捕捞控制——以纽芬兰大西洋鲱（2015–2022 年）为例**

[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/Derived%20Data-CC%20BY%204.0-green.svg)](LICENSE)
[![R 4.5.3](https://img.shields.io/badge/R-4.5.3-276DC3.svg)](environment/software_versions.csv)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B%20(tested%203.13.5)-3776AB.svg)](environment/requirements.txt)

---

## 1. Overview (研究与仓储简介)

This repository archives the complete reproducibility package accompanying the latest manuscript draft on **Newfoundland & Labrador Atlantic herring (*Clupea harengus*, NAFO `2J3KLPs`, `2015–2022`)**, including:

- **Cleaned biological monitoring subset (`2015–2022`, `n = 9,407`, `M = 193` batches)** & **22 processed result tables** (`data/processed/`)
- **All 7 Bayesian MCMC joint posterior draw sets (`S = 7,500` draws each, 3 chains × 2,500 post-burnin iterations, $\hat{R}_{\max} \le 1.014$)** for standard LBB and exact residence-time LBB-Baranov (`data/posteriors/`)
- **All cluster-bootstrap resample collections** (`SampleId`-level resampling: `B = 7,500` life-history pairs, `B = 500` female gonad hyperallometry draws, and `B = 200/year` GTG-LBSPR summaries; `data/bootstraps/`)
- **All 25 frozen Source Data CSVs** underlying **Figures 1–6** and **Supplementary Figure S1** (`data/figure_source_data/`)
- **Portable Python 3.12+ / R 4.5.3 reproduction scripts** with zero hardcoded paths (`scripts/analysis/` & `scripts/figures/`, including built-in `ZH` / `EN` bilingual figure rendering)
- **Final publication-ready Chinese figures** in searchable vector `.pdf` and `600 DPI` `.png` (`figures/`)

---

## 2. Repository Structure (目录结构)

```text
nl-herring-gonad-spr-control/
├── README.md
├── LICENSE                                         # Code: MIT | Derived Data: CC BY 4.0 | DFO Raw Data: OGL-Canada
├── CITATION.cff                                    # Standard citation metadata (GitHub / Zenodo)
├── CHECKSUMS_SHA256.txt                            # SHA-256 integrity manifest for all data & source files
├── environment/
│   ├── requirements.txt                            # Python 3.12+ package requirements
│   ├── r_packages.R                                # R 4.5.3 + JAGS 4.3.2 package installer & checker
│   └── software_versions.csv                       # Frozen exact runtime versions
├── data/
│   ├── raw/
│   │   ├── README_RAW_DATA.md                      # DFO Open Canada download guide & SHA-256 of raw data.csv
│   │   └── data-dictionary.csv                     # Official DFO variable dictionary
│   ├── processed/                                  # Cleaned 2015-2022 dataset + 22 processed analysis tables
│   ├── posteriors/                                 # 7 Bayesian JAGS joint posterior draw CSVs (S = 7,500 each)
│   ├── bootstraps/                                 # SampleId cluster-bootstrap resample collections
│   └── figure_source_data/                         # 25 frozen Source Data CSVs for Figs 1-6 & Fig S1
├── scripts/
│   ├── analysis/
│   │   ├── 01_lifehistory_baseline.py              # Section 2.1-2.2, Table 2, GSI check, B=7,500 LH bootstrap
│   │   ├── 02_lbb_lbspr_assessment.R               # Section 2.3, Table 3, Table S1 A, JAGS S=7,500, GTG B=200
│   │   ├── 03_gonad_allometry_and_gear_control.py  # Section 2.2/2.4/3.4, Table 5, gonad B=500, multi-gear control
│   │   ├── 04_gonad_control_space_and_hcr.py       # Section 3.3.2-3.3.3, Table 4, Table S1 B (unified SPR_gonad)
│   │   └── 05_export_figure_source_data.py         # Exports all 25 frozen CSVs to data/figure_source_data/
│   └── figures/
│       ├── theme_nature_herring.R                  # Shared Nature minimal palette, typography & multi-format exporter
│       ├── plot_fig1_lifehistory.R                 # Figure 1 (ZH / EN)
│       ├── plot_fig2_lbb_annual.R                  # Figure 2 (ZH / EN)
│       ├── plot_fig3_lbspr_annual.R                # Figure 3 (ZH / EN)
│       ├── plot_fig4_kobe.R                        # Figure 4 (ZH / EN)
│       ├── plot_fig5_control_space.R               # Figure 5 (ZH / EN)
│       ├── plot_fig6_gonad_gear.R                  # Figure 6 (ZH / EN)
│       ├── plot_figS1_gsi.R                        # Supplementary Figure S1 (ZH / EN)
│       └── render_all_figures.R                    # One-command batch renderer for all 7 figures
└── figures/                                        # Pre-rendered final ZH publication figures (.pdf + 600 DPI .png)
```

---

## 3. Manuscript-to-File Traceability Matrix (正文图表与文件精确映射表)

### Main & Supplementary Tables (正文表与附表)

| Manuscript Item | Processed Data File(s) | Reproducing Script |
| :--- | :--- | :--- |
| **Table 1** (状态分级与参考点标准) | Literature reference thresholds (Section 2.5) | — |
| **Table 2** (各分组样本特征与生命史参数) | `data/processed/table01_strata_summary.csv`, `table03_weight_length_models.csv`, `table04_vbgf_growth_models.csv`, `table04b_vbgf_anchored_t0_neg150.csv`, `table05_maturity_ogives.csv` | `scripts/analysis/01_lifehistory_baseline.py` |
| **Table 3** (LBB 与 GTG-LBSPR 多模型状态评估) | `data/processed/table10_lbb_posterior_summary.csv`, `table11_lbb_annual_trajectories.csv`, `table12_lbb_gillnet_gaussian.csv`, `table13_lbspr_pooled_stratum_grid.csv`, `table14_lbspr_annual_trajectories.csv`, `data/bootstraps/cluster_boot_gtg_lbspr_summary_B200.csv` | `scripts/analysis/02_lbb_lbspr_assessment.R` |
| **Table 4** (性腺基准 HCR 方案绩效比较 A/B/C 组) | `data/processed/table18_hcr_gonad_comparison.csv` | `scripts/analysis/04_gonad_control_space_and_hcr.py` |
| **Table 5** (性腺修正与多渔具选择性调控对比 A/B/C 组) | `data/processed/table19_spr_mass_vs_gonad_grid.csv`, `table20_fixed_effort_gear_comparison.csv`, `table21_isoyield_gear_comparison.csv` | `scripts/analysis/03_gonad_allometry_and_gear_control.py` |
| **Table S1** (LBB-Baranov 精确停留时间敏感性对照) | `data/processed/table16_lbb_baranov_sensitivity.csv` (Group A), `table18_hcr_gonad_comparison.csv` (`SI_Baranov2019`, Group B) | `02_lbb_lbspr_assessment.R` & `04_gonad_control_space_and_hcr.py` |
| **Section 3.1.1–3.1.2** (渔具幼鱼比例、性腺超异速 $\beta_{\mathrm{gonad}} = 3.890$、采样结构) | `table02_year_gear_sample_structure.csv`, `table06_female_stage_gsi_verification.csv`, `table07_gear_composition_audit.csv`, `table08_gear_immature_audit.csv`, `table09_gonad_hyperallometry.csv`, `table15_annual_sampling_and_diagnostics.csv` | `01_lifehistory_baseline.py`, `02_lbb_lbspr_assessment.R`, `03_gonad_allometry_and_gear_control.py` |

### Main & Supplementary Figures (正文图与附图)

| Figure | Frozen Source Data (`data/figure_source_data/`) | R Rendering Script (`scripts/figures/`) |
| :--- | :--- | :--- |
| **Figure 1** (生命史特征与渔获体长结构) | `fig1a_age_length.csv`, `fig1a_vbgf_curves.csv`, `fig1b_scatter.csv`, `fig1b_curves.csv`, `fig1b_meta.csv`, `fig1c_emp_maturity.csv`, `fig1c_ogive_ribbon.csv`, `fig1d_gear_raw_lengths.csv` | `plot_fig1_lifehistory.R` |
| **Figure 2** (LBB 逐年评估轨迹) | `fig2_lbb_annual.csv` | `plot_fig2_lbb_annual.R` |
| **Figure 3** (GTG-LBSPR 逐年选择性与 SPR) | `fig3_lbspr_annual.csv` | `plot_fig3_lbspr_annual.R` |
| **Figure 4** (多模型 Kobe 风险图与控制路径) | `fig4a_kobe_lbb.csv`, `fig4a_kobe_gtg.csv`, `fig4b_kobe_hcr.csv` | `plot_fig4_kobe.R` |
| **Figure 5** (性腺基准 YPR–SPR 二维安全控制空间) | `fig5ab_curves.csv`, `fig5c_surface_dense.csv`, `fig5c_opt_smooth.csv`, `fig5d_pressure_slices.csv` | `plot_fig5_control_space.R` |
| **Figure 6** (性腺超异速、虚假达标区与多渔具调控) | `fig6a_curves.csv`, `fig6a_emp_stage4.csv`, `fig6a_meta.csv`, `fig6b_spr_grid.csv`, `fig6c_gear_fixed125.csv`, `fig6d_isoyield.csv` | `plot_fig6_gonad_gear.R` |
| **Figure S1** (雌鱼 1–8 期性腺成熟分期 GSI 核验) | `figS1_gsi_raw.csv`, `figS1_gsi_summary.csv` | `plot_figS1_gsi.R` |

### Archived Posterior Draws & Cluster Bootstraps (后验样本与整群自助重抽样集合)

| Category | File | Dimensions | Description |
| :--- | :--- | :---: | :--- |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S0_Pooled_Random_standard.csv` | `7,500 × 13` | Main 2015–2022 random commercial standard LBB posterior |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S0_Pooled_Random_baranov.csv` | `7,500 × 13` | 2015–2022 random commercial LBB-Baranov sensitivity posterior |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S0_Annual_2019_standard.csv` | `7,500 × 13` | 2019 peak-pressure standard LBB posterior (Table 4 Group B) |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S0_Annual_2019_baranov.csv` | `7,500 × 13` | 2019 peak-pressure LBB-Baranov posterior (Table S1 Group B) |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S1_PurseSeine_Random_standard.csv` | `7,500 × 13` | Random purse-seine stratum standard LBB posterior |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S1_PurseSeine_Random_baranov.csv` | `7,500 × 13` | Random purse-seine stratum LBB-Baranov posterior |
| **Posterior (`S = 7,500`)** | `data/posteriors/draws_S3_FallSpawner_Random_standard.csv` | `7,500 × 13` | Fall-spawner stratum standard LBB posterior |
| **Cluster Bootstrap** | `data/bootstraps/cluster_boot_lifehistory_B7500.csv` | `7,500 × 3` | Paired `SampleId` bootstrap (`b_boot`, `Lm50_boot`, `Lm95_boot`) |
| **Cluster Bootstrap** | `data/bootstraps/cluster_boot_gonad_allometry_B500.csv` | `500 × 5` | `SampleId` bootstrap for Stage 4–6 ANCOVA & Stage 4 OLS (`beta_gonad`, `b_gutted`) |
| **Cluster Bootstrap** | `data/bootstraps/cluster_boot_gtg_lbspr_summary_B200.csv` | `9 × 16` | `SampleId` bootstrap (`B = 200`) summary for pooled & annual GTG-LBSPR |
| **Cluster Diagnostics** | `data/bootstraps/cluster_overdispersion_neff.csv` | `12 × 8` | Design effect (`deff`) & effective sample size (`Neff`) by stratum/year |

---

## 4. Quickstart Reproduction (一键复现步骤)

### Prerequisites (环境要求)

- **Python** `>= 3.12` (verified on `Python 3.13.5`):
  ```bash
  pip install -r environment/requirements.txt
  ```
- **R** `4.5.3` + **JAGS** `4.3.2` (required only if re-running MCMC in Step 2):
  ```bash
  Rscript environment/r_packages.R
  ```

### Option A — Fast Figure & Downstream Control-Space Reproduction (~30 seconds, using frozen posteriors)

All `S = 7,500` JAGS MCMC posteriors and `SampleId` bootstrap collections are already frozen in `data/posteriors/` and `data/bootstraps/`. From the repository root:

```bash
# 1. Reproduce female gonad hyperallometry (B=500) & Table 5 multi-gear controls
python scripts/analysis/03_gonad_allometry_and_gear_control.py

# 2. Reproduce unified SPR_gonad control space, Table 4 & Supplementary Table S1 (Group B)
python scripts/analysis/04_gonad_control_space_and_hcr.py

# 3. Export all 25 frozen Source Data CSVs to data/figure_source_data/
python scripts/analysis/05_export_figure_source_data.py

# 4. Render all 7 publication figures (ZH = Chinese submission set; EN = English set)
Rscript scripts/figures/render_all_figures.R ZH
# Rscript scripts/figures/render_all_figures.R EN
```

### Option B — Full End-to-End Pipeline from Raw Biological Records (~15–25 minutes)

*(Optional)* Download the full historical DFO `data.csv` per `data/raw/README_RAW_DATA.md` (or use the included cleaned `2015–2022` subset `data/processed/nl_herring_2015_2022_valid.csv`), then run all five steps sequentially:

```bash
python  scripts/analysis/01_lifehistory_baseline.py
Rscript scripts/analysis/02_lbb_lbspr_assessment.R
python  scripts/analysis/03_gonad_allometry_and_gear_control.py
python  scripts/analysis/04_gonad_control_space_and_hcr.py
python  scripts/analysis/05_export_figure_source_data.py
Rscript scripts/figures/render_all_figures.R ZH
```

---

## 5. Data Provenance & Citation (数据来源与引用)

- **Raw Data Citation**: Fisheries and Oceans Canada (DFO). *Commercial Herring Biological Database – N.L. Region*. Government of Canada Open Data Portal. Available online: <https://open.canada.ca/data/en/dataset/d7ed11f4-81e3-4d55-a51c-89071099f898> (Open Government Licence – Canada).
- **Code & Derived Data Licence**: Analysis/plotting code is released under the **MIT License**; newly derived processed tables, posterior samples, bootstrap collections, and figures are released under **CC BY 4.0**. See [LICENSE](LICENSE).
- **Repository Citation**: See [CITATION.cff](CITATION.cff) (please archive a tagged GitHub release to Zenodo to mint a permanent DOI prior to manuscript publication).
