# Supporting Materials: Newfoundland Atlantic Herring (2015–2022)

Supporting data, analysis outputs, figure source data, and reproducible code for the manuscript:

> **Data-Limited Stock Assessment and Harvest Control Under Maternal Gonad Hyperallometry and Multi-Gear Selectivity: A Case Study of Newfoundland Atlantic Herring**  
> Junjie Ji and Baochao Liao (Shandong University, Weihai, China)

## Contents

- `data/raw/` — DFO Open Canada download guide and official variable dictionary (`Commercial Herring Biological Database – N.L. Region`, 2015–2022).
- `data/processed/` — Cleaned biological dataset (`n = 9,407`, `M = 193` batches) and processed summary tables.
- `data/posteriors/` — LBB and LBB-Baranov Bayesian MCMC joint posterior draw sets (`S = 7,500` draws each).
- `data/bootstraps/` — Batch-level (`SampleId`) cluster-bootstrap resample collections and diagnostics.
- `data/figure_source_data/` & `data/geo/` — Source data tables and spatial layers underlying Figures 1–7 and Supplementary Figure S1.
- `scripts/` — Reproducible Python 3.12+ and R 4.5.3 scripts for all analyses and figure generation.
- `figures/` — Finalized manuscript figures (`Figure1`–`Figure7` and `FigureS1`).
- `environment/` — Python and R package versions and setup files.

## License

Code is released under the MIT License; derived data tables and outputs are released under CC BY 4.0 (see [LICENSE](LICENSE)). Raw biological records are publicly available from Fisheries and Oceans Canada under the Open Government Licence – Canada.
