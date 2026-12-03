# Raw Dataset Provenance & Access Guide (原始数据溯源与获取指引)

## 1. Official Source (官方来源)

- **Dataset Title**: *Commercial Herring Biological Database – Newfoundland and Labrador (N.L.) Region*
- **Data Publisher**: Fisheries and Oceans Canada (DFO)
- **Official Portal URL**: <https://open.canada.ca/data/en/dataset/d7ed11f4-81e3-4d55-a51c-89071099f898>
- **Licence**: Open Government Licence – Canada (<https://open.canada.ca/en/open-government-licence-canada>)
- **Included Metadata**: `data-dictionary.csv` (official field definitions from DFO Open Canada)

## 2. File Verification (原始文件校验)

Download the full biological monitoring CSV from the portal above and save it as `data/raw/data.csv` if you wish to audit the full historical extract from scratch:

- **Full raw file rows**: `230,556` records (17 columns)
- **SHA-256 (`data.csv`)**: `74a2c7707cc364e25ea704ead08df5b54f7e06c29f088cf49e6fda7e278cb586`

## 3. Study Time Window & Included Cleaned Subset (研究时间窗与随库附带子集)

Per Section 2.1 of the manuscript, the study analyzes the **`2015–2022`** Newfoundland & Labrador commercial monitoring window (`2016` had no sampling; single-batch `2023` records are excluded). Applying the exact deterministic filter:

```text
year in [2015, 2022]
AND LengthMillemetres > 0
AND WholeWeightGrams > 0
AND GuttedWeightGrams > 0
```

yields **`n = 9,407` valid individual records across `M = 193` independent `SampleId` batches** (of which `n = 8,663`, `M = 178` are random commercial samples `SampleType == 1`).

To make this repository lightweight and immediately runnable after `git clone` without downloading the 15.4 MB historical 1965–2023 archive, the exact filtered `2015–2022` valid subset is included at:

- `data/processed/nl_herring_2015_2022_valid.csv` (`9,407` rows, redistributed with attribution under the Open Government Licence – Canada).

All analysis scripts automatically read `data/raw/data.csv` when present, and otherwise fall back seamlessly to `data/processed/nl_herring_2015_2022_valid.csv`.
