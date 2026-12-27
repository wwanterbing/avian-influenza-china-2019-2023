# Avian influenza surveillance in mainland China, 2019–2023

This dataset links reported human avian influenza cases with environmental influenza A nucleic acid positivity rates (NAPR) and ecological covariates across 31 provincial-level jurisdictions. The provincial analysis covers January 2019 through December 2023. The monthly comparison ends in October 2023, the last month in the published regional environmental series.

## Reproduce the analyses

Run the scripts from the directory containing this file. The analyses start with the seven UTF-8 CSV files in `data/`. They require no original workbooks, individual case reports, saved model objects, online services or boundary downloads. The scripts do not install software.

Tested on Windows with R 4.5.2. See [tested package versions](documentation/tested_versions.csv). Use these versions for numerical comparisons, particularly for gbm, glmnet and spdep. The following R commands install missing dependencies from your configured repository, which may offer different versions.

```r
pkgs <- read.csv("documentation/tested_versions.csv")
analysis <- subset(pkgs, use == "analysis")$package
missing <- analysis[!vapply(analysis, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
```

In a terminal at the project root, run

```sh
Rscript --vanilla run_all.R
```

Alternatively, in a fresh R session at the project root, run `source("run_all.R", encoding = "UTF-8")`. One worker is the default. To run independent analysis tasks in parallel, set the environment variable `IDP_WORKERS` to an integer from 2 to 4 before the run. All local permutation tests run serially. Allow time for nested model selection, repeated cross-validation and resampling.

The run writes new results under `results/`. Subsequent runs replace prior tabular output in that directory. A completed analysis writes `PASS` to `results/status.txt`. Review `results/validation.csv` for the 120 individual checks, the values obtained and their tolerances. The validation references are read only after estimation. Package and platform differences can affect optimization, tied rankings and Monte Carlo results. Inspect any discrepancy before interpreting the outputs.

- [Guide to manuscript tables and figures](documentation/output_guide.md)
- [Definitions, attribution and preparation](documentation/data_processing.md)
- [Tested software](documentation/tested_versions.csv)

### Figures

Install missing plotting dependencies using the same commands as above with `use == "plotting"`. After a successful analysis, run the following steps as separate R processes.

```sh
Rscript --vanilla R/09_figures.R
Rscript --vanilla R/10_maps.R "data/china_provinces_source.geojson"
```

The first command produces 18 analytical PDF figures. The second produces seven maps or map composites as vector PDFs and 600 dpi PNGs in a time-stamped output folder. The plots reproduce the analysis content. Styling, annotations and spacing may differ from the submitted artwork. Arial and a Cairo-capable R installation are recommended for the maps.

For the map command, provide the provincial GeoJSON from the [DataV map source](https://geo.datav.aliyun.com/areas_v3/bound/100000_full.json) subject to the provider's terms. The original layer is not redistributed. The script accepts a local path as its first argument. The file used for verification has SHA-256 `206cf7fd5acba4bb08d9586899acc144cea2b29d9e93ff70f93895c5e5ffde77`. An updated layer can change boundary geometry. The analysis uses the archived representative points and edge weights in this package.

### Diagnostic messages

Queen contiguity leaves Hainan isolated, yielding two components. The global statistic retains all 31 jurisdictions and uses zero spatial lag for this island. The tested spdep version also reports serial execution when no permutation cluster is set. These messages are expected for this design.

## Data files

All files in [data](data/) are UTF-8 CSV files with a header row and decimal points. Use `province_code` to join provincial tables. Percentages are on the 0–100 scale. No missing values are encoded as zero.

| File | Row unit | Rows | Main use |
| --- | --- | ---: | --- |
| [provincial_data.csv](data/provincial_data.csv) | Province | 31 | Five-year NAPR, human cases, cumulative person-years, incidence and 12 covariates |
| [annual_inputs.csv](data/annual_inputs.csv) | Province × year | 155 | Population and annual values for the 12 covariates |
| [provincial_subtypes.csv](data/provincial_subtypes.csv) | Province | 31 | Cumulative counts in nine human subtype categories |
| [monthly_regional.csv](data/monthly_regional.csv) | Region × month | 116 | Environmental FluA, H5, H7 and H9 NAPR and reported human case counts |
| [monthly_subtypes.csv](data/monthly_subtypes.csv) | Human subtype × month | 522 | National counts by reported human subtype |
| [spatial_points.csv](data/spatial_points.csv) | Province | 31 | Representative points in projected metres |
| [spatial_weights.csv](data/spatial_weights.csv) | Graph × ordered pair with positive weight | 1,486 | Spatial weights for the analyses reported in the manuscript |

## Reading the counts

The 31 provincial totals sum to **136 cases**. The two monthly files describe the **same 132 cases** over 58 months, grouped either by region (8 North, 124 South) or by subtype. Do not add the two series. Four cases with onset in November or December 2023 contribute to the provincial totals. A zero count means no reported case in that group in the compiled series.

## Documentation

- [Field definitions, units and source codes](documentation/data_dictionary.csv)
- [Sources and references](documentation/data_sources.csv) — multiple source codes in the dictionary are separated by a vertical bar.
- [Province-level NAPR source rows](documentation/napr_provenance.csv)
- [Data compilation and spatial conventions](documentation/data_processing.md)

The dataset contains aggregate observations. It excludes individual case histories, source documents and raw geographic layers. Refer to the original providers for their terms of use and cite the relevant sources when reusing these data.
