# Data compilation

## Environmental surveillance

Bo et al. (2025) reported average provincial influenza A NAPR in [Table 1](https://doi.org/10.1186/s40249-025-01304-w). The provincial values and regional groupings follow that table. The source labels Xizang and Yunan correspond to Tibet and Yunnan in the analysis. The national total of 64,599 environmental samples describes the surveillance study. Province-specific denominators and the detailed pooling rule were unavailable. Published percentages, including reported zeros, were retained.

Regional monthly percentages were transcribed directly from supplementary tables 1 (South) and 2 (North). The four columns follow the original FluA, H5, H7 and H9 series. They are separate reported percentages and should be used as supplied. The regional data cover January 2019 through October 2023. No November or December 2023 rates were imputed.

Source attribution: Hong Bo et al., *Characterization of the avian influenza viruses distribution in the environment of live poultry market in China, 2019–2023*, Infectious Diseases of Poverty 14, 36 (2025). [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Table layout, region labels and variable names were standardized.

## Reported human infections

The authors compiled case records from the Hong Kong Centre for Health Protection (CHP) Avian Influenza Report series. They manually searched the Global Flu Info Network (FIC) for relevant subtype reports and publications and consulted World Health Organization updates for corresponding reports. Where available, symptom-onset date, location, subtype, age and sex were compared to identify reports describing the same patient. The additional sources served as cross-checks. The authors completed their last verification on 1 December 2026.

Cases were grouped by the province recorded in the compilation, reported subtype and month of symptom onset. The provincial series covers onsets from 1 January 2019 through 31 December 2023. All groups in the final case compilation have a province, onset month and subtype. The release contains only the aggregate counts needed for the analyses. The monthly grids include zero counts for combinations with no recorded cases. The provincial and monthly subtype files use the same nine subtype labels.

## Provincial inputs

Annual year-end resident populations were summed over 2019–2023 to approximate cumulative person-years. Reported incidence equals the five-year case count divided by cumulative person-years and multiplied by 10,000,000. The analysis file retains incidence at six decimal places.

Each of the 12 covariates has five annual values per jurisdiction. Where a ratio was required, it was calculated within year before averaging. The provincial file stores the original analysis values before model-specific transformations. Small differences in the last decimal places can arise when averaging the annual inputs. Climate values use equal weights for the twelve monthly provincial summaries in each year. Mean precipitation is the mean monthly total. Relative humidity was available only for 2019–2020 and was excluded from the five-year predictor set.

## Spatial inputs

Each point lies within the largest polygon component of its province. The Albers equal-area projection used the following parameters.

```text
+proj=aea +lat_1=25 +lat_2=47 +lat_0=0 +lon_0=105 +datum=WGS84 +units=m +no_defs
```

For each graph, start with a zero matrix indexed by all 31 province codes in the order of the provincial file. Set the entry at row `from_code` and column `to_code` to the supplied weight. The file excludes diagonal entries. A row with no neighbors remains zero.

| Graph | Construction | Use |
| --- | --- | --- |
| knn5 | Symmetric union of five nearest neighbors in projected Euclidean distance, followed by row standardization | Primary spatial analyses |
| knn6 | Same procedure with six nearest neighbors | Bivariate and local sensitivity analyses in Table S36 |
| queen | Shared boundary or vertex, with a 0.01 m snapping tolerance. Hainan remains isolated | Global sensitivity analysis |
| inverse_distance | Reciprocal Euclidean distance to each of the other 30 provinces, normalized by row | Global sensitivity analysis |

For local Getis–Ord Gi*, recover the binary adjacency from the positive entries of the selected nearest-neighbor graph, include the focal jurisdiction on the diagonal, then row-standardize. For the spectral analysis use the symmetric part of the original knn5 matrix, (W + Wᵀ)/2, without further row standardization.
