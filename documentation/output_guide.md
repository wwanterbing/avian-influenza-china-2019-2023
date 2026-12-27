# Manuscript output guide

Paths below are relative to `results/`. The CSVs contain numerical estimates at analysis precision. Article tables may display rounded values, translated labels or subsets of columns. The source tables and data dictionary record study inputs. The data files do not contain case-level identifiers.

| Article item | Output or source | Reading the result |
| --- | --- | --- |
| Table 1 | spatial/global.csv | Global Moran estimates by outcome and weight. Use Permutation_P for the two-sided permutation result. |
| Table 2 | models/coefficients.csv | Primary rows. The effect is a fractional-logit coefficient for NAPR and an incidence rate ratio for cases. The intervals use HC3. |
| S1 | spatial/rank_association.csv | Paired-province bootstrap and conventional test, followed by singleton MSR. The interval is the conventional interval. |
| S2–S3 | spatial/local.csv | Select k = 5. Each table uses one local statistic. NS includes every nonsignificant province. BH adjustment is separate for each outcome and statistic. |
| S4 | spatial/weight_checks.csv | Counts are undirected edges. The input file lists both orders. |
| S5 | spatial/bandwidth.csv and spatial/ellipses.csv | Kernel bandwidths and ellipse axes in km. Province names for weighted centers require the boundary layer. |
| S6 | spatial/residual_moran.csv | Pearson residuals from the fitted fractional-logit, Poisson and NB2 models. |
| S7 | documentation/data_dictionary.csv, data_sources.csv and annual_inputs.csv in the input package | Covariate definitions and data sources. Reasons for retaining predictors are described in the manuscript. |
| S8 | screen/full_vif.csv | Full set of 12 candidates. |
| S9–S11 | lasso/settings.csv, stability.csv, frequency.csv | First split, stability and selection frequencies. Multiply selection fractions by 100 for percentages. |
| S12–S13 | ridge/coefficients.csv and ridge/performance.csv | Full-data coefficients for the first tuning split and held-out performance across repeats. |
| S14–S15 | screen/unadjusted.csv | Unadjusted rank correlations. Cases denotes the incidence endpoint for this screen. |
| S16–S17 | models/coefficients.csv and models/vif.csv | Temperature replacement rows and model-specific VIFs. |
| S18–S19 | models/count_fits.csv, poisson_check.csv, residuals.csv and family_coefficients.csv | Dispersion, simulation test, residual deviance, degrees of freedom and NB2 coefficients. |
| S20 | models/all_intervals.csv | HC3, model-based Wald and percentile bootstrap limits. |
| S21–S22 | models/loo.csv, diagnostics.csv, residuals.csv, bootstrap.csv and bootstrap_fits.csv | Exponentiate case-model deletion coefficients for rate ratios. Influence flags use 4/n and 2p/n. |
| S23 and S29 | brt/parameters.csv | Primary and temperature settings selected on the full data. |
| S24 and S30 | brt/performance.csv | Use design cv for ten repeats of five-fold outer testing. |
| S25 | brt/importance.csv | Use design cv. Ranked-first frequency equals ranked_first divided by fits. |
| S26 | brt/performance.csv | Use design lopo for pooled held-out predictions. |
| S27 | brt/performance.csv | fixed scores all 31. common30 scores those same fits after excluding Jiangxi from evaluation. without_jiangxi excludes Jiangxi from fitting and evaluation. |
| S28 | brt/importance.csv | Compare fixed and without_jiangxi. |
| S31–S32 | clusters/solutions.csv and clusters/within.csv | Co-clustering estimates use joint inclusion counts. Within-cluster probability is undefined for a singleton. |
| S33 | clusters/log_cross.csv and clusters/log_population.csv | Membership after matching labels by maximum agreement. |
| S34 | clusters/sensitivity.csv | Compare partitions at the same K. |
| S35 | README.md, documentation/data_processing.md, documentation/data_sources.csv in the project root | Time windows and provenance. |
| S36 | spatial/bivariate.csv, overlap.csv and local.csv | Direction A is focal environmental NAPR against neighboring incidence. Direction B reverses these variables. The two comparisons are Holm-adjusted within k. Overlap is descriptive. |

## Figure scripts

- `R/09_figures.R` draws Figures 1 and 5 and Figures S1, S2, S4 and S7–S19. The input estimates are in descriptive, screen, lasso, models, ridge, brt and clusters.
- `R/10_maps.R` draws Figures 2–4 and 6 and Figures S3, S5 and S6. The choropleth and subtype symbols use different measures. Kernel density and ellipse weights use NAPR and human incidence separately. Hainan's incidence hot spot reflects the neighborhood even though its own reported count is zero.

## Computation

The numerical workflow runs from the project root. R/00_common.R defines the mapping between CSV names and internal model terms. R/01_descriptive.R validates denominators, covariate means and case totals. R/02_weights.R checks each graph. R/03_models.R fits the regression and penalized models. R/04_spatial.R runs the randomization tests and spatial summaries. R/05_clusters.R performs clustering and sensitivity checks. R/06_brt.R tunes and fits boosted trees, and R/07_brt_summary.R summarizes held-out results. R/08_validate.R compares selected quantities with the manuscript and analysis archive.

Missing entries in output tables can indicate a statistic that does not apply, a singleton group or a grid point beyond a training range. The supported column in brt/curves.csv gives the number of supported fits at each point. Partial dependence describes fitted responses. The ribbons summarize variability among overlapping fits.
