# Which results can be reproduced from this repository?

This guide covers [Sun et al., Nature (2025)](https://doi.org/10.1038/s41586-024-08334-8), the [supplementary figures](https://pmc-oa-opendata.s3.amazonaws.com/PMC11798877.1/41586_2024_8334_MOESM1_ESM.pdf) and the [supplementary tables](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08334-8/MediaObjects/41586_2024_8334_MOESM4_ESM.zip). The starting point is the [processed MERFISH release](https://zenodo.org/records/13883177). Each row below describes the evidence included here. A missing comparison means the repository cannot yet establish agreement. The four Sun cohorts and the separate [Allen validation data](ALLEN.md) are reported separately.

## What changes with the gene panel?

Sun et al. repeated several analyses with 220 genes to reduce the potential influence of transcripts assigned to neighbouring cells. We checked the [80 excluded genes](excluded_genes.json) against both the [cross-validation](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/train_clocks/cv_train_clock.py) and [full training](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/train_clocks/full_train_clock.py) scripts. The remaining genes agree with Table S7. The underlying Vizgen spillover metric was internal to the original study.

![Median age differences and standardized proximity effects for the two panels](results/filtered.png)

**Intervention.** Subtracting the control median from the OSKM median gives the following differences in predicted age. The same four older mice per arm contribute to both panels. The point estimates below come from the refits. Intervals in brackets are the published 95% bootstrap intervals in months.

| Target | 300 genes | 220 genes | Change towards zero |
| --- | ---: | ---: | ---: |
| NSC | −2.72 [−7.25, 3.26] | −1.83 [−6.94, 5.13] | 0.89 months |
| Neuroblast | −2.81 [−7.54, 6.88] | −1.56 [−5.15, 3.90] | 1.25 months |

The estimates are smaller with 220 genes. All four intervals allow a lower or higher median predicted age in the OSKM group. Neither the published nor the [recalculated intervals](results/filtered_contrasts.csv) test the difference between panels. Restricting the panel also changes which biological information the model can use.

**Proximity.** In the coronal cohort, the mean standardized difference near NSCs moved from −0.316 to −0.069 across nine eligible target types. NSCs still ranked last when ordered from the largest to smallest mean effect. The mean near neuroblasts moved from −0.155 to +0.006 across eleven types. All 18 positions agree with the [order printed in Supplementary Figure 7b](figure_s7b.json). The figure does not supply exact numerical means.

The aggregate conceals a different pattern within the two neural cell types. For **neuroblasts near NSCs**, the standardized difference moved from −0.055 to −0.139. For **NSCs near neuroblasts**, it moved from −0.351 to −0.420. These compare different sets of cells. Both use a pooled standard deviation recalculated under each panel. The units differ from the months in the intervention table. Cell-level comparisons do not account for dependence within mice or establish causal effects.

[All 252 near and far comparisons](results/filtered_proximity.csv) · [Averages by nearby type](results/filtered_summary.csv) · [Comparisons with 300 genes](results/proximity.csv)

## How the checks work

1. **Gene expression.** For Table S7, average the original log-normalized expression within mouse and cell type. Calculate the Spearman correlation with mouse age, its two-sided p-value and the Fisher-transformed interval using 20 mice. All four quantities agree within 10⁻¹⁰ in each of [3,960 comparisons](results/gene_age.csv). This check covers the association columns only.
2. **Restricted clocks.** Return to linear expression, select 220 genes, rescale to a sum of 250 and take log1p again. Twelve coronal cells have no remaining counts and start smoothing at zero. None are NSCs or neuroblasts. Refit all [18 clocks](results/filtered_clocks.csv) using the same 20-neighbour graph rule and mouse holdouts. To check the neural fits, normalize the retained counts directly from the H5AD and compare the optimized solver with LassoCV. The maximum difference in [40 held-out folds](results/filtered_validation.csv) was below 4 × 10⁻¹² months between solvers. The direct calculation also checks the saved correlation and mean absolute error for each type within 10⁻⁸.
3. **Transfer.** Use the [full coronal fits](results/filtered_parameters.csv) for the exercise and partial reprogramming cohorts, retaining the original control-age adjustment and whole-mouse bootstrap. [Mouse summaries](results/filtered_mice.csv) include cell counts. Compare point estimates to Table S12 at three significant figures. Sheet 4 does not assign panel IDs. The CSV uses 3d and 3e to identify the corresponding cohorts. The match count excludes bootstrap limits.
4. **Proximity.** Recalculate the near and far sets from positions and compare counts against the original analysis for every pair. Centre held-out predicted ages by mouse and target cell type. Average eligible standardized differences with equal weight per target. The test against Table S16 concerns the numbers of cells near NSCs and T cells only.

## Which statistical test reproduces Figure 5?

The [Figure 5 source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08334-8/MediaObjects/41586_2024_8334_MOESM5_ESM.xlsx) gives two summaries per mouse. We aligned them by animal identifier and ran both two-sided tests. For STAT1 in Figure 5e, the [figure legend](https://www.nature.com/articles/s41586-024-08334-8/figures/5) and [notebook 6E](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c) use the paired Wilcoxon signed-rank test. The [Results text](https://www.nature.com/articles/s41586-024-08334-8) names the Mann–Whitney U test. The paired calculation recovers all four printed values to two significant figures.

| Panel and protein | Region | Mice | Printed p | Paired Wilcoxon p | Mann–Whitney p |
| --- | --- | ---: | ---: | ---: | ---: |
| 5e STAT1 | CC | 8 | 0.016 | 0.01563 | 0.06496 |
| 5e STAT1 | CTX | 8 | 0.0078 | 0.00781 | 0.00016 |
| 5e STAT1 | STR | 7 | 0.078 | 0.07813 | 0.38287 |
| 5e STAT1 | VEN | 8 | 0.0078 | 0.00781 | 0.19487 |
| 5k CD9 | VEN | 5 | 0.0079 | 0.06250 | 0.00794 |
| 5l CPT1A | VEN | 5 | 0.016 | 0.06250 | 0.01587 |

For CD9 and CPT1A, the Mann–Whitney calculation recovers both printed values. That test treats the two groups as independent, although mouse IDs recur and the workbook contains normalized measurements. With five pairs and five positive differences, 0.0625 is the smallest possible two-sided exact signed-rank p-value. We show both calculations to clarify the dependence on the test. The alternative calculation is a diagnostic. These [six comparisons](results/figure5_intensity.csv) start from summarized intensities. Image segmentation, normalization from raw measurements and cell selection remain unverified.

## Main figures

See [verification methods and limits](VERIFICATION.md) for tolerances, sources, computational choices and rerun instructions. Numerical tests, figure reconstructions and comparisons with archived notebook output answer different questions. A plot rebuilt using released annotations does not independently establish those annotations.

| Figure | What the data support | What remains unresolved |
| --- | --- | --- |
| 1 | [Spatial maps](extended/results/maps.png), [section labels](extended/results/sections_celltypes.png), fractions, composition and gene trends from the supplied matrices. | Original imaging, segmentation, cell calls and manual region boundaries. Of 23,760 trajectory classes, 107 differ. |
| 2 | All 108 printed values in [2b](results/figure2b.csv), [SingleCell comparison](results/clocks.csv), and 14 sagittal comparisons in 2e. | Exact 2c plotting values and the six-section pilot in 2d. The pilot estimates agree with archived output only. |
| 3 | [Intervention embeddings](extended/results/conditions.png), 18 main and 18 filtered contrasts, [regional estimates](results/intervention_regions.csv), [Allen LPS](extended/results/allen_regions.csv), [Zeng](extended/results/zeng_regions.csv) and [Kukanja](extended/results/kukanja_regions.csv) calculations. | Injury labels and regional assignments, exact plotted values in external heat maps and selected spatial insets. |
| 4 | [Coronal effects](results/proximity.csv) and [20 spatial shuffles](results/proximity_permutations.csv). Two [GIN refits](VERIFICATION.md#figure-4ef) recover opposite NSC and T-cell directions. | Original shuffles, graph files, trained weights and exact perturbation counts and distributions. |
| 5 | [Measured genes](extended/results/figure5_genes.csv), [locations](extended/results/sections_locations.png), [niche markers](extended/results/sections_niche.png), [Stat1](extended/results/sections_Stat1.png), [Gamt](extended/results/sections_Gamt.png), six tests from summary data and 28 proximity counts. | Imputed expression, calibration and signatures, pathway tests on imputed genes, microscopy and QuPath measurements, and the individual cell pairs in 5m. |

## Extended Data

| Figure | Evidence and limits |
| --- | --- |
| 1 | [Final measurements](extended/results/filtered_qc.csv), [filter counts](extended/results/filter_steps.csv) and [expression quantiles](extended/results/expression_quantiles.png). Upstream raw quality control and full external comparison remain open. |
| 2 | [Marker heat maps](extended/results/markers.png) and supplied cell labels. No de novo cluster validation. |
| 3 | [Cortical markers](extended/results/cortex_markers.csv) and regional composition. Manual boundary tracing is unverified. |
| 4 | [3, 9 and 15 clusters](extended/results/cluster_profiles.csv) and [membership](extended/results/membership.png). [Panel c](extended/results/go_ed4c.png) agrees on 243 occupied or blank tiles conditional on the published pathway tables. |
| 5 | [Neighbourhood sweep and regional predictions](REGIONS.md), [batch transfer](extended/results/batch_transfer.csv), [within batch](extended/results/cv_batch.csv), [cross-type predictions](extended/results/cross_type.csv) and [GO tiles](extended/results/go_image_checks.csv). Panels e and f agree on 1,064 tile states. The 28-mouse dissociated-cell predictions in d are missing. |
| 6 | [Allen](ALLEN.md), [22 cerebellum and olfactory bulb estimates](extended/results/sagittal_checks.csv) and [Ximerakis](extended/results/ximerakis.csv). The 22 use notebook values as reference. Full prediction densities and every interval remain unchecked. |
| 7 | [Released UMAP coordinates by arm](extended/results/conditions.png). All 66 [two-sided mouse-level Mann–Whitney comparisons](extended/results/intervention_composition.csv) agree with the displayed nominal p-value or NS label. No new embedding was fitted. |
| 8 | [Allen expression](extended/results/allen_expression.csv) matches all 16 group sizes and the eight p-value annotations in b. Seven p-values are below 10⁻²⁰, including numerical underflow. The OPC comparison in VEN gives 0.00868. [Zeng](extended/results/zeng.csv) matches all four primary contrasts. Other external maps have incomplete numerical references. |
| 9 | [Levene tests](extended/results/equal_variance.csv), [regions](extended/results/regional_proximity.csv), [age groups](extended/results/age_proximity.csv), [distance gradients](extended/results/distance_gradients.csv). Two injury comparisons prevent a complete rerun of 9f. |
| 10 | [Activation tests](extended/results/activation.csv) give 0.95 and 0.39 as printed. Microglia have 16 near and 15 far, reversed relative to the caption. Oligodendrocytes have 64 in each set. [Histogram bins](extended/results/activation_histograms.csv) and effect sizes were computed. Exact densities and heat-map values are unavailable. |
| 11 | [Exercise](extended/results/exercise_effects.csv) and [reprogramming](extended/results/reprogramming_effects.csv) means calculated. Independent cutoff discrepancies remain. |
| 12 | [Old Allen mice](extended/results/allen_old_proximity.csv) give mean T-cell effects of +0.499 in controls and −0.018 with LPS. The reference is graphical. Measured Ifng is available. The full imputation, pathway and histology checks remain open. |

## Supplementary figures

| Figure | Evidence and limits |
| --- | --- |
| 1 | [Increasing](extended/results/go_s1a.png) and [decreasing](extended/results/go_s1b.png) pathways recover all 91 printed row labels in order from the published tables. [Subregion comparison](extended/results/regional_expression.png) includes alternate normalizations. |
| 2 | [Gene assignments](extended/results/trajectories.csv) and [nine profiles](extended/results/profiles_9.png). Selected heat maps remain approximate because assignments differ. |
| 3 | The 28-mouse prediction files used by notebook 3A are missing. The separate Ximerakis comparison cannot substitute for them. |
| 4 | The [coefficient map](extended/results/coefficient_heatmap.png) uses all 4,200 checked values. Layout is redrawn. |
| 5 | Coronal and sagittal predictions calculated. Pilot data and the full distribution plots are missing. |
| 6 | [Four marker proportions among 1,042 T cells](extended/results/t_cell_markers.csv) and [alternative matching, batch and unsmoothed analyses](extended/results/proximity_variations.csv). Full pseudobulk sensitivity is outstanding. |
| 7 | [Measured-gene comparisons](extended/results/spillover.csv), [refitted clocks](extended/results/cv_filtered.csv) and [filtered contrasts](results/filtered_contrasts.csv). All 18 ranked positions in 7b agree. Original spillover measurement remains unavailable. |
| 8 | [Ring-restricted and distance comparisons](extended/results/distance_gradients.csv) calculated. Full numerical agreement under all matching variants is unverified. |

## Supplementary tables

| Table | What was established |
| --- | --- |
| S1 | All four datasets contain the 300 panel genes. Gene selection rationale and probe design were taken as given. |
| S2 | All 12 [pooled final-cell means](extended/results/filtered_qc.csv) differ from the table. Processing stage and aggregation require clarification. The other eight measures need image or transcript masks. |
| S3 | The 50 published filtering sequences are non-increasing. All 50 final counts match. Intermediate exclusions cannot be independently recovered from retained cells. |
| S4 | All 50 final sample sizes, ages, cohorts and slide IDs match across 4,230,943 cells. |
| S5 | Compared the annotation lists with the release. The sagittal data also contain Unknown. Marker thresholds and manual calls are unverified. |
| S6 | All 90 [coronal](extended/results/aging_coronal_composition.csv) and 17 [sagittal](extended/results/aging_sagittal_composition.csv) rows agree within 10⁻¹⁰. |
| S7 | All 3,960 [gene associations](extended/results/gene_age.csv) agree within 10⁻¹⁰. Of 23,760 trajectory classes, 23,653 agree. |
| S8, S9, S11, S13 | [Recalculation](extended/results/go_reconstruction.csv) recovers 3,256, 1,043, 2,974 and 499 records respectively. [Text filtering](VERIFICATION.md#gene-trajectories-and-pathways) accounts for 35 more hits under numeric filtering. |
| S10 | All [4,200 published coefficients](results/agreement.csv) agree within 10⁻¹⁰. |
| S12 | [200 of 242 point estimates](extended/results/s12.csv) match at three significant figures, including repeated rows. The other 42 are pilot estimates. Saved notebook agreement does not count as a data rerun. |
| S14 | All 252 comparisons agree for counts and tests, with 214 populated effects and 38 blanks. |
| S15 | [13 of 15 estimates](extended/results/s15.csv) agree within 0.0001. Two Androvic entries lack the required cell and injury labels. |
| S16 | All 28 near-cell counts match. This does not verify imputation or downstream pathway claims. |

Agreement with the published analysis is conditional on the measurements and preprocessing supplied by the authors. In particular, these checks cannot establish restored cellular function or independent replication of OSKM effects.
