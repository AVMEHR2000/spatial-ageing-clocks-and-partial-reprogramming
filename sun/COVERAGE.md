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

| Figure | Evidence available here | Still open |
| --- | --- | --- |
| 1 | [Coronal counts](results/mice.csv), [fractions](results/fractions.csv), [composition](results/composition.csv) and Table S7 associations | Image processing, annotations, spatial maps, age trajectories and pathway analyses |
| 2 | [Figure 2b](results/figure2b.csv), [SingleCell comparison](results/clocks.csv) and 14 sagittal comparisons in [Table S12](results/contrasts.csv) | Exact Figure 2c plotting values, six-section pilot in 2d and remaining external validation |
| 3 | All 18 main exercise and OSKM comparisons, 18 restricted comparisons and [regional heat maps](results/intervention_regions.csv) | Embeddings, spatial insets, regional LPS estimates and disease cohorts |
| 4 | [Coronal proximity](results/proximity.csv), [mean effects](results/proximity_summary.csv) and [20 spatial shuffles](results/proximity_permutations.csv) | Full numerical reference for shuffles, graph neural network training and perturbations in 4d–f |
| 5 | Six tests for 5e, k and l and 28 cell counts in Table S16 | Molecular signatures, imputation, pathway tests, imaging and individual cell pairs in 5m |

## Extended Data

| Figures | Status |
| --- | --- |
| 1–3 | Coronal composition uses supplied labels. Raw quality control, external comparisons, marker maps and anatomical annotation remain open. |
| 4 | Gene associations are available. Cluster profiles, trajectory assignments and gene ontology results remain open. |
| 5 | [Neighbourhood sweep and regional checks](REGIONS.md) cover 5a and 5h–j. Mouse overlap and missing regional predictions limit interpretation. Batch, cross-type and enrichment comparisons remain open. |
| 6–8 | Selected sagittal and intervention estimates and [Allen point estimates for 6a, 6b and 8a](ALLEN.md) are available. Regional external validation, cell composition tests and disease or injury analyses remain open. |
| 9–11 | Main coronal matching is available. Additional distance, activation, age and intervention comparisons remain open. |
| 12 | Selected source workbook tests are available. Imputation quality, pathway and imaging checks remain open. |

## Supplementary figures and tables

| Item | Status |
| --- | --- |
| Figures 1–3 | Pathways, trajectory clusters and dissociated-cell comparisons remain open. |
| Figures 4–5 | Clock coefficients and selected distributions are summarized numerically. Complete heat maps, pilot and distribution plots remain open. |
| Figures 6–8 | The ranking in 7b agrees. Panel 7a and remaining robustness checks in 6 and 8 remain open. |
| Tables S1–S5 | Panel identity and final coronal sample counts checked. Earlier filtering, imaging and marker classification remain open. |
| Tables S6–S7 | 90 coronal composition rows and 3,960 gene associations agree. Other composition rows and trajectory labels remain open. |
| Tables S8–S9, S11, S13 | Gene ontology analyses remain outside this release. |
| Table S10 | All [4,200 published coefficients](results/agreement.csv) agree within 10⁻¹⁰. |
| Table S12 | [Sun cohort checks](results/followup_checks.csv) and [Allen checks](results/allen_checks.csv) together cover 76 of 130 main estimates, 44 of 56 mean-imputation estimates and 52 of 56 filtered estimates. The remaining 54, 12 and 4 estimates are open. See [the Allen analysis](ALLEN.md) for the repeated donor label and sensitivity to grouping. |
| Tables S14–S16 | All 252 coronal pair counts and tests, 214 numerical effects, 38 omitted effects, two coronal means and 28 near counts agree. Remaining cohorts and downstream expression analyses remain open. |

An exact table match measures computational reproducibility conditional on the supplied data. Generalization to another laboratory requires a separate cohort with comparable gene coverage, cell labels and animal identifiers. The Allen comparisons are sensitive to spatial grouping and do not test neural stem cells or neuroblasts.
