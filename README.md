# Spatial ageing clocks and partial reprogramming in the mouse brain

How much does local gene expression help predict age in a mouse whose cells were held out of training? When the same clocks are applied to other mice, how much do predicted ages differ after exercise or partial reprogramming?

This analysis reproduces the coronal cell composition and age prediction results of [Sun et al., *Nature* 638, 160–171 (2025)](https://doi.org/10.1038/s41586-024-08334-8). It starts with 1,453,144 cells from 20 mice aged 3.4 to 34.5 months. The original study measured 300 genes and assigned each cell to one of 18 cell types.

## Predicting age in held-out mice

For every cell type, the clock using SpatialSmooth had a higher correlation with age and a lower mean absolute error than the clock using each cell’s expression alone. The median of the 18 correlations rose from 0.361 to 0.787. The median of the 18 mean absolute errors fell from 8.04 to 5.00 months.

![Correlation and mean absolute error with and without smoothing across 18 cell types](sun/results/clock_performance.png)

| Cell type | SingleCell correlation | SpatialSmooth correlation | SingleCell error | SpatialSmooth error |
| --- | ---: | ---: | ---: | ---: |
| Neural stem cell (NSC) | 0.506 | 0.787 | 5.56 months | 4.14 months |
| Neuroblast | 0.523 | 0.774 | 6.31 months | 4.46 months |

These correlations use all held-out cells. A separate calculation gives each mouse one value, the median predicted age of its cells of a given type. For SpatialSmooth, the correlation between those medians and actual age was 0.940 for NSCs and 0.938 for neuroblasts.

[All clock estimates](sun/results/clocks.csv) · [Predictions by mouse](sun/results/mouse_predictions.csv) · [Figure 2b comparisons](sun/results/figure2b.csv)

## Cell composition across ages

Older mice had smaller fractions of NSCs and neuroblasts in their coronal sections and larger fractions of T cells. Each point below represents one mouse. The proportions describe cells present in a section. They cannot establish the rate at which an animal produces neurons.

![Cell fractions by mouse age for neural stem cells, neuroblasts and T cells](sun/results/composition.png)

[Sample counts](sun/results/mice.csv) · [Cell fractions](sun/results/fractions.csv) · [Composition by region](sun/results/composition.csv)

## Applying the clocks to other mice

We fitted the SpatialSmooth clocks to all 20 coronal mice and kept the parameters fixed. We then calculated the differences in median predicted age reported for three other cohorts in the same study. The selected panels cover 717,291 cells from 30 mice.

| Cohort | Mice | Cells in these comparisons | Differences matching Table S12 |
| --- | ---: | ---: | ---: |
| Sagittal sections, Figure 2e | 6 | 608,738 | 14 of 14 |
| Exercise, Figure 3d | 12 | 99,880 | 9 of 9 |
| Partial reprogramming, Figure 3e | 12 | 8,673 | 9 of 9 |

In the sagittal sections, median predicted age was higher in older mice for all 14 cell types. The difference was 13.35 months for neural stem cells and 14.45 months for neuroblasts.

The figure below shows the six comparisons between older mice that received an intervention and older controls. Negative values mean the intervention group had a lower median predicted age. The full results file also includes comparisons with young mice.

![The original and recalculated age differences and 95% intervals in older mice after exercise or partial reprogramming](sun/results/interventions.png)

In the partial reprogramming cohort, four older mice received OSKM and four older mice served as controls. Median predicted age was 2.72 months lower for NSCs and 2.81 months lower for neuroblasts in the OSKM group. For both cell types, the published and recalculated 95% intervals include zero. The data are compatible with either a decrease or an increase in predicted age.

[All 32 comparisons and intervals](sun/results/contrasts.csv) · [Cell counts and medians by mouse](sun/results/transfer_mice.csv) · [Clock parameters](sun/results/transfer_parameters.csv)

## Agreement with the paper

| Published result | What was checked | Agreement |
| --- | --- | ---: |
| Tables S3 and S4 | Final counts, ages and slide identifiers | 20 of 20 mice |
| Figure 1c and Table S6 | Whole-section and regional correlations, p-values and interval bounds | 90 of 90 rows |
| Figure 2b | Cell and mouse correlations and their 95% interval bounds | 108 of 108 displayed values |
| Table S10 | Standardized coefficients for the 14 published clocks | 4,200 of 4,200 coefficients |
| Table S12, Figures 2e, 3d and 3e | Differences in median predicted age at three significant figures | 32 of 32 estimates |

[Verification criteria](sun/results/agreement.csv) · [Full-cohort coefficients for all 18 clocks](sun/results/coefficients.csv)

The SingleCell comparison follows Figure 2c. The published panel encodes the results with dot size and colour. The table above counts only comparisons with numerical references. The 108 values were transcribed from Figure 2b into [the reference file](sun/figure2b.json). Their order is cell correlation, lower and upper limits, then mouse correlation, lower and upper limits.

The Table S12 count covers point estimates only. The bootstrap endpoints vary with the random draws. For one of the 32 comparisons, the two intervals differ in whether they include zero. For endothelial cells in older exercising mice versus young sedentary mice, the published lower bound was +0.0309 months and the recalculated lower bound was −0.0256 months. Both upper bounds round to +3.95 months.

## Reproduce the analysis

Use Python 3.13 and curl from the repository root. Allow about 10 GB of free disk space for the two inputs and temporary matrices. Install the [tested dependencies](sun/requirements.txt) in a virtual environment.

```sh
python -m pip install -r sun/requirements.txt
python sun/test_methods.py -v
python sun/test_transfer.py -v
python sun/run.py ../sun-data --download --output ../sun-rerun
```

The driver downloads the [coronal H5AD](https://zenodo.org/records/13883177) and [supplementary tables](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08334-8/MediaObjects/41586_2024_8334_MOESM4_ESM.zip) and verifies the byte counts and SHA-256 digests in [inputs.json](sun/inputs.json). If the two files are already available as `aging_coronal.h5ad` and `supp.zip`, omit `--download`. Set `--workers 1` to fit one cell type at a time.

To check the supplied estimates without fitting the models, run the following command. This refreshes the comparison tables and plots in `sun/results`.

```sh
python sun/run.py ../sun-data --check-only
```

### Sagittal and intervention cohorts

Allow another 8.4 GB for the three [cohort files](sun/cohort_inputs.json). The following command reads the fitted parameters from the preceding coronal run. Omit `--models ../sun-rerun` to use the parameters supplied in `sun/results`.

```sh
python sun/transfer.py ../sun-data --download --models ../sun-rerun --output ../sun-rerun
```

The transfer analysis reads the comparison labels, displayed differences and interval bounds from the second sheet of Supplementary Table 12. It calculates predictions directly from the released expression data. Each difference is the median for the first group minus the median for the second group.

## Analysis decisions

1. **Cell composition.** Within each mouse, divide the number of cells of each type by the number in the whole section or in the specified region. Calculate Pearson correlations across the 20 mice.
2. **Expression.** Divide counts by cell volume, normalize each cell to a sum of 250 and apply log1p. The SingleCell clock uses these values directly.
3. **SpatialSmooth.** Build a separate graph for each mouse and cell type. Select 20 nearest neighbours, or all other cells when fewer are available. Include the cell itself. Following the original adjacency convention, neighbours index the rows and queries index the columns. Normalize each row to sum to one. Each update combines 20% of original expression with 80% of the current neighbourhood average. Stop when relative change is at most 1% at all previously nonzero entries, or after 30 iterations.
4. **Validation.** Hold out every cell from one mouse, standardize using the remaining 19 mice and select the lasso penalty over 20 candidates using five contiguous inner folds of training cells. Repeat for each mouse. The code uses sums of cross-products to reuse work between folds. The included tests compare this calculation with scikit-learn’s LassoCV and check that the excluded mouse cannot affect the fitted coefficients.
5. **Coefficients.** Fit a separate model on all 20 mice for each cell type. Use the standardized coefficients for Table S10. Export the slopes in normalized expression units and the intercept for prediction in the other cohorts. All reported coronal prediction accuracy comes from held-out mice.
6. **Groups.** Following notebook 3E, split the sagittal animals at 10 months. For Figures 3d and 3e, use the cohort labels supplied with the data. Following notebook 4A, add 0.30 months to the older reprogramming controls' predicted ages. This is the difference between the means of the distinct ages in the two older groups.
7. **Intervals.** Pool cells of the same type within each group to calculate the median. An animal with more cells contributes more observations. Resample whole mice with replacement within each group, retaining all cells each time a mouse is drawn. Take the 2.5th and 97.5th percentiles of 1,000 differences. For each panel, start the random generator at seed 2025 and use the mouse IDs in alphabetical order within each group. The ordering matters because it determines which mouse each draw selects.

[Original analysis code](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c) · [Study data](https://zenodo.org/records/13883177) · [Article](https://doi.org/10.1038/s41586-024-08334-8)

## Scope

This computational reproduction uses the authors’ processed measurements, coordinates and cell annotations. The coronal results and three additional cohorts all come from Sun et al. Cells from one mouse are correlated, so the cell-level intervals in Figure 2b should be interpreted with care. The intervention comparisons measure predicted age. They cannot establish restored cell function or rejuvenation. Other panels, including the regional and cell proximity analyses, remain outside this release.
