# Spatial transcriptomic clocks in the ageing mouse brain

How much does local gene expression help predict age in a mouse whose cells were held out of training?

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

## Agreement with the paper

| Published result | What was checked | Agreement |
| --- | --- | ---: |
| Tables S3 and S4 | Final counts, ages and slide identifiers | 20 of 20 mice |
| Figure 1c and Table S6 | Whole-section and regional correlations, p-values and interval bounds | 90 of 90 rows |
| Figure 2b | Cell and mouse correlations and their 95% interval bounds | 108 of 108 displayed values |
| Table S10 | Standardized coefficients for the 14 published clocks | 4,200 of 4,200 coefficients |

[Verification criteria](sun/results/agreement.csv) · [Full-cohort coefficients for all 18 clocks](sun/results/coefficients.csv)

The SingleCell comparison follows Figure 2c. The published panel encodes the results with dot size and colour. The table above counts only comparisons with numerical references. The 108 values were transcribed from Figure 2b into [the reference file](sun/figure2b.json). Their order is cell correlation, lower and upper limits, then mouse correlation, lower and upper limits.

## Reproduce the analysis

Use Python 3.13 and curl from the repository root. Allow about 10 GB of free disk space for the two inputs and temporary matrices. Install the [tested dependencies](sun/requirements.txt) in a virtual environment.

```sh
python -m pip install -r sun/requirements.txt
python sun/test_methods.py -v
python sun/run.py ../sun-data --download --output ../sun-rerun
```

The driver downloads the [coronal H5AD](https://zenodo.org/records/13883177) and [supplementary tables](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08334-8/MediaObjects/41586_2024_8334_MOESM4_ESM.zip) and verifies the byte counts and SHA-256 digests in [inputs.json](sun/inputs.json). If the two files are already available as `aging_coronal.h5ad` and `supp.zip`, omit `--download`. Set `--workers 1` to fit one cell type at a time.

To check the supplied estimates without fitting the models, run the following command. This refreshes the comparison tables and plots in `sun/results`.

```sh
python sun/run.py ../sun-data --check-only
```

## Analysis decisions

1. **Cell composition.** Within each mouse, divide the number of cells of each type by the number in the whole section or in the specified region. Calculate Pearson correlations across the 20 mice.
2. **Expression.** Divide counts by cell volume, normalize each cell to a sum of 250 and apply log1p. The SingleCell clock uses these values directly.
3. **SpatialSmooth.** Build a separate graph for each mouse and cell type. Select 20 nearest neighbours, or all other cells when fewer are available. Include the cell itself. Following the original adjacency convention, neighbours index the rows and queries index the columns. Normalize each row to sum to one. Each update combines 20% of original expression with 80% of the current neighbourhood average. Stop when relative change is at most 1% at all previously nonzero entries, or after 30 iterations.
4. **Validation.** Hold out every cell from one mouse, standardize using the remaining 19 mice and select the lasso penalty over 20 candidates using five contiguous inner folds of training cells. Repeat for each mouse. The code uses sums of cross-products to reuse work between folds. The included tests compare this calculation with scikit-learn’s LassoCV and check that the excluded mouse cannot affect the fitted coefficients.
5. **Coefficients.** Fit a separate model on all 20 mice for each cell type. These coefficients are used only for comparison with Table S10. All reported prediction accuracy comes from held-out mice.

[Original analysis code](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c) · [Study data](https://zenodo.org/records/13883177) · [Article](https://doi.org/10.1038/s41586-024-08334-8)

## Scope

This is a computational reproduction using the authors’ processed measurements, coordinates and cell annotations. The same 20 animals underlie both analyses. Cells from one mouse are correlated, so the cell-level intervals in Figure 2b should be interpreted with care. These results address prediction accuracy and composition. They do not establish rejuvenation, a causal effect of cell proximity or independent validation in other animals.
