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

## Neighbourhood size and regional prediction

Extended Data Figure 5a compares eight settings in the same 20 coronal mice. At 40 neighbours, all 14 plotted cell types had their highest correlation and lowest mean absolute error among the settings tested. Going from 20 to 40 neighbours reduced error from 4.14 to 3.63 months for NSCs and from 4.46 to 3.96 months for neuroblasts. The study used 20 for its main clocks. We retained that choice for intervention predictions. Evaluating a choice made from this sweep would require independent validation.

![Correlations and absolute errors across eight neighbourhood sizes](sun/results/sensitivity.png)

The regional reconstruction identified two issues that affect interpretation of Extended Data Figure 5i–j. Some cells have no regional clock prediction. Also, the released cross-region code can put cells from the test mouse in the training data. The [regional analysis](sun/REGIONS.md) documents the discrepancies and the original code paths. These issues concern the regional models. The whole-section validation above holds out one mouse at a time.

[All 112 settings](sun/results/sensitivity.csv) · [Direct LassoCV checks](sun/results/neural_validation.csv) · [Regional results and methods](sun/REGIONS.md)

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

### Where do the OSKM differences occur?

Among neuroblasts, the pooled median predicted age difference of −2.81 months combines distinct regional patterns. In the striatum it was −3.57 months. In the ventricular region it was +0.01 months. The corresponding NSC differences were −2.96 and −2.31 months. Each of these four comparisons included four older mice per group. These are descriptive estimates. We have not tested whether the treatment association differs between regions.

![Regional differences in median predicted age after exercise or partial reprogramming](sun/results/intervention_regions.png)

The two heat maps use a shared colour scale for comparison. [Regional estimates and sample counts](sun/results/intervention_regions.csv) include both eligible and excluded groups. The [figure checks](sun/REGIONS.md) use the separate colour scales in the paper.

## Does predicted age vary with nearby cell types?

Figure 4a–c uses the original coronal mice. For each cell, we subtracted the mean predicted age for cells of its type in the same mouse. Sun et al. call this difference *age acceleration*. The prediction for each cell came from a clock fitted without that mouse.

Consider a neuroblast. Does its age acceleration differ depending on whether an NSC is nearby? Here the NSC defines proximity and the neuroblast supplies the age prediction. Reversing those roles gives a different question.

| Nearby cell type | Cell type being measured | Near | Far | Standardized difference | Cell-level p-value |
| --- | --- | ---: | ---: | ---: | ---: |
| NSC | Neuroblast | 564 | 553 | −0.055 | 0.355 |
| Neuroblast | NSC | 151 | 133 | −0.351 | 0.00358 |

The two rows use different sets of cells. Their p-values cannot establish a difference between the two associations. Both tests pool cells across mice, and cells from the same mouse can be correlated. The values above reproduce the study's unadjusted tests across a panel of 252 comparisons.

![Near and far differences for 18 nearby cell types and 14 target types, with averages and shuffled positions](sun/results/proximity.png)

Across the nine target types with a reported effect for nearby NSCs, the mean difference was −0.316 pooled standard deviations. This was the most negative mean of the 18 rows. For nearby neuroblasts, the mean across 11 eligible targets was −0.155. A negative mean describes a spatial association with lower predicted age. The analysis cannot establish that one cell rejuvenates another.

**Why some counts differ.** Table S14 labels its count column “Number of Near/Far Pairs”. All 252 counts agree with the near group. In 87 comparisons, fewer cells entered the far group. When all eligible targets in a mouse and subregion were near, the released matching code kept those targets despite an empty far group. Across the table, 1,329,309 near entries and 1,328,450 far entries differ by 859. A cell can contribute to multiple comparisons. We preserved this behaviour to reproduce the published estimates. The effect of changing the rule remains untested.

[Near and far counts and statistics](sun/results/proximity.csv) · [Subregion distances](sun/results/proximity_distances.csv) · [Mean effects](sun/results/proximity_summary.csv) · [All spatial shuffles](sun/results/proximity_permutations.csv)

## How sensitive are the results to the gene panel?

Sun et al. removed 80 genes that might be assigned to the wrong cell during image segmentation. We repeated their analysis using the remaining 220 genes. The estimated difference between older OSKM and control mice moved from −2.72 to −1.83 months for NSCs and from −2.81 to −1.56 months for neuroblasts. With either panel, all four 95% intervals include zero.

![Predicted ages after OSKM and standardized proximity differences for the two panels](sun/results/filtered.png)

The average difference near NSCs became smaller across nine eligible target types. When we looked specifically at neuroblasts near NSCs, the difference became more negative. The same was true for NSCs near neuroblasts. These descriptive comparisons use the same cells and cannot identify the cause of the change.

[Methods, statistical checks and remaining gaps](sun/COVERAGE.md) · [Filtered intervention estimates](sun/results/filtered_contrasts.csv) · [Filtered proximity estimates](sun/results/filtered_proximity.csv)

## Checking the Allen validation data

The two [Allen et al.](https://doi.org/10.1016/j.cell.2022.12.010) spatial files reuse donor label 12 and slice numbers 0 and 1 at 24 weeks. Reconstructing the graph from donor and slice alone gives 34 of 34 published spatial contrasts at three significant figures. Under that reconstruction, 23,943 of 30,704 young control cells in the two reused labels and ten analysed cell types receive direct smoothing input from LPS cells.

![Old versus young age contrasts and the fraction of cells with cross-cohort inputs](sun/results/allen.png)

Keeping the two cohorts separate removes every cross-cohort edge. The difference in median predicted age between old and young control astrocytes changes from 4.52 to 5.89 months. We recommend retaining the cohort identifier when constructing spatial graphs. The original processed Allen input would be needed to confirm which identifiers Sun et al. used.

In the single-nucleus data, the gene name changed from `Fcrls` to `Fcrl2` between releases. Aligning the shared Ensembl identifier recovers all ten published estimates. The Allen files lack separate NSC and neuroblast labels, so these checks cannot validate the original OSKM estimates for those cell types.

[Methods, results and rerun commands](sun/ALLEN.md) · [Graph audit](sun/results/allen_graphs.csv) · [All Allen point estimates](sun/results/allen_spatial.csv) · [Single-nucleus results](sun/results/allen_nuclei.csv)

### Does grouping also change which cells count as neighbours?

Among 1,091 cells classified as near a T cell, 32 had their nearest T cell in the other cohort. Including the cohort in each section identifier raised the mean standardized difference in relative predicted age from 0.2305 to 0.2550. Changing only how we chose the near and far cells gave 0.2503. The direction stayed the same for each of the seven eligible T-cell comparisons.

![Mean differences in relative predicted age near T cells under different section definitions](sun/results/allen_proximity.png)

Seven of 88 eligible cell-type pairs changed sign across the combined cohorts. Six started within 0.035 of zero. For pericytes near medium spiny neurons, the estimate shifted from +0.201 to −0.155. We selected this example after inspecting the full table. It illustrates how a section label can change a result. We cannot infer a biological interaction from the reversal.

[Two Table S15 benchmarks and donor checks](sun/ALLEN_PROXIMITY.md) · [All pairs](sun/results/allen_proximity_pairs.csv) · [Group membership](sun/results/allen_proximity_membership.csv)

## How much of the paper could we check?

We checked the [five main figures, 12 Extended Data figures, eight supplementary figures and 16 tables](sun/COVERAGE.md#main-figures) against the available evidence. This remains a partial reproduction. We recovered 200 of 242 Table S12 point estimates and 13 of 15 Table S15 effects within the stated tolerances. The archived notebook agrees with all 42 pilot estimates, but the six-section input is missing. Both graph refits recover the directions for NSCs and T cells. Their perturbation counts differ from the paper.

The [verification report and rerun instructions](sun/VERIFICATION.md) separate data reruns, comparisons with saved outputs, and open questions about classification, imaging and imputation.

## Agreement with the paper

| Published result | What was checked | Agreement |
| --- | --- | ---: |
| Tables S3 and S4 | Final counts, ages and slide identifiers | 50 of 50 mice |
| Figure 1c and Table S6 | Whole-section and regional correlations, p-values and interval bounds | 107 of 107 rows |
| Table S7 | Spearman correlations, p-values and interval bounds by gene and cell type | 3,960 of 3,960 associations |
| Figure 2b | Cell and mouse correlations and their 95% interval bounds | 108 of 108 displayed values |
| Table S10 | Standardized coefficients for the 14 published clocks | 4,200 of 4,200 coefficients |
| Table S12, Figures 2e, 3d and 3e | Differences in median predicted age at three significant figures | 32 of 32 estimates |
| Table S12, filtered exercise and OSKM comparisons | Differences in median predicted age at three significant figures | 18 of 18 estimates |
| Table S12, Allen main comparisons | 34 spatial and 10 single-nucleus point estimates at three significant figures | 44 of 44 estimates |
| Table S12, Allen sensitivity analyses | Mean imputation and 220-gene clocks | 44 of 44 and 34 of 34 estimates |
| Table S14, Figure 4a–b | Near counts, t-statistics and p-values | 252 of 252 rows |
| Table S14 | Standardized differences and omitted values | 214 estimates and 38 blanks |
| Table S15, Figure 4c | Coronal mean effects for NSCs and T cells | 2 of 2 estimates |
| Table S15, Allen | Mean T-cell proximity estimates for both cohorts and controls alone | 2 of 2 within 0.00002 |
| Table S16 | Numbers of cells near NSCs or T cells | 28 of 28 counts |
| Supplementary Figure 7b | Ordering by mean proximity effect after filtering | 18 of 18 positions |
| Figure 5e, k and l | Printed p-values at two significant figures using the tests in the legend | 6 of 6 tests |

The [full Table S12 audit](sun/extended/results/s12.csv) includes 88 of 130 main, 56 of 56 mean-imputation and 56 of 56 filtered estimates. The mean sheet repeats ten Allen single-nucleus and eight Ximerakis comparisons. The Allen spatial counts use the reconstruction with shared donor and slice labels. For Figure 5e, the paired Wilcoxon test specified in the legend recovers the four displayed STAT1 p-values. The Mann–Whitney test named in the article text produces different values. The [workbook analysis](sun/COVERAGE.md#which-statistical-test-reproduces-figure-5) reports both.

[Additional verification counts](sun/results/followup_checks.csv) · [Verification criteria](sun/results/agreement.csv) · [Full-cohort coefficients for all 18 clocks](sun/results/coefficients.csv)

The SingleCell comparison follows Figure 2c. The published panel encodes the results with dot size and colour. The table above counts only comparisons with numerical references. The 108 values were transcribed from Figure 2b into [the reference file](sun/figure2b.json). Their order is cell correlation, lower and upper limits, then mouse correlation, lower and upper limits.

The Table S12 counts cover point estimates only. The bootstrap endpoints vary with the random draws. For one of the 32 comparisons in Sun's own cohorts, the two intervals differ in whether they include zero. For endothelial cells in older exercising mice versus young sedentary mice, the published lower bound was +0.0309 months and the recalculated lower bound was −0.0256 months. Both upper bounds round to +3.95 months.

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

### Coronal proximity analysis

Run the coronal analysis with the following option to reuse held-out cell predictions in memory. This also generates the standard coronal outputs. The proximity analysis uses the same two input files as the initial coronal run.

```sh
python sun/run.py ../sun-data --download --proximity --output ../sun-rerun
python -m unittest discover -s sun -v
```

We followed notebooks 5A and 5B and [the authors' matching code](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/ageaccel_proximity.py).

1. Reconstruct the seven distance cutoffs from the spatial coordinates. Within each mouse and subregion, calculate the median positive edge length of a Delaunay triangulation. Average those medians across mice for each subregion.
2. For each target, measure the distance to the nearest cell of the indicated type in the same mouse, excluding the target itself. Use the target's subregion cutoff to define the near group. Select the most distant controls within the same mouse, target type and subregion. The study skips strata with too few distant controls unless the pool is empty, as described above.
3. Use a two-sided, equal-variance t-test and calculate the near mean minus the far mean. Divide by the pooled within-group standard deviation using the study's population variance convention. Report this standardized difference only when both groups contain more than 50 cells. Average available target effects with equal weight.
4. Repeat the matching after shuffling positions 20 times within each mouse and subregion while keeping cell predictions fixed. The plot displays the median and the 2.5th and 97.5th percentiles across shuffles. These summarize shuffled positions. They do not measure uncertainty across animals.

Counts and blank entries must match exactly. For t-statistics and standardized effects the absolute tolerance is 10⁻⁸. For p-values the relative tolerance is 10⁻⁸. The seven calculated cutoffs agree with notebook 5B to within 10⁻⁸. The individual shuffle results lack a separate published numerical reference.

### Neighbourhood and regional analyses

See the [commands, checks and limitations](sun/REGIONS.md) for Figures 3f–g and Extended Data 5a and 5h–j.

### Restricted panel and Figure 5 checks

The commands below use the original 300-gene summaries included in `sun/results`. To compare against freshly calculated summaries, first run the transfer and proximity commands above and add `--baseline ../sun-rerun` to each line below. The [input list](sun/followup_inputs.json) reuses the coronal, exercise and reprogramming files and supplementary tables, and adds the Figure 5 workbook. Allow about 16 GB for these inputs and temporary files.

```sh
python sun/filtered.py ../sun-data --download --workers 2 --output ../sun-rerun
python sun/audit.py ../sun-data --output ../sun-rerun
python sun/plot_filtered.py --output ../sun-rerun
```

The first command normalizes the retained genes, refits all 18 clocks and evaluates intervention and proximity estimates. The second compares the results with the supplementary tables, repeats 40 neural folds with LassoCV and checks the Figure 5 statistics from the source workbook. The final command draws the comparison above.

### External validation in Allen et al.

Follow the [Allen instructions](sun/ALLEN.md#reproduce-the-checks) to generate the training references, compare the section definitions and inspect the archived metadata. The [agreement counts](sun/results/allen_checks.csv) cover point estimates only. The [Allen proximity commands](sun/ALLEN_PROXIMITY.md#reproduce-the-analysis) reuse the 300-gene references and compare the two Table S15 entries.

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

This computational reproduction uses the authors’ processed measurements, coordinates and cell annotations. Sun et al. provide four cohorts. External analyses include Allen, Ximerakis, Zeng and Kukanja. Cells from one mouse are correlated, so the cell-level intervals in Figure 2b should be interpreted with care. The intervention comparisons measure predicted age. They cannot establish restored cell function or rejuvenation. Open questions include the pilot and injury inputs, exact graph perturbations, imputed pathways and raw image quantification. The [coverage guide](sun/COVERAGE.md) lists the evidence for each figure and table.
