# Does the definition of a section change the Allen proximity results?

Cells near T cells had a higher relative predicted age on average under both definitions. Across the two Allen cohorts, the mean standardized difference rose from **0.2305 to 0.2550** when we kept sections from different cohorts separate. The direction was stable for all seven eligible T-cell comparisons. Some other cell pairs were more sensitive.

![T-cell proximity across seven target types and the effect of separating cohorts at each step](results/allen_proximity.png)

## Two published benchmarks

[Sun et al.](https://doi.org/10.1038/s41586-024-08334-8) report two T-cell means for [Allen et al.](https://doi.org/10.1016/j.cell.2022.12.010) in [Supplementary Table 15](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08334-8/MediaObjects/41586_2024_8334_MOESM4_ESM.zip). The ageing and LPS files reuse donor label 12 and slice numbers 0 and 1. Grouping by donor and slice yields 47 groups. Including cohort yields 49. The [metadata and age contrasts](ALLEN.md) describe the source files.

| Analysis | Eligible target types | Table S15 | Shared donor and slice labels | Include cohort | Change from shared |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control and LPS | 7 | 0.230524 | 0.230529 | 0.254971 | +0.024441 |
| Controls | 5 | 0.433786 | 0.433803 | 0.439133 | +0.005331 |

Both reconstructions with shared labels agree with the reported means within 0.00002. This is a retrospective check. The original processed Allen input is unavailable to us, so the agreement cannot establish exactly which identifiers the authors used. We checked two Allen entries in Table S15. The seven-dataset summary in Extended Data Figure 9f remains outside this analysis.

Each result describes a difference between cells near T cells and comparable cells far from T cells. A positive value means that cells near T cells had higher predicted ages relative to their own type and section. Values are in pooled standard deviations. They do not measure months of ageing or a causal effect. T cells had the largest mean of ten nearby cell types under both grouping rules in both analyses. The two rows average different sets of targets and cannot be subtracted to estimate an LPS effect.

## Where does the change come from?

We varied three decisions separately, producing eight combinations in the combined data. The graph used for age prediction connects cells of the same type. The proximity analysis asks a different question about distances to a specified nearby cell type. Centering subtracts the mean predicted age for the target type in its section.

| Step that includes cohort in the section key | T-cell mean | Change from shared |
| --- | ---: | ---: |
| None | 0.23053 | — |
| Age prediction only | 0.22902 | −0.00151 |
| Centering only | 0.23141 | +0.00088 |
| Near and far selection only | 0.25034 | +0.01981 |
| All three | 0.25497 | +0.02444 |

Changing how we select the cells produced the largest shift when we varied one step at a time. The steps interact, so the single changes need not sum to the total. The [full means table](results/allen_proximity_means.csv) includes the three remaining combinations and all ten nearby cell types.

Of 1,091 cells classified as near a T cell under shared labels, 32 had their nearest T cell in the other cohort. Six were controls and 26 were from the LPS cohort. All 32 lost their near label when we added cohort to the key. The far group also changed, losing 66 cells and gaining 34. These counts include target types below the reporting threshold. Across all ten nearby types, 54,580 of 571,523 near assignments crossed cohorts. A cell can contribute to several assignments. These counts differ from the smoothing edge counts in [the graph analysis](ALLEN.md).

In the control analysis, notebook 5E first loads age estimates from both cohorts and then selects control cells. At that point the section labels are already unique within the remaining cohort. The change to 0.4391 therefore comes from prediction. Both main runs still use a joint SpaGE projection. In a separate diagnostic we also excluded LPS profiles before fitting that projection. This gave 0.4765 for the same five control target types. The projection then uses a different sample, so this check changes more than the section identifiers.

## Which pairs changed direction?

The same 88 of 100 directional comparisons passed the size threshold in both combined analyses. Seven changed sign. Six of these had an absolute starting value below 0.035. No comparison involving T cells as the nearby type changed sign. Five of the seven T-cell comparisons were positive in both analyses. Pericytes and medium spiny neurons had negative values in both.

| Cell whose age was measured | Nearby cell type | Shared | Separate |
| --- | --- | ---: | ---: |
| Pericyte | Medium spiny neuron | +0.20089 | −0.15534 |
| Macrophage | Macrophage | −0.03444 | +0.04812 |
| Endothelial cell | Oligodendrocyte | −0.00656 | +0.01654 |
| OPC | Pericyte | −0.00370 | +0.04678 |
| Excitatory neuron | Macrophage | −0.00111 | +0.00832 |
| Pericyte | OPC | −0.00104 | +0.03307 |
| Microglia | Oligodendrocyte | +0.00079 | −0.00096 |

The largest reversal involved pericytes near medium spiny neurons. Of the original 318 near pericytes, 167 had their nearest medium spiny neuron in the other cohort. The near group fell to 153 and the far group from 314 to 149. Changing only near and far selection gave −0.13934. We selected this example after examining all pairs. It illustrates a sensitivity of the calculation and needs independent evidence before biological interpretation. In the control subset, 2 of 82 eligible comparisons changed sign between the two prediction rules.

[All estimates and group sizes](results/allen_proximity_pairs.csv) · [Cells gained or lost by each group](results/allen_proximity_membership.csv)

## How much does one donor matter?

With cohort included in every section key, we removed one cohort-specific donor at a time, kept the estimated scores and cell labels fixed and reapplied the size threshold. This measures influence on the summary conditional on the fitted projection. It does not retrain the clock or refit SpaGE.

| Scope | Single-donor omissions | T-cell mean across omissions | Types eligible in every omission | Mean using only those types |
| --- | ---: | ---: | ---: | ---: |
| Both cohorts | 20 | 0.156 to 0.297 | 6 | 0.156 to 0.253 |
| Controls | 12 | 0.364 to 0.842 | 3 | 0.792 to 0.934 |

The combined mean stayed positive in all 20 omissions. Removing both records labelled donor 12 together gave 0.238. The pericyte comparison near medium spiny neurons stayed negative in all 20 single-donor omissions (−0.242 to −0.054). The control mean was particularly sensitive to which types qualified. Removing control donor 7 dropped the negative pericyte comparison and raised the mean to 0.842. Restricting to types always eligible changes the question by excluding some targets altogether.

The [omission ranges](results/allen_proximity_omissions.csv) are descriptive. They are not confidence intervals. Cells within a mouse are correlated, and we did not test the 100 pairs for statistical significance. Allen does not distinguish neural stem cells and neuroblasts in these annotations. This check cannot validate an OSKM result in either population.

## Calculation and checks

1. Use the [Allen inputs](allen_inputs.json) and 300-gene Sun reference profiles. Generate [scores](allen_scores.py) for 663,592 cells in ten cell types with 75 shared genes. Cell-type intercepts cancel during centering. Verify 34 main age differences per grouping against the [previous calculation](results/allen_spatial.csv) to within 10⁻⁸ months.
2. Follow the Allen section of `5E_external_dataset_proximity_effects.ipynb` in the [Sun code snapshot](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c) and the [matching functions](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/ageaccel_proximity.py). Use the [eight distance cutoffs](allen_distances.json) printed in that notebook, held fixed in every scenario. Search across the section for the nearest cell of the specified type. Require at least two candidates and use the second distance if the first is zero. Apply the cutoff for the target's tissue region.
3. Select the most distant cells of the same target type, region and section, matching the number of near cells. Follow the authors' edge cases. A nonempty but insufficient far pool excludes that stratum. An empty far pool retains the near cells alone. This explains unequal total counts. The [main calculation](allen_proximity.py) uses the historical NumPy tie rule in [matching.py](matching.py).
4. For each directional pair with more than 50 near and more than 50 far cells, divide the near minus far mean by the pooled within-group population standard deviation. Average over eligible target types with equal weight. A blank effect means the comparison was excluded. The `effector` column identifies the nearby type, and `target` identifies the cells whose age was measured.
5. The [second implementation](verify_allen_proximity.py) uses a BallTree, explicit group means and direct variance calculations on the same scores. It shares the historical tie routine. It checked the counts and eligibility for 500 comparisons across five settings. Every eligible estimate agreed within 10⁻¹⁰. Switching to native NumPy 2.5.4 tie handling changed individual estimates by at most 0.00633 with no sign changes.

## Reproduce the analysis

Run from the repository root with the [tested dependencies](requirements.txt) and the [Allen storage guidance](ALLEN.md#reproduce-the-checks). Skip the first command if the 300-gene references already exist. Keep downloaded data and cell-level scores outside the repository.

```sh
python sun/allen_spage.py ../sun-data ../allen-reference --download --workers 2
python sun/allen_scores.py ../sun-data ../allen-reference --download --workers 2
python sun/allen_proximity.py ../sun-data ../allen-reference --output ../allen-results
python sun/verify_allen_proximity.py ../allen-reference --output ../allen-results
python sun/plot_allen_proximity.py --output ../allen-results
python -m unittest discover -s sun -v
```

The commands use the reference contrasts supplied in `sun/results` for the score checks. The output comprises the four CSV tables linked above and the figure. The unit tests also check the tables shipped with the repository.
