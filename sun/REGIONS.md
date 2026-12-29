# Neighbourhood size and regional prediction

These analyses reproduce selected comparisons from [Sun et al.](https://doi.org/10.1038/s41586-024-08334-8) and check how the released scripts select cells and mice. The 20 coronal mice supply all training data. Exercise and partial reprogramming are separate cohorts from the same study.

## How much does the neighbourhood size matter?

[Extended Data Figure 5a](results/sensitivity.csv) covers 14 cell types and 1,086,690 coronal cells at each of eight settings. We rebuilt the graph and refitted each model with one mouse held out at a time. The requested number of neighbours ranges from 5 to 40 in steps of five. Each graph includes the cell itself and uses all available cells when a group is small.

| Cell type | Correlation at 20 | At 40 | Error at 20 | At 40 |
| --- | ---: | ---: | ---: | ---: |
| NSC | 0.787 | 0.835 | 4.14 months | 3.63 months |
| Neuroblast | 0.774 | 0.849 | 4.46 months | 3.96 months |

Across the 14 plotted cell types, the median mean absolute error fell from 4.64 to 4.42 months. All 14 had their lowest error at 40, the largest setting evaluated. Several curves have local reversals. These observations describe the same 20 mice across settings. They do not establish an optimum for new mice or better resolution of local biological differences.

Each of the 320 held-out neural fits was repeated with [StandardScaler and LassoCV](verify_neural.py). The [largest difference in any cell prediction](results/neural_validation.csv) was below 2 × 10⁻¹¹ months. For large matrices the faster routine uses a subset of genes to check whether smoothing has to reach the iteration limit. Early convergence of the subset triggers a full convergence check. All genes contribute to the fit.

## How well do regional clocks transfer?

![Prediction within training subregions, transfer outside them and mouse overlap](results/regional_transfer.png)

Extended Data Figure 5h evaluates the whole-section clock within each of seven subregions. The [global results by subregion](results/global_regions.csv) include all 18 types. One Ependymal group in CTX_L4/5/6 has only two cells and no variation in age, so its correlation is undefined.

For panels 5i–j we fitted [104 regional clocks](results/regional_clocks.csv) using five neighbours and more than 100 cells per training group, following the [regional training script](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/train_clocks/clocks_regional.py). The public H5AD uses `subregion` for the seven labels called `region` in the scripts.

| Target | Eligible training subregions | Within-region r | Outside-region r | Test mouse in training |
| --- | ---: | ---: | ---: | ---: |
| NSC | 3 | 0.669 | 0.564 | 9 of 57 folds |
| Neuroblast | 4 | 0.724 | 0.519 | 10 of 78 folds |

The within-region correlation pools cells with fitted predictions. The outside-region value averages correlations across training subregions as in [notebook 3B](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/3B_clocks_single_cell_regional.ipynb). The two statistics weight subregions differently. Their difference cannot isolate the effect of anatomy.

### Which animals were held out?

The [cross-region script](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/train_clocks/clocks_regional_applyall.py) creates separate lists of folds inside and outside each training region. The [iterator](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/clock_preprocessing.py) uses sorted unique mouse IDs. The script selects the same list position on each side.

In one neuroblast fold for STR_LS/NDB, the model withholds mouse 42 inside the region and evaluates mouse 38 outside. Mouse 38 contributed training cells. In the [fold assignments](results/regional_folds.csv), 138 of 2,048 positions pair different IDs. In 111 of those positions the outside mouse actually contributed training cells. Restricting to the 14 plotted cell types gives 77 overlaps in 1,614 folds.

These counts use the string IDs in the released H5AD. We could not verify the ordering in the original intermediate objects or quantify the effect of correcting the pairing. This issue is specific to the cross-region comparison.

### Which cells received predictions?

The regional script allocates an array with `np.empty`, then fills only the entries for groups with more than 100 cells. Notebook 3B calculates its within-region statistics over the full cell type without an explicit eligibility filter. An unwritten entry has no guaranteed value.

The primary [regional summary](results/regional_summary.csv) excludes cells for which no model was fitted. A separate diagnostic assigns zero to those slots to test a possible explanation for the plotted values. Zero is an assumed storage value and has no biological meaning here.

| Cell type | Cells without a prediction | Fitted cells only | Zero diagnostic | Approximate r from 5i / 5j |
| --- | ---: | ---: | ---: | ---: |
| NSC | 92 of 2,582 | 0.669 | 0.584 | 0.59 / 0.59 |
| Neuroblast | 74 of 3,823 | 0.724 | 0.653 | 0.66 / 0.66 |
| T cell | 27 of 1,042 | 0.364 | 0.271 | 0.29 / 0.28 |

The zero diagnostic is closer to the plotted colours for these three types. Both panels repeat the same regional statistic. They provide no independent replication, and the original saved array would be required to determine the actual values. [Colour comparisons for 5h–j](results/regional_panel_checks.csv)

## Intervention estimates by region

Figures 3f–g use the original 20-neighbour whole-section clocks. We first predicted age with the complete section, then grouped the scores by region. For each cell type and region, the estimate is the median among older intervention mice minus the median among older controls, pooling cells within each group. We retained the original 0.30-month adjustment to older OSKM controls.

| OSKM comparison | Treated cells | Control cells | Difference |
| --- | ---: | ---: | ---: |
| NSC, striatum | 76 | 43 | −2.96 months |
| NSC, ventricular region | 76 | 129 | −2.31 months |
| Neuroblast, striatum | 86 | 115 | −3.57 months |
| Neuroblast, ventricular region | 70 | 216 | +0.01 months |

Each row includes four mice per group. The implementation in [notebook 4A](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/4A_application_to_interventions.ipynb) applies the 50-cell threshold to the older intervention arm. This explains the retained striatal NSC result with 43 controls. The 88 displayed estimates are descriptive, with no new regional significance tests. [Counts and estimates](results/intervention_regions.csv)

## Running the analyses

From the repository root, use the [tested environment](requirements.txt) and the [data directory](../README.md#reproduce-the-analysis) from the main analysis. Run the scripts sequentially to limit temporary storage. The intervention script defaults to the supplied coronal model parameters. Use `--models ../sun-rerun` if you refitted them there.

```sh
python sun/sensitivity.py ../sun-data --download --output ../sun-rerun
python sun/verify_neural.py ../sun-data --output ../sun-rerun
python sun/regional.py ../sun-data --download --output ../sun-rerun
python sun/intervention_regions.py ../sun-data --download --output ../sun-rerun
python sun/plot_regions.py --output ../sun-rerun
python -m unittest discover -s sun -v
```

The tests include checks of the repository's supplied tables. For the optional plot comparison, install PyMuPDF and use the exact [open-access PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11798877.1/PMC11798877.1.pdf). The script checks its SHA-256 digest before reading the panels.

```sh
python -m pip install PyMuPDF==2.0
curl -fL https://pmc-oa-opendata.s3.amazonaws.com/PMC11798877.1/PMC11798877.1.pdf -o ../sun-data/article.pdf
python sun/check_panels.py ../sun-data/article.pdf --output ../sun-rerun
```

The [panel checks](results/panel_checks.csv) use the article's colour bars. For 5a the maximum absolute difference between the calculated and colour-derived correlation was 0.0031 across 112 dots. For 3f–g all 108 shown or excluded positions agree. For the 88 coloured squares we compared each fill with the location of our estimate on its own published colour bar. The largest channel difference was 5 on a scale from 0 to 255. A colour match cannot establish exact numerical agreement. No dot sizes or spatial insets were used to validate the results.
