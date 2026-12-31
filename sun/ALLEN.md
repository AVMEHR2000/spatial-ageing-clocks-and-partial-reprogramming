# Reconstructing the Allen estimates in Supplementary Table 12

[Sun et al.](https://doi.org/10.1038/s41586-024-08334-8) applied their mouse brain clocks to measurements from [Allen et al.](https://doi.org/10.1016/j.cell.2022.12.010). The numerical discrepancies depend on gene names, the definition of a spatial section and the implementation of SpaGE. The clearest example is the old versus young comparison in astrocytes. We recover the reported 4.52 months when a spatial graph can join cells from two cohorts. Including the cohort in each section identifier gives **5.89 months** for the same cells.

![Old versus young age differences under two definitions of a section and the fraction of cells receiving cross-cohort input](results/allen.png)

## What was measured

We used [the public Allen collection](https://cellxgene.cziscience.com/collections/31937775-0602-4e52-a799-b6acdd2bac2e) and the [supplementary workbooks](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08334-8/MediaObjects/41586_2024_8334_MOESM4_ESM.zip). The checks cover point estimates in Extended Data 6a, 6b and 8a and the corresponding sensitivity analyses. Ages of 4, 24 and 90 weeks are labelled juvenile, young and old. The LPS comparison uses the 90-week mice. The 24-week LPS cells enter the combined spatial preprocessing even though they are excluded from the control age contrasts.

| Allen input | Observations | Donor IDs within file | Donor and slice combinations | Shared clock genes |
| --- | ---: | ---: | ---: | ---: |
| Ageing MERFISH | 378,918 | 12 | 31 | 75 of 300 |
| LPS MERFISH | 345,934 | 8 | 18 | 75 of 300 |
| Single-nucleus RNA sequencing | 79,667 | 4 | — | 295 of 300 after ID alignment |

The ten common cell types in these comparisons include excitatory neurons and medium spiny neurons. Neither NSCs nor neuroblasts have a separate label in these Allen files. The analysis tests transfer of the published clocks. It cannot independently validate the OSKM result in those two neural populations.

## A gene name accounts for seven single-nucleus discrepancies

The [September 2023 metadata](https://cellxgene.cziscience.com/collections/6b210ad7-9f1e-4a31-ac64-132e284fc00b) call ENSMUSG00000015852 `Fcrls`. The [June 2026 metadata](https://cellxgene.cziscience.com/collections/1e596878-bbe9-481d-a76e-2f78868e329b) call it `Fcrl2`. Both names refer to the [same mouse gene](https://www.ncbi.nlm.nih.gov/gene/80891). The historical name restores the 295-gene overlap printed in notebook 3E. We verified the ID and name before mapping this single feature.

Matching by current symbol alone recovers 3 of 10 estimates. Matching by identifier recovers all 10. For microglia, the difference between old and juvenile mice changes from 3.884 to 5.500 months. The original Table S12 estimate is 5.50 months.

Notebook 3E calls `get_predictions` without overriding the default mean imputation for single nuclei. The same ten estimates appear again on the mean-imputation sheet. Each pseudobulk averages 20 nuclei drawn with replacement within donor and cell type. There are 100 pseudobulks per represented group. These resamples do not increase the number of mice.

[Gene and sample metadata](results/allen_metadata.csv) · [Single-nucleus comparisons](results/allen_nuclei.csv)

## A repeated donor label affects spatial smoothing

Both spatial files contain `MsBrainAgingSpatialDonor_12` with slice labels 0 and 1 at 24 weeks. The slice labels and spatial coordinate arrays agree between the two releases we checked. Our [metadata comparison](allen_archive.py) compares each release with the corresponding file from the other date. It does not assert that coordinates in the two different cohorts are identical. We did not compare every archived expression value.

We tested three ways of defining the neighbourhoods for a cell type. All use the same positions, input cells and 20-neighbour rule.

| Graph key | Spatial groups | What it tests | Mean-imputation estimates recovered |
| --- | ---: | --- | ---: |
| Cohort and donor | 20 | Earlier reconstruction, which joins slices within a donor | 0 of 34 |
| Cohort, donor and slice | 49 | Construct a distinct graph for each section within each cohort | 14 of 34 |
| Donor and slice | 47 | Reuse the two matching labels across cohorts | 34 of 34 |

With mean imputation, the two slice-based calculations agree for **all 14 comparisons that exclude young mice**. All 20 comparisons involving young controls move when we add the cohort label. The largest change is 1.68 months for astrocytes. Mean imputation adds a constant to all scores of a given cell type, so the change in this check comes from the graph. The original study pools cell predictions before taking the group median.

### How many cells receive input across cohorts?

In the ten analysed types, the two reused labels contain 30,704 control cells and 42,342 LPS cells. With the shared labels, 23,943 control cells (78.0% of those 30,704) receive direct input from at least one LPS cell in the smoothing update. Across both groups 52,058 cells receive cross-cohort input. Of 1,460,712 directed edges in these graphs, 460,602 cross cohorts. We excluded self-loops and counted the receiving row of the transition matrix. These counts describe the reconstructed graphs. The analysis counts computational neighbours. It does not measure physical contact or increase the number of biological replicates.

The key that includes the cohort eliminates all such edges. We recommend this definition for comparisons intended to keep tissue sections separate. The exact mapping to `mouse_id` in Sun's processed Allen files remains unavailable here. Numerical agreement establishes that the shared-label reconstruction is sufficient to explain the estimates. It cannot prove how the authors constructed those files.

[Graph counts by cell type and section](results/allen_graphs.csv) · [All spatial comparisons](results/allen_spatial.csv)

## How well do the spatial estimates agree?

The threshold is equality at three significant figures for the signed difference of pooled medians in months. Published interval endpoints are carried along for reference. This analysis does not reproduce the bootstrap intervals or test whether the graph definitions differ statistically.

| Spatial analysis | Shared donor and slice labels | Include cohort in key | Keep float64 after smoothing with shared labels |
| --- | ---: | ---: | ---: |
| Main SpaGE | 34 of 34 | 0 of 34 | 32 of 34 |
| Mean imputation | 34 of 34 | 14 of 34 | — |
| Filtered SpaGE | 34 of 34 | 1 of 34 | 28 of 34 |

Across the 34 main spatial estimates, all differences keep their sign after separating cohorts. The mean absolute deviation from the printed values rises from 0.002 to 0.235 months. This precision-based match criterion is stringent. For example, an estimate of 0.19736 misses a reported 0.198, even though the discrepancy is under 0.001 months. Using full PCA with shared labels reproduces 6 of 34 main estimates.

For old minus young controls, the astrocyte difference increases by 1.37 months and the oligodendrocyte precursor cell difference by 0.87 months when cohorts are separated. One estimate in the filtered analysis changes sign. For young minus juvenile T cells the result moves from +0.087 to −0.257 months. Interpret this small difference cautiously. These checks do not establish which age difference is biologically correct.

The main and filtered runs use SpaGE with 75 and 46 observed genes respectively. We fit the projection jointly across both spatial cohorts within each cell type, following notebooks 4A and 7B. Consequently, changing the graph for young cells can also shift predictions in other groups through the projection. Removing cross-cohort graph edges still leaves a shared imputation step. A fully independent prediction study would also need to address that dependency.

### Numerical details

- The [Sun code snapshot](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c) contains notebooks 3E, 4A, 4C and 7B, [clock prediction](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/clock_prediction.py) and [preprocessing](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/clock_preprocessing.py). We start from Allen's scaled expression and use standardized slopes without another scaler. The intercept and any constant mean-imputed contribution cancel in differences of group medians.
- The [reference builder](allen_spage.py) smooths Sun's coronal expression and constructs 100 averages of 20 sampled cells for each training mouse and cell type. The original mouse categories specify the order. The random generator resets at each group, and the final sampling draw determines the starting state for PCA. The 300-gene slopes are cross-checked against the saved standardized coefficients. The 220-gene slopes use the corresponding training standard deviations.
- For SpaGE, compute 15 components per matrix, retain principal vectors whose cosine exceeds 0.3 and use the 50 nearest reference profiles by cosine distance. The estimator clips measured expression at zero in this branch. Nonnegative reference expression allows us to project the missing-gene contribution directly. A unit test compares this shortcut with explicit imputation.
- Use randomized PCA for large matrices and full PCA for small matrices, with the historical solver rule specified in code. Store smoothed measurements as a contiguous float32 matrix before standardization, matching the storage precision of the released input. We also evaluate full PCA and float64 storage separately. Exact rounding may depend on the software environment.
- We examined discrepancies while reconstructing the procedure. The settings were informed by the paper and the observed agreement. This is a retrospective reproduction. Neither the repeated estimates nor agreement to published precision provides a fresh validation sample.

[Agreement counts and errors](results/allen_checks.csv) · [Status of the rest of the study](COVERAGE.md)

## Reproduce the checks

Use the [tested dependencies](requirements.txt) and run from the repository root. Allow about 14 GB of free space including the original coronal data, the three Allen files and temporary matrices. The commands reuse the models supplied in `sun/results`. To use independently regenerated parameters, supply the same `--models` directory to both commands that read models. Keep the two input directories outside the repository.

```sh
python sun/allen_spage.py ../sun-data ../allen-reference --download --workers 2
python sun/allen.py ../sun-data ../allen-reference --download --workers 2 --output ../allen-results
python sun/plot_allen.py --output ../allen-results
python -m unittest discover -s sun -v
```

The first two commands verify the [input checksums](allen_inputs.json). The optional metadata comparison reads selected blocks of the [archived H5AD files](allen_archive.json) over HTTPS. It requires a server that supports byte ranges. The preserved comparison is available in `sun/results/allen_metadata.csv`.

```sh
python sun/allen_archive.py ../sun-data --output ../allen-results
```

This work covers the specified Table S12 contrasts. The [proximity analysis](ALLEN_PROXIMITY.md) follows notebook 5E for the two Allen entries in Table S15. The [regional LPS contrasts](extended/results/allen_regions.csv), [expression tests](extended/results/allen_expression.csv) and [other validation cohorts](VERIFICATION.md) are reported separately.
