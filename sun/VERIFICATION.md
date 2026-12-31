# Which findings survive a rerun?

The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798877/), [source code](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c) and [released matrices](https://zenodo.org/records/13883177) support a substantial computational reproduction. **Several parts of the study remain unresolved.** The [figure and table inventory](COVERAGE.md#main-figures) distinguishes numerical agreement, plots or text consistent with the paper, and analyses for which the inputs or matching outputs are missing.

## Age predictions

The [row-level audit](extended/results/s12.csv) joins each populated Table S12 row to a calculated estimate by assay, sheet, cell type and comparison. It also reports agreement with the saved notebook output separately. Blank rerun fields denote missing evidence.

| Table S12 analysis | Sun | Allen | Ximerakis | Zeng | Rerun matches | Published |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Main | 32 | 44 | 8 | 4 | 88 | 130 |
| Mean imputation | 0 | 44 | 8 | 4 | 56 | 56 |
| Filtered panel | 18 | 34 | 0 | 4 | 56 | 56 |

The 200 matches are point estimates rounded to three significant figures. The mean sheet repeats 10 Allen and 8 Ximerakis comparisons. These totals count entries, including repeats. They do not measure independent biological replication or interval coverage.

* **Six-section pilot.** All 42 missing points and 84 interval endpoints appear in the archived output of notebook 3E. Across the three sheets, [212 points and 424 endpoints](extended/results/notebook_s12.csv) agree with saved output, overlapping the reruns. The other 30 Allen points lack a corresponding printed block. In the [TISSUE release](https://zenodo.org/records/8259942), the [full SVZ metadata](extended/results/pilot_archive.csv) have 5,083 and 5,281 cells in two samples, both aged three months. These cannot establish differences across three age groups. We need the pilot file used in 3E or an equivalent release.
* **Allen.** The [grouping audit](ALLEN.md) uses shared identifiers for published-value reproduction. Keeping cohorts separate changes the size of some estimates. In [Table S15](ALLEN_PROXIMITY.md), the mean difference near T cells rises from 0.230529 to 0.254971 pooled standard deviations. The direction persists.
* **Ximerakis.** We processed [16 libraries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129788), matched 37,069 metadata records and used 264 shared genes. The eight mapped populations contribute [26,139 cells](extended/results/ximerakis_samples.csv). The [predictions](extended/results/ximerakis.csv) differ by +1.47 months for NSCs and +1.20 for neuroblasts (old minus young). NRP contributes eight young and six old libraries. We retained NRP separately from immature neurons. Pooling EPC and HypEPC gives 4.45 months versus 4.46 with EPC alone. We examined this mapping after seeing the discrepancy. These are age groups in dissociated tissue and cannot test OSKM.
* **Zeng.** All 12 [comparisons](extended/results/zeng.csv) match when [raw STARmap counts](https://zenodo.org/records/7332091) undergo the study normalization. None match when starting with the normalized matrix. This choice was assessed against the published results. There were 172 shared genes for the original panel and 109 after filtering. [Regional contrasts](extended/results/zeng_regions.csv) lack row-level reference values.

## Cell proximity and perturbations

[Table S15](extended/results/s15.csv) contains 15 populated estimates. Ten Sun estimates agree within 10⁻⁸ and two Allen estimates within 0.00002. In [Kukanja's data](https://zenodo.org/records/8037425), the mean across [four eligible targets](extended/results/kukanja_pairs.csv) is 0.337065 versus 0.337000 in the table. All six [regional thresholds](extended/results/kukanja_regions.csv) agree within 10⁻⁸. The small residual difference remains unexplained. For 22 thresholds outside the Sun coronal cohort our distance calculations differ from notebook 5E. We used the notebook values for the corresponding proximity calculations.

For [Androvic's three samples](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202638), the count and position files agree on [347,968 cell IDs](extended/results/injury_inputs.csv). The metadata lack the cell types and lesion annotations needed for both Table S15 rows. The [processing scripts](https://github.com/ISD-SystemsNeuroscience/STcEM) require additional reference objects and spatial annotation steps. Inferring labels would introduce a new analysis. The complete seven-dataset summary in Extended Data Fig. 9f remains open.

### Figure 4e,f

We fit a two-layer graph isomorphism network for 49 epochs with balanced MSE on each of two graph definitions. The inputs are cell types, and the target is average peripheral age acceleration. The graph code in the original repository sets long connections to zero before converting a sparse matrix to an edge list. Explicit zero entries may persist. We compared pruning distances above 200 with retaining those entries as unweighted edges. The latter comes closer to [the figure counts](extended/results/graph_comparison.csv).

| Centre label | Published loss / gain counts | Pruned | Stored edges | Median change after adding the label, pruned / stored |
| --- | ---: | ---: | ---: | ---: |
| NSC | 2,833 / 25,469 | 2,820 / 25,020 | 2,824 / 25,475 | −0.460 / −0.474 |
| T cell | 1,611 / 26,685 | 1,612 / 26,228 | 1,612 / 26,687 | +0.635 / +0.677 |
| Endothelial | 1,623 / 26,675 | 1,601 / 26,239 | 1,626 / 26,673 | −0.013 / +0.047 |

For a common set of graphs, loss and gain selections should be complements for each label. The caption implies 28,302, 28,296 and 28,298 graphs. Our totals are 27,840 and 28,299. This discrepancy warrants checking against the actual saved graphs. A change in the centre label does not add a physical cell. Removing the NSC or T-cell label reversed the corresponding sign in both fits.

The [5F notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/5F_GNN_perturbation_modeling.ipynb) assigns `all_loader` to the training subset. We therefore fit on 20 mice and evaluate on the 16 in that loader. These are in-sample perturbations of overlapping graphs. The first graph centre can differ from the seed. Resetting the replacement seed within each batch selects Astrocyte for all three exclusions. This CPU implementation uses dense adjacency and masked batches. Initialization, graph order and random draws can differ from the original PyTorch Geometric execution. We lack the original graph files and checkpoints. Directional agreement cannot establish numerical identity, experimental causality or restored function.

## Gene trajectories and pathways

Of 23,760 [trajectory assignments](extended/results/trajectories.csv), 23,653 agree. The reconstructed nine-cluster solution uses legacy unweighted initialization. [Tightening the convergence tolerance](extended/results/trajectory_sensitivity.csv) increased differences from 107 to 114. The saved clustering model would help resolve the discrepancy.

All 7,772 published ontology records were recovered from 77 worksheets using the historical annotation databases and the reconstructed gene sets. A numeric Fisher p < 0.05 retained 7,807 rows. The [original R filter](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/go_enrichment/go_analysis.R) operates on a formatted column. In our [base R replay](extended/validate_go.R), comparing the strings with 0.05 reproduces the [77 reported sets and displayed p-values](extended/results/go_filter.csv). The [35 omitted results](extended/results/go_filter_differences.csv) all have p < 0.0001 written in scientific notation. For example, the string `6.9e-05` sorts after `0.05`. Rounding alone would retain that value. This explains the list difference in our reconstruction. It does not show that the extra terms survive multiple testing.

## Reproduction instructions

1. Use a disposable checkout. Run the core [README commands](../README.md#reproduce-the-analysis) and the [Allen score and proximity commands](ALLEN_PROXIMITY.md#reproduce-the-analysis). The extended run reads the reference tables supplied in `sun/results`, including the fitted parameters, neighbour sweep and Allen proximity means. Replace those tables with outputs from the corresponding core steps to check a fresh run.
2. Use Python 3.13, the [additional dependencies](extended/requirements.txt), curl and Rscript on PATH. The graph refits used PyTorch 2.8.0 CPU and the filtering comparison used base R 4.3.3. Keep data outside Git. The local study folder occupied about 28 GB including 12 GB of intermediates. Allow extra space for external files, the Allen references and temporary downloads.
3. Starting from the repository root, use a fresh study cache. The first command below installs the dependencies. The second downloads missing inputs and checks the [study](extended/inputs.json), [article](pdfs.json), [notebooks](notebooks.json), [Allen](allen_inputs.json) and [external](external_inputs.json) manifests. The third executes the analyses and overwrites their summary outputs in `sun/extended/results`. The model reader downloads missing [clock files](extended/model_hashes.json) and checks their Git blob identifiers on use. The full calculation was run in stages. The input check and offline tests can also run separately.

```sh
python -m pip install -r sun/extended/requirements.txt
python sun/verify_study.py ../sun-data ../allen-reference ../external --download --check-only
python sun/verify_study.py ../sun-data ../allen-reference ../external
python -m unittest discover -s sun -v
```

Intermediate arrays in `../sun-data/cache` are reused when present. Use a fresh cache when changing data or methods. Tests check the deposited outputs and documented discrepancies. They do not rerun training or verify unobserved data.
