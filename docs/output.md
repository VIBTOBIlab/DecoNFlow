# DecoNFlow: Output

## Introduction

This document describes the output produced by the pipeline.

## Results structure

By default, the pipeline produces two folders in the output directory (`--outdir`, here `results`):

```plaintext
results/
├── deconvolution_results/
│   ├── combined_results_refbased.csv   # if a reference-based tool was run
│   ├── combined_results_reffree.csv    # if a reference-free tool was run
│   ├── deconvolution_report.html
│   └── evaluation_metrics.csv          # if a ground truth was given
└── pipeline_info/
```

With [`--save_intermeds`](parameters.md#--save_intermeds), the [intermediate files](#intermediate-files) are saved as well.

### Pipeline information: `results/pipeline_info`

The Nextflow execution report, timeline, trace and DAG of the run, and the parameters used (`params_<date>.json`).

### Final results: `results/deconvolution_results`

Reference-based and reference-free results are saved in separate tables, since reference-free tools do not estimate the cell types of a reference but unlabelled latent components (e.g. `LMC1`, `LMC2` for MeDeCom and `V1`, `V2` for RefFreeCellMix). Each table is only produced if at least one tool of that type was run.

`combined_results_refbased.csv`

Cell type proportions estimated by the reference-based tools. Each row contains the proportions estimated by one tool (column `tool`) for one bulk sample.

```plaintext
sample,proportion_entity1,proportion_entity2,proportion_entity3,tool
bulk_sample_1,0.68,0.02,0.30,CelFiE
bulk_sample_2,0.68,0.15,0.17,CelFiE
bulk_sample_3,0.68,0.05,0.27,CelFiE
bulk_sample_4,0.68,0.24,0.08,CelFiE
```

`combined_results_reffree.csv`

Proportions of the latent components estimated by the reference-free tools, with the same structure. Each tool has its own component columns, which are empty (`NaN`) for the rows of the other tools.

```plaintext
sample,LMC1,LMC2,tool,V1,V2
bulk_sample_1,1.0,0.0,MeDeCom,,
bulk_sample_2,0.18,0.82,MeDeCom,,
bulk_sample_1,,,RefFreeCellMix,1.0,0.0
bulk_sample_2,,,RefFreeCellMix,0.18,0.82
```

`deconvolution_report.html`

Self-contained HTML report (it can be opened offline in any browser) with:

- **Per-sample comparison**: one card per bulk sample comparing the cell type proportions estimated by every reference-based tool, with a stacked bar per tool, the mean, standard deviation (SD), minimum and maximum of each cell type across tools, and the cell type the tools disagree on the most. Reference-free tools are not included, since their components are not labelled with cell types and cannot be compared between tools.
- **Per-tool results**: one card per tool (reference-based and reference-free sections) with a stacked bar per bulk sample and a table with the exact values.

Negative estimates (possible for some tools) are drawn as 0 in the charts but kept in the tables.

If a ground truth is provided (`--ground_truth`), the report starts with an **Evaluation against ground truth** section: the MSE, RMSE and Spearman correlation of each reference-based tool (sorted by RMSE, with the best values highlighted), and an interactive plot of the estimated vs expected proportions. In the plot you can choose which tools and cell types to show (one, several or all), colour the points by tool or by cell type, and see the MSE, RMSE and Spearman correlation of the selected points only.

`evaluation_metrics.csv`

Only produced when a ground truth is provided. Evaluation metrics of each reference-based tool, computed over all the cell types of the samples present in both the results and the ground truth, sorted by RMSE.

```plaintext
tool,samples,MSE,RMSE,Spearman
EpiDISH,3,0.0016,0.0401,0.9660
meth_atlas,3,0.0023,0.0481,0.9660
CelFiE,3,0.0983,0.3136,0.8768
```

## Intermediate files

With [`--save_intermeds`](parameters.md#--save_intermeds), the intermediate files are also saved. Only the folders of the steps that were run are created:

```plaintext
results/
├── deconvolution_results/
│   ├── reference_based/
│   │   ├── meth_atlas/  cibersort/  epidish/  houseman_eq/  houseman_ineq/
│   │   ├── episcore/  methyl_resolver/  prmeth/
│   │   ├── celfie/                     # results and merged bulk samples of CelFiE
│   │   └── metdecode/                  # results and merged bulk samples of MetDecode
│   └── reference_free/
│       ├── medecom/
│       └── RefFreeCellMix/
└── preprocessing/
    ├── reference_samples_preprocessing/
    │   ├── filtered_samples/           # reference samples grouped on the regions
    │   ├── limma/                      # atlas of the DMRs selected by limma
    │   └── collapse_reference/         # atlas of all the regions (--skip_dmr_selection)
    ├── bulk_samples_preprocessing/     # bulk samples grouped on the regions of the atlas
    │   ├── count_ref_matrix/           # ... on the regions of --count_ref_matrix
    │   └── input_atlas/                # ... on the atlas of the reference samples, when --ref_matrix is given
    └── refree_samples_preprocessing/   # bulk samples grouped on the regions, for the reference-free tools
```

**Results of each tool: `deconvolution_results/reference_based/<tool>` and `deconvolution_results/reference_free/<tool>`**

The output files of each tool, with the proportions estimated for each bulk sample before they are combined in `combined_results_refbased.csv` and `combined_results_reffree.csv`.

**Reference samples: `preprocessing/reference_samples_preprocessing`**

- `filtered_samples/`: the methylation (`*_sample_mix.csv`) and the read counts (`*_sample_celfie_mix.csv`) of each reference sample on the regions, and the merged matrices of all the reference samples: `atlas_matrix.csv` (beta values, used for the DMR selection) and `final_celfie_atlas_matrix.csv` (read counts of each cell type on the DMRs, used by CelFiE and MetDecode).
- `limma/`: the atlas of the DMRs selected by limma (`reference_matrix_limma.tsv`, `reference_matrix_limma.csv`), the statistics of the selected DMRs (`dmr_stats_limma.tsv`: one row per DMR and cell type, with the limma statistics, the difference in mean methylation, the margin and quantiles with `--rank_by margin`, and the collapsed value of each cell type) and the log of the DMR analysis (`dmr_analysis.out`).
- `collapse_reference/`: with `--skip_dmr_selection`, the atlas of all the regions (`reference_matrix.tsv`, `reference_matrix.csv`).

The `.tsv` atlases can be reused as reference matrices in later runs (see [Building your own reference matrices](usage.md#building-your-own-reference-matrices)).

**Bulk samples: `preprocessing/bulk_samples_preprocessing` and `preprocessing/refree_samples_preprocessing`**

The methylation and read counts of each bulk sample on the regions of the reference used by the tools, and the merged matrix of all the bulk samples (`test_matrix.csv`, or `refree_matrix.csv` for the reference-free tools).
