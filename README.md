![Presentation1](docs/images/logo.png)

[![GitHub Actions CI Status](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/nf-test.yml/badge.svg?branch=dev-refactoring)](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/nf-test.yml?query=branch%3Adev-refactoring)
[![GitHub Actions Linting Status](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/linting.yml/badge.svg?branch=dev-refactoring)](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/linting.yml?query=branch%3Adev-refactoring)
[![Documentation](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/docs.yml/badge.svg?branch=dev-refactoring)](https://vibtobilab.github.io/DecoNFlow/)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)
[![Cite with bioRxiv](https://img.shields.io/badge/bioRxiv-10.1101%2F2025.11.27.688590-b31b1b.svg)](https://doi.org/10.1101/2025.11.27.688590)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/VIBTOBIlab/DecoNFlow/blob/main/LICENSE)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](https://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

# Introduction

DecoNFlow is a bioinformatics analysis pipeline used for computational deconvolution of DNA methylation data. It allows deconvolution of samples using both reference-based and reference-free deconvolution tools. It also allows benchmarking of the different tools included in the pipeline.

The pipeline is built using [Nextflow](https://www.nextflow.io/) (>=26.04.0) a workflow tool to run tasks across multiple compute infrastructures in a very portable manner. It uses Docker / Singularity containers making installation trivial and results highly reproducible.

# Pipeline Summary

[![DecoNFlow metro map](docs/images/deconflow_metro.svg)](docs/images/deconflow_metro.html)

_Click the map to open the interactive version ([deconflow_metro.html](docs/images/deconflow_metro.html)), which you can pan, zoom and filter by line._

The pipeline allows you to run both reference-based and reference-free deconvolution tools. Differentially methylated regions (DMRs) are selected with limma, or all the regions of a regions file can be used as markers (`--skip_dmr_selection`). Visit [docs](docs/) for more information.

1. DMR selection
   - limma
2. Deconvolution
   1. Reference-based deconvolution
      - meth_atlas
      - CIBERSORT
      - EpiDISH
      - Houseman's CP (equality)
      - Houseman's CP (inequality)
      - EpiSCORE
      - MethylResolver
      - PRMeth
      - CelFiE
      - MetDecode
   2. Reference-free deconvolution
      - MeDeCom
      - RefFreeCellMix

The methylation data of the reference and bulk samples can be provided as Bismark coverage files (`.cov.gz`) or MethylDackel bedGraph files (`.bedGraph.gz`).

# Usage

> **NOTE**
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/getting_started/installation) on how to set-up Nextflow.

## Bulk samples

First, prepare a samplesheet (.csv) file with your samples that need to be deconvolved as follows:

`test.csv`:

```plaintext
name,sample
test1,/path/to/the/files/file1.cov.gz
test2,/path/to/the/files/file2.cov.gz
test3,/path/to/the/files/file3.cov.gz
test4,/path/to/the/files/file4.cov.gz
```

Each row represents a sample, defined by a name (first column) and the sample path to the coverage file (second column).

## Reference samples

> **NOTE** This step can be skipped if no reference samples are available, or if you want to run reference-free deconvolution tools. For more information, please refer to the [docs](docs/README.md).

Finally, prepare a samplesheet with your reference samples to build the reference matrix. This step is necessary if you want to use reference-based deconvolution tools. The file looks as follows:

`reference.csv`

```plaintext
name,type,file
file1,healthy,/path/to/the/file/file1.cov.gz
file2,healthy,/path/to/the/file/file2.cov.gz
file3,healthy,/path/to/the/file/file3.cov.gz
file4,nbl,/path/to/the/file/file4.cov.gz
file5,nbl,/path/to/the/file/file5.cov.gz
file6,nbl,/path/to/the/file/file6.cov.gz
```

Each row represents a coverage file, with the first column representing the sample name, the second column representing the name of the cell type and the last column representing the path where the coverage file is stored.

## Run the pipeline

> **NOTE** For more information, please refer to the [docs](docs/README.md).

Now you can run the NextFlow (>=23.10.1) pipeline. You need to allocate at least 8 CPUs and 16 GB of RAM to make the pipeline running. When running the pipeline, you need to specify the at least one deconvolution tool to use (e.g. `--meth_atlas`). If you specify a reference-based deconvolution tool, you also need to provide either the reference samples (`--input`) together with a region file (`--regions`) for limma DMR selection, or a reference matrix (`--ref_matrix`). CelFiE and MetDecode need read counts instead of beta values, so they use the reference samples or their own reference matrix (`--celfie_ref_matrix`, `--metdecode_ref_matrix`). The pipeline can also be run using the flag `--benchmark`. In this case, it will run all the tools included in the pipeline, however several files need to be specified (please refer to the [documentation](./docs/usage.md)).

You can run the pipeline using docker profile:

```plaintext
nextflow run main.nf -params-file params.yaml -profile docker
```

Or using singularity profile:

```plaintext
nextflow run main.nf -params-file params.yaml -profile singularity
```

The params.yaml file looks like the following:

`params.yaml`:

```plaintext
input: ./resources/reference.csv
outdir: ./results
bulk_samples: ./resources/test.csv
meth_atlas: true
regions: ./resources/regions.bed
```

All the parameters specified in the file can also be specified in the command line using the corresponding flags.

# Credits

The scripts and containers have been written and built by Edoardo Giuili ([@edogiuili](https://github.com/edogiuili)), Maísa Santos([@mferrodo](https://github.com/mferrodo)) and Sofie Van de Velde ([@sofvdvel](https://github.com/sofvdvel)), who are also the maintainers.

# Citations

If you use this pipeline for your analysis, please cite:

> A benchmark of DNA methylation deconvolution methods for tumoral fraction estimation using DecoNFlow
>
> Edoardo Giuili, Sofie Van de Velde, Sam Kint, Maísa R Ferro dos Santos, Lotte Cornelli, Sofie Roelandt, Kathleen Schoofs, Renske Imschoot, Ruben Van Paemel, Leander Meuris, Celine Everaert, Katleen De Preter.
>
> bioRxiv 2025 Nov 27. doi: [10.1101/2025.11.27.688590](https://www.biorxiv.org/content/10.1101/2025.11.27.688590v1)

You can cite the nf-core publication as follows:

> The nf-core framework for community-curated bioinformatics pipelines.
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> Nat Biotechnol. 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://www.nature.com/articles/s41587-020-0439-x).
