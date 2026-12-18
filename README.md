![Presentation1](docs/images/logo.png)

[![GitHub Actions CI Status](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/nf-test.yml/badge.svg?branch=dev)](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/nf-test.yml?query=branch%3Adev)
[![GitHub Actions Linting Status](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/linting.yml/badge.svg?branch=dev)](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/linting.yml?query=branch%3Adev)
[![Documentation](https://github.com/VIBTOBIlab/DecoNFlow/actions/workflows/docs.yml/badge.svg?branch=dev)](https://vibtobilab.github.io/DecoNFlow/)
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

The pipeline allows you to run both reference-based and reference-free deconvolution tools. Differentially methylated regions (DMRs) are selected with limma, or all the regions of a regions file can be used as markers (`--skip_dmr_selection`). Visit the [documentation](https://vibtobilab.github.io/DecoNFlow/) for more information.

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
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/getting_started/installation) on how to set-up Nextflow (>= 26.04.0).

## Bulk samples

First, prepare a samplesheet (.csv) with the samples to deconvolve:

`bulk_samples.csv`:

```plaintext
name,sample
bulk1,/path/to/the/files/bulk1.cov.gz
bulk2,/path/to/the/files/bulk2.cov.gz
bulk3,/path/to/the/files/bulk3.cov.gz
```

Each row is a sample, with its name (`name`, without spaces) and the path to its coverage file (`sample`).

## Reference samples

> **NOTE** The reference samples are only needed by the reference-based tools, and not if you give them a reference matrix (`--ref_matrix`, `--count_ref_matrix`) or only run reference-free tools. See the [usage](docs/usage.md) page.

Then, prepare a samplesheet with the reference samples, from which the pipeline builds the reference matrix (atlas):

`reference.csv`:

```plaintext
name,type,file
ref1,healthy,/path/to/the/files/ref1.cov.gz
ref2,healthy,/path/to/the/files/ref2.cov.gz
ref3,healthy,/path/to/the/files/ref3.cov.gz
ref4,nbl,/path/to/the/files/ref4.cov.gz
ref5,nbl,/path/to/the/files/ref5.cov.gz
ref6,nbl,/path/to/the/files/ref6.cov.gz
```

Each row is a reference sample, with its name (`name`), its cell type (`type`) and the path to its coverage file (`file`). Names and cell types cannot contain spaces.

## Run the pipeline

Select at least one deconvolution tool (e.g. `--meth_atlas`). Reference-based tools need either the reference samples (`--input`) together with the regions (a region BED file with `--regions`, or the CpG islands of a genome with `--cgi_genome`), or a reference matrix (`--ref_matrix`). CelFiE and MetDecode need read counts instead of beta values, so they use the reference samples or a read counts reference matrix (`--count_ref_matrix`). Reference-free tools need the regions. With `--benchmark`, all the tools of the pipeline are run.

Write the parameters in a `params.yaml` file:

```yaml
input: ./reference.csv
bulk_samples: ./bulk_samples.csv
regions: ./regions.bed
outdir: ./results
meth_atlas: true
```

and run the pipeline with Docker or Singularity:

```bash
nextflow run VIBTOBIlab/DecoNFlow -params-file params.yaml -profile docker
nextflow run VIBTOBIlab/DecoNFlow -params-file params.yaml -profile singularity
```

All the parameters of the file can also be given on the command line (e.g. `--meth_atlas`). Allocate at least 8 CPUs and 16 GB of RAM. See the [examples](docs/usage.md#examples) for other settings (CpG islands, your own marker regions, reference matrices, reference-free tools, ground truth, benchmark), and the [usage](docs/usage.md) and [output](docs/output.md) pages for all the details.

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
