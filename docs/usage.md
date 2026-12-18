# DecoNFlow: Usage

## Introduction

DecoNFlow is a bioinformatics analysis pipeline used for computational deconvolution of DNA methylation data. It allows deconvolution of samples using both reference-based and reference-free deconvolution tools. It also allows benchmarking of the different tools included in the pipeline.

The pipeline is built using [Nextflow](https://www.nextflow.io/) (>= 26.04.0), a workflow tool to run tasks across multiple compute infrastructures in a very portable manner. It uses Docker / Singularity containers making installation trivial and results highly reproducible.

## Reference-based deconvolution

If you want to deconvolve the samples using reference-based deconvolution tools, you will need a samplesheet (`reference.csv`) with the reference samples from which the pipeline builds the reference matrix (atlas), and a samplesheet (`bulk_samples.csv`) with the samples you would like to deconvolve. Instead of the reference samples, you can also give a reference matrix (see [`--ref_matrix`](#--ref_matrix) and [`--count_ref_matrix`](#--count_ref_matrix)).

### Reference samples

Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

where the samplesheet file looks like the following:

`reference.csv`

```plaintext
name,type,file
DNAXX1,healthy,DNAXX1.cov.gz
DNAXX2,healthy,DNAXX2.cov.gz
DNAXX3,healthy,DNAXX3.cov.gz
DNAXX4,nbl,DNAXX4.cov.gz
DNAXX5,nbl,DNAXX5.cov.gz
DNAXX6,nbl,DNAXX6.cov.gz
```

| Column | Description                                                                           |
| ------ | ------------------------------------------------------------------------------------- |
| `name` | Custom sample name, without spaces.                                                   |
| `type` | Cell type name, without spaces.                                                       |
| `file` | Full path to the coverage file of the sample (see [Coverage files](#coverage-files)). |

An [example samplesheet](https://github.com/VIBTOBIlab/deconflow_testdata/blob/main/resources/ref_cov.csv) is available in the test data of the pipeline.

### Bulk samples

Use this parameter to specify its location. It has to be a comma-separated file with 2 columns, and a header row as shown in the example below.

```bash
--bulk_samples '[path to samplesheet file]'
```

where the samplesheet file looks like the following:

`bulk_samples.csv`

```plaintext
name,sample
bulk1,bulk1.cov.gz
bulk2,bulk2.cov.gz
bulk3,bulk3.cov.gz
bulk4,bulk4.cov.gz
bulk5,bulk5.cov.gz
```

| Column   | Description                                                                           |
| -------- | ------------------------------------------------------------------------------------- |
| `name`   | Custom sample name, without spaces.                                                   |
| `sample` | Full path to the coverage file of the sample (see [Coverage files](#coverage-files)). |

An [example samplesheet](https://github.com/VIBTOBIlab/deconflow_testdata/blob/main/resources/bulk_samples_cov.csv) is available in the test data of the pipeline.

### Coverage files

The reference and bulk samples can be provided in two formats. Both contain the methylated and unmethylated read counts of each CpG, which the pipeline needs to filter CpGs by coverage (`--min_counts`, `--bulk_min_counts`), to compute the methylation of each region and to run CelFiE and MetDecode.

- **Bismark coverage files** (`.cov` or `.cov.gz`), produced by `bismark_methylation_extractor` (or `coverage2cytosine`). Positions are 1-based:

  ```plaintext
  chr1	10469	10469	0	0	1
  chr1	10471	10471	100	1	0
  ```

- **MethylDackel bedGraph files** (`.bedGraph` or `.bedGraph.gz`), produced by `MethylDackel extract`, with or without `--mergeContext`. Positions are 0-based (`start` is one base before the cytosine), and the `track` header line is optional:

  ```plaintext
  track type="bedGraph" description="SRR1182519.sorted CpG methylation levels"
  1	25114	25115	66	2	1
  1	25115	25116	100	3	0
  ```

The columns are: chromosome, start, end, methylation percentage, number of methylated reads and number of unmethylated reads. At the start of the pipeline, the MethylDackel coordinates are converted to the 1-based coordinates of the Bismark coverage files by adding 1 to `start` (e.g. `1 25114 25115` becomes `1 25115 25115`, as Bismark reports it), so both formats give the same results. CpGs merged across strands (`--mergeContext`) keep their two bases (`1 25114 25116` becomes `1 25115 25116`).

**Mixing formats.** Bismark and MethylDackel files can be mixed, both within a samplesheet and between the reference and the bulk samplesheets (e.g. reference samples processed with Bismark and bulk samples processed with nf-core/methylseq and bwa-meth). Since all files are converted to the same positions, a CpG gets the same coordinates whichever format it comes from, and the results do not depend on the format.

> **NOTE** The [regions file](#--regions) must use the same 1-based coordinates as the Bismark coverage files. See [Coordinates of the regions file](#coordinates-of-the-regions-file).

> **NOTE** The bedGraph files produced by Bismark (`bismark2bedGraph`) only contain the methylation percentage, without the read counts, and cannot be used: use the Bismark coverage files (`.cov.gz`) instead.

### Ground truth (optional)

If the expected cell type proportions of the bulk samples are known (e.g. in silico mixtures or benchmarking datasets), they can be provided to evaluate the reference-based tools:

```bash
--ground_truth '[path to ground truth file]'
```

It has to be a comma-separated file with a header row: a `sample` column with the names of the bulk samples (as in the `name` column of the [bulk samplesheet](#bulk-samples)), followed by one column per cell type with the expected proportions (between 0 and 1, not percentages).

`ground_truth.csv`

```plaintext
sample,colon,lung,pancreas
bulk1,0.50,0.50,0.00
bulk2,0.05,0.05,0.90
bulk3,0.70,0.05,0.25
```

The cell types must be exactly the same as in the reference: the `type` column of the [reference samplesheet](#reference-samples), or the cell types of the reference matrices (`--ref_matrix`, `--count_ref_matrix`). If the tools use different references, the ground truth is checked against each of them. This is checked when the pipeline starts. Samples that are not listed in the ground truth are not evaluated.

For each reference-based tool, the estimated proportions are compared with the expected ones over all the cell types of the evaluated samples, computing the mean squared error (MSE), the root mean squared error (RMSE) and the Spearman correlation. The metrics are added to the [HTML report](output.md), with a plot of the estimated vs expected proportions of each tool, and saved in `evaluation_metrics.csv`.

> **NOTE** Reference-free tools are not evaluated, since their components are not labelled with cell types. If only reference-free tools are selected, the ground truth is ignored.

## Reference-free deconvolution

For the reference-free deconvolution tools (`--medecom`, `--ref_freecell_mix`), the required inputs are the [bulk samplesheet](#bulk-samples) and the regions: a [region BED file](#--regions) or the CpG islands of a genome ([`--cgi_genome`](#--cgi_genome)). No reference samples are needed. Give the expected number of cell types with [`--clusters`](#--clusters).

> **NOTE** MeDeCom has no conda environment: run it with a container profile (e.g. `-profile docker` or `-profile singularity`).

## Running the pipeline

The typical command for running the pipeline is the following:

```bash
nextflow run VIBTOBIlab/DecoNFlow --input reference.csv --bulk_samples bulk_samples.csv --cgi_genome hg38 --meth_atlas --outdir ./results -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow.log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`. The above pipeline run specified with a params file in yaml format:

```bash
nextflow run VIBTOBIlab/DecoNFlow -profile docker -params-file params.yaml
```

with `params.yaml` containing:

```yaml
input: 'reference.csv'
bulk_samples: 'bulk_samples.csv'
cgi_genome: 'hg38'
meth_atlas: true
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

See the [examples](#examples) below for other settings.

## Examples

Each example lists only the parameters specific to its setting: add `--outdir` and a profile (e.g. `-profile docker`) to the command, and the paths of your own files. The same parameters can be written in a [params file](#running-the-pipeline).

### Test run

Run the pipeline on the small test dataset (reference samples, regions and bulk samples on chr1, deconvolved with meth_atlas), to check that everything is installed correctly:

```bash
nextflow run VIBTOBIlab/DecoNFlow -profile test,docker --outdir results
```

### Reference-based deconvolution with limma DMR selection

The default setting: the reference samples are grouped on the regions of a region BED file, limma selects the DMRs of each cell type, and the bulk samples are deconvolved on the DMRs by the selected tools:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples bulk_samples.csv \
  --regions regions.bed \
  --meth_atlas --epidish --houseman_ineq \
  --outdir results \
  -profile docker
```

The DMR selection can be tuned, e.g. to keep the 100 most hyper- and 100 most hypomethylated DMRs of each cell type, with an adjusted p-value below 0.01 and a difference in methylation of at least 0.2 (see [DMR selection arguments](#dmr-selection-arguments)):

```bash
  --adjp 0.01 --min_delta_beta 0.2 --direction both --top 100
```

### CpG islands as regions

Without a region BED file, the CpG islands of a genome (`hg19`, `hg38`, `mm10` or `mm39`) can be used as regions. The chromosome names of the coverage files must start with `chr`:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples bulk_samples.csv \
  --cgi_genome hg38 \
  --meth_atlas --epidish \
  --outdir results \
  -profile docker
```

### Your own marker regions, without DMR selection

If the region BED file already contains the markers to use (e.g. DMRs from a previous study), skip the limma DMR selection: every region becomes a row of the atlas, with the mean of the reference samples of each cell type:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples bulk_samples.csv \
  --regions markers.bed \
  --skip_dmr_selection \
  --meth_atlas --celfie \
  --outdir results \
  -profile docker
```

See [`--skip_dmr_selection`](#--skip_dmr_selection).

### Read-count tools (CelFiE and MetDecode)

CelFiE and MetDecode use the read counts of the reference samples on the selected DMRs, so they can run together with the beta-value tools on the same reference samples:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples bulk_samples.csv \
  --regions regions.bed \
  --meth_atlas --celfie --metdecode \
  --outdir results \
  -profile docker
```

### Reference matrices, without reference samples

With reference matrices built in a previous run (see [Building your own reference matrices](#building-your-own-reference-matrices)) or from a published atlas, neither the reference samples nor the regions are needed. The beta-value tools use `--ref_matrix`, CelFiE and MetDecode use `--count_ref_matrix`:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --bulk_samples bulk_samples.csv \
  --ref_matrix reference_matrix.tsv \
  --count_ref_matrix count_ref_matrix.tsv \
  --meth_atlas --epidish --celfie --metdecode \
  --outdir results \
  -profile docker
```

A reference matrix and the reference samples can also be combined, each used by its own tools, e.g. `--ref_matrix` for the beta-value tools and `--input` (with the regions) for CelFiE:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --regions regions.bed \
  --bulk_samples bulk_samples.csv \
  --ref_matrix reference_matrix.tsv \
  --meth_atlas --celfie \
  --outdir results \
  -profile docker
```

### Reference-free deconvolution

The reference-free tools only need the bulk samples and the regions, and the expected number of cell types (`--clusters`). MeDeCom needs a container profile:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --bulk_samples bulk_samples.csv \
  --regions regions.bed \
  --medecom --ref_freecell_mix \
  --clusters 3 \
  --outdir results \
  -profile docker
```

Their results (unlabelled components, e.g. `LMC1`, `V1`) are saved in `combined_results_reffree.csv`, separately from the reference-based results.

### Evaluation against a ground truth

When the expected proportions of the bulk samples are known (e.g. in silico mixtures), give them with `--ground_truth` to evaluate the reference-based tools in the report and in `evaluation_metrics.csv` (see [Ground truth](#ground-truth-optional)):

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples mixtures.csv \
  --regions regions.bed \
  --ground_truth ground_truth.csv \
  --meth_atlas --epidish --houseman_ineq --celfie \
  --outdir results \
  -profile docker
```

### Benchmark of all the tools

`--benchmark` runs all the reference-based and reference-free tools, so it needs the reference samples (or both reference matrices), the regions and the number of cell types for the reference-free tools. Together with a ground truth, it compares all the reference-based tools on the same samples:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples mixtures.csv \
  --regions regions.bed \
  --ground_truth ground_truth.csv \
  --clusters 3 \
  --benchmark \
  --outdir results \
  -profile docker
```

### Saving the intermediate files

Add `--save_intermeds` to any of the examples to also save the preprocessed reference and bulk samples, the reference matrices and the results of each tool (see [output](output.md#intermediate-files)):

```bash
  --save_intermeds
```

## Core Nextflow arguments

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Apptainer, Podman, Conda) - see below.

Note that multiple profiles can be loaded, for example: `-profile docker,test` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer enviroment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters than `--outdir`
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `conda` / `mamba`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort, i.e. when it's not possible to run the pipeline with Docker or Singularity. MeDeCom (`--medecom`, included in `--benchmark`) cannot run with Conda.
- `arm`
  - To be combined with `docker` on ARM machines (e.g. Apple Silicon), to run the `linux/amd64` containers

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## DMR selection arguments

> **NOTE** The pipeline uses limma for DMR selection, on the autosomes only: the CpGs of the reference samples that are not on chromosomes (chr)1-22 are filtered out, including the sex chromosomes, the mitochondrial genome and the unplaced or unlocalized sequences (e.g. chr1_gl000192_random, chrUn_gl000215). For the bulk samples, the CpGs on chromosomes (chr)1-22, X, Y and M/MT are kept.

By default, limma selects for each cell type the DMRs against the other cell types with an adjusted p-value below `--adjp`, and keeps the 250 most hypermethylated and the 250 most hypomethylated ones (`--direction both`, `--top 250`). The selected DMRs of all the cell types make up the atlas, with the mean (`--collapse_method`) of the reference samples of each cell type.

### `--skip_dmr_selection`

Skip the limma DMR selection and build the atlas from all the regions (`--regions` or `--cgi_genome`). Use it when the regions file already contains the markers you want to use (e.g. DMRs selected in a previous study).

```bash
--input samplesheet.csv --regions markers.bed --skip_dmr_selection
```

Each reference sample is grouped on the regions as usual ([`--min_counts`](#--min_counts) and [`--min_cpgs`](#--min_cpgs) still apply), and the samples of each entity are collapsed into one column with [`--collapse_method`](#--collapse_method). The regions missing in any reference sample are removed, since the deconvolution tools do not accept missing values, so `--include_na` has no effect. The atlas is used by all the reference-based tools that have no reference matrix of their own, CelFiE and MetDecode included.

The limma options (`--adjp`, `--min_delta_beta`, `--direction`, `--top`, `--adj_method` and `--include_na`) are ignored: a warning is shown if any of them is changed from its default.

> **WARNING** Every region becomes a row of the atlas. With a large regions file (e.g. all the CpG islands with `--cgi_genome`), the atlas can have tens of thousands of regions, which can make some tools (e.g. EpiDISH, MethylResolver, PRMeth) slow, and regions that do not differ between the cell types add noise to the deconvolution.

With `--save_intermeds`, the atlas is saved in `preprocessing/reference_samples_preprocessing/collapse_reference/` (`reference_matrix.tsv` can be reused with [`--ref_matrix`](#--ref_matrix)).

### `--adjp`

Adjusted p-value threshold for the DMR selection. Default 0.001.

### `--min_delta_beta`

Minimum absolute delta beta of a DMR, between 0 and 1: the difference in mean methylation between a cell type and the other cell types. DMRs passing the adjusted p-value threshold (`--adjp`) but with a smaller difference are removed, so that the DMRs are selected on their effect size as well as on their statistical significance (regions aggregating many CpGs can have small but significant differences). Default 0 (no filter). The filter is applied before `--direction` and `--top`.

### `--adj_method`

Multiple testing correction method: `holm`, `hochberg`, `hommel`, `bonferroni`, `BH`, `BY`, `fdr` or `none`. Default `BH`.

### `--collapse_method`

Method to collapse the values of the reference samples of each cell type for each region: `mean` (default) or `median`. Also used with [`--skip_dmr_selection`](#--skip_dmr_selection).

### `--direction`

Direction of the DMRs to keep for each cell type: "hyper" (hypermethylated in the cell type), "hypo" (hypomethylated), "both" (the top hyper- and the top hypomethylated DMRs) or "random" (random DMRs among the significant ones). Default "both".

### `--top`

Number of DMRs to keep per cell type and direction, ranked by their difference in methylation (with `--direction both`, up to `--top` hyper- and `--top` hypomethylated DMRs per cell type). Default 250.

## Regions and reference sample preprocessing

### `--regions`

> **NOTE** The chromosome name must be consistent among coverage and region files. Always use the same format (in the example below the chromosome name is represented by the "chr" string + the chromosome number). The pipeline checks it before the preprocessing, for the reference and bulk samples, and stops if a coverage file and the regions do not both use, or both omit, the `chr` prefix.

Region BED file on which the CpGs of the reference samples (to build the atlas, with or without the limma DMR selection) and of the bulk samples (for the reference-free tools) are grouped. Instead of a region BED file, the CpG islands of a genome can be used as regions with [`--cgi_genome`](#--cgi_genome). It has to be a tab-separated file with three columns, and no header as shown in the example below.

```bash
--regions '[path to regions file]'
```

where the region BED file looks like the following:

`RRBS_regions20-200_chr.bed`

```plaintext
chr1   10497       10588
chr1   10589       10640
chr1   10641       10669
...    ...         ...
chr22  50064015    50064037
chr22  50064064    50064084
chr22  50064090    50064112
```

An [example regions file](https://github.com/VIBTOBIlab/deconflow_testdata/blob/main/resources/RRBS_regions20-200_hg19_chr1_1M.bed) is available in the test data of the pipeline.

#### Coordinates of the regions file

The regions must use **1-based coordinates, with both `start` and `end` included**: `chr1 10497 10588` is the region from base 10497 to base 10588. This is the convention of the Bismark coverage files, to which all coverage files are converted (see [Coverage files](#coverage-files)), so that each CpG is assigned to the right region.

The RRBS regions files provided with the pipeline were generated from the in silico MspI digestion of the genome (`mkrrgenome`), by copying its `start..end` fragment coordinates (1-based, both ends included) into the `start` and `end` columns. A region therefore starts at the CpG of the MspI site (`C^CGG`) and ends right before the next one.

> **WARNING** Standard BED files (e.g. from UCSC, ENCODE or `bedtools`) use 0-based coordinates, where `start` is one base before the first base of the region. They are not detected by the pipeline and would shift every region by one base, so CpGs at the edges of the regions could be assigned to the wrong region. Convert them first by adding 1 to `start`:
>
> ```bash
> awk -v OFS='\t' '{ print $1, $2 + 1, $3 }' regions_0based.bed > regions.bed
> ```

### `--cgi_genome`

Instead of a regions file, the CpG islands (CGIs) of a genome can be used as regions, by giving the genome assembly: `hg19`, `hg38`, `mm10` or `mm39`.

```bash
--cgi_genome hg38
```

The CpG islands are downloaded from UCSC (`https://hgdownload.soe.ucsc.edu/goldenPath/<genome>/database/cpgIslandExt.txt.gz`), and converted into a regions file with the same coordinates as described above: the UCSC starts are 0-based, so 1 is added to them. Only the primary chromosomes are kept (alt, random and unplaced contigs are removed). If a regions file (`--regions`) is also given, the regions file is used and `--cgi_genome` is ignored.

> **NOTE** The UCSC chromosome names start with `chr` (e.g. `chr1`). The chromosome names of the coverage files must use the same format.

### `--min_counts`

Minimum number of reads (methylated + unmethylated) to keep a CpG of the reference samples. Default 10.

### `--min_cpgs`

Minimum number of CpGs (passing `--min_counts`) in a region of a reference sample to keep the region. Default 3.

### `--include_na`

Activate this parameter to allow missing values when merging the reference samples before performing limma DMR selection (def. false). Ignored with [`--skip_dmr_selection`](#--skip_dmr_selection), since the atlas is then used as is by the deconvolution tools.

## Deconvolution parameters

### `--save_intermeds`

Also save the intermediate files: the preprocessed reference and bulk samples, the reference matrices and the results of each tool (see [output](output.md#intermediate-files)).

### `--benchmark`

Run all the reference-based and reference-free tools of the pipeline. It needs the inputs of all of them (see the [benchmark example](#benchmark-of-all-the-tools)).

### Deconvolution tools

Each flag runs the corresponding tool. At least one tool (or `--benchmark`) must be selected.

| Flag                 | Tool                       | Type                         |
| -------------------- | -------------------------- | ---------------------------- |
| `--meth_atlas`       | meth_atlas                 | Reference-based, beta values |
| `--cibersort`        | CIBERSORT                  | Reference-based, beta values |
| `--epidish`          | EpiDISH                    | Reference-based, beta values |
| `--houseman_eq`      | Houseman's CP (equality)   | Reference-based, beta values |
| `--houseman_ineq`    | Houseman's CP (inequality) | Reference-based, beta values |
| `--episcore`         | EpiSCORE                   | Reference-based, beta values |
| `--methyl_resolver`  | MethylResolver             | Reference-based, beta values |
| `--prmeth`           | PRMeth                     | Reference-based, beta values |
| `--celfie`           | CelFiE                     | Reference-based, read counts |
| `--metdecode`        | MetDecode                  | Reference-based, read counts |
| `--medecom`          | MeDeCom                    | Reference-free               |
| `--ref_freecell_mix` | RefFreeCellMix             | Reference-free               |

### `--bulk_min_counts`, `--bulk_min_cpgs`

Same filters as `--min_counts` and `--min_cpgs`, applied to the preprocessing of the bulk samples. Default 0 (no filter).

- `--bulk_min_counts`: minimum number of reads (methylated + unmethylated) to keep a CpG. It applies whichever deconvolution tools are used.
- `--bulk_min_cpgs`: minimum number of CpGs (passing `--bulk_min_counts`) in a region to keep the region. It only applies to the reference-free tools: for the reference-based tools, the bulk samples are grouped on the regions of the reference, without a minimum number of CpGs.

### `--clusters`

Number of expected cell types (components) estimated by the reference-free deconvolution tools. Default 2.

### MethylResolver params

#### `--alpha`

MethylResolver alpha parameter. Default is 0.5, can go from 0.5 to 0.9.

### EpiSCORE params

#### `--weight`

EpiSCORE weight parameter. Default is 0.4, can go from 0.05 to 0.9.

### PRMeth params

#### `--prmeth_mod`

Modality to be used for the PRMeth tool. Default is 'QP' (reference-based), alternative is 'NMF' (partial reference-based).

#### `--prmeth_NMF_entities`

Expected number of entities when using PRMeth with NMF modality (def. 3).

### MeDeCom params

#### `--ninit`

MeDeCom number of random initializations (def. 10).

#### `--nfold`

MeDeCom number of folds for cross-validation (def. 10).

#### `--itermax`

MeDeCom max number of iterations (def. 300).

### CelFiE params

CelFiE uses the reference samples (`--input`) or the read counts reference matrix ([`--count_ref_matrix`](#--count_ref_matrix)), shared with MetDecode.

#### `--celfie_maxiter`

How long the EM should iterate before stopping, unless convergence criteria is met (def. 1000).

#### `--unknown`

Number of unknown categories to be estimated along with the reference data (def. 0).

#### `--parall_job`

CelFiE: Replicate number in a simulation experiment (def. 1).

#### `--converg`

CelFiE: Convergence criteria for EM (def. 0.0001)

#### `--celfie_randrest`

CelFiE will perform several random restarts and select the one with the highest log-likelihood (def. 10).

### MetDecode params

MetDecode uses the reference samples (`--input`) or the read counts reference matrix ([`--count_ref_matrix`](#--count_ref_matrix)), shared with CelFiE.

#### `--unknown_tissues`

Number of unknown entities estimated along with the cell types of the reference (an integer, def. none).

#### `--sum1`

If specified, it makes the sum of the proportions to 1 (def. false).

#### `--no_coverage`

If specified, it disables CpG coverage factor (def. false).

#### `--supervised`

If specified, it disables the unsupervised refinement of the proportions (def. false).

## Other parameters

### `--ref_matrix`

> **NOTE** The chromosome name must be consistent among coverage files to deconvolve and reference matrix. Always use the same format (in the example below the chromosome name is represented just by the number, without the "chr" string). The pipeline checks it before the preprocessing, and stops if they do not both use, or both omit, the `chr` prefix.

Reference matrix of beta values used by the beta-value tools (all the reference-based tools except CelFiE and MetDecode) instead of the atlas built from the reference samples (`--input`). With this matrix, these tools do not need the reference samples, the DMR selection or the regions: the bulk samples are grouped on the regions of the matrix. Below you can find an example of the structure of the reference matrix:

`reference_matrix.tsv`

```plaintext
chr   start     end         entity1 entity2     entity3
14	89493501	89493545	0       0.9897      0
15	89922039	89922098	0.0021  0.9898      0
17	27945066	27945109	0       0.9861      0.0012
2	96811100	96811138	0       0           0.9857
15	28352514	28352560	0       0.0013      0.9843
10	73846983	73847022	0       0.9840      0
3	48693689	48693754	0.9838  0           0.0021
14	89493868	89493895    0.9833  0           0
```

The file needs to be a tab separated (.tsv/.bed/.txt) file with the columns `chr`, `start` and `end` (1-based, as in the Bismark coverage files), followed by one column per cell type. The values in the matrix are methylation beta values, between 0 and 1. You can find an example [here](https://github.com/VIBTOBIlab/deconflow_testdata/blob/main/modules/limma/reference_matrix_limma.tsv).

CelFiE and MetDecode cannot use this matrix, since they need read counts instead of beta values: give them the read counts reference matrix (`--count_ref_matrix`) or the reference samples (`--input`). Otherwise they are skipped with a warning.

Each selected tool uses one reference: the reference-based tools other than CelFiE and MetDecode use `--ref_matrix` if given, otherwise the reference samples (`--input`), while CelFiE and MetDecode use `--count_ref_matrix` if given, otherwise the reference samples. So `--ref_matrix` and `--input` can be combined, e.g. `--ref_matrix` for `--meth_atlas` and `--input` for `--celfie`. If `--input` is given but every selected tool uses a reference matrix instead, the pipeline stops with an error, so that a reference is never silently ignored.

### `--count_ref_matrix`

> **NOTE** As for `--ref_matrix`, the chromosome names and the coordinates (1-based, as in the Bismark coverage files) must be consistent with the coverage files to deconvolve.

Reference matrix of read counts used by CelFiE and MetDecode instead of the atlas built from the reference samples (`--input`), as `--ref_matrix` is for the beta-value tools. The matrix is checked once and the bulk samples are preprocessed once on its regions, for both tools. With this matrix, CelFiE and MetDecode do not need the reference samples, the limma DMR selection or the regions (`--regions`, `--cgi_genome`).

The matrix is the atlas format of MetDecode: a tab separated (.tsv/.bed/.txt) file with the columns `chr`, `start` and `end`, followed by two columns per cell type, `<cell type>_meth` with the number of methylated reads (or methylated CpG calls) of the region and `<cell type>_depth` with the total number of reads (methylated and unmethylated):

`count_ref_matrix.tsv`

```plaintext
chr     start   end     colon_meth  colon_depth lung_meth   lung_depth  pancreas_meth   pancreas_depth
chr1    10497   10588   549         617         241         271         46              51
chr1    15089   15188   12          15          15          19          2               3
```

The matrix is checked when the pipeline runs: each `_meth` column must be followed by the `_depth` column of the same cell type, there must be at least two cell types, and the counts must be numeric, not missing and with `_meth` not larger than `_depth`. You can find an example [here](https://github.com/VIBTOBIlab/deconflow_testdata/blob/main/resources/count_ref_matrix.tsv), and how to build one from your own reference samples [below](#building-your-own-reference-matrices).

### Building your own reference matrices

The pipeline can build the reference matrices from your reference samples, so that you can reuse them in later runs without the reference samples, the limma DMR selection and the regions. Run the pipeline once with the [reference samples](#reference-samples) (`--input`), the regions (`--regions` or `--cgi_genome`), a beta-value tool (e.g. `--meth_atlas`), CelFiE or MetDecode (e.g. `--celfie`) and `--save_intermeds`:

```bash
nextflow run VIBTOBIlab/DecoNFlow \
  --input reference.csv \
  --bulk_samples bulk_samples.csv \
  --regions regions.bed \
  --meth_atlas --celfie \
  --save_intermeds \
  --outdir results \
  -profile docker
```

The matrices are saved in `results/preprocessing/reference_samples_preprocessing/`:

- `limma/reference_matrix_limma.tsv`: the beta values of the DMRs selected by limma, which can be used as is with `--ref_matrix`.
- `filtered_samples/final_celfie_atlas_matrix.csv`: the read counts of the DMRs selected by limma. It is comma separated and its first column is an index, so convert it to the format of `--count_ref_matrix` with:

  ```bash
  cut -d, -f2- final_celfie_atlas_matrix.csv | tr ',' '\t' > count_ref_matrix.tsv
  ```

The reference matrices can also be built outside the pipeline, e.g. from a published methylation atlas, as long as they follow the formats described above ([`--ref_matrix`](#--ref_matrix), [`--count_ref_matrix`](#--count_ref_matrix)).

## Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the steps in the pipeline, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher requests (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).
