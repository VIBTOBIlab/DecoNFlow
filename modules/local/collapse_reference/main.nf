#!/usr/bin/env nextflow

/*
 * Reference matrix built from all the regions, without the limma DMR selection
 * (--skip_dmr_selection): the reference samples are collapsed per entity.
 * The outputs have the same format as the reference matrices of LIMMA.
 */
process COLLAPSE_REFERENCE {
    conda "conda-forge::pandas==1.5.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    label 'process_low'

    input:
    path clusters

    output:
    path 'reference_matrix.csv', emit: reference_csv
    path 'reference_matrix.tsv', emit: reference_tsv
    path '*.out'

    script:
    """
    collapse_reference.py \\
    -i ${clusters} \\
    -c ${params.collapse_method} \\
    -o reference_matrix \\
    > collapse_reference.out
    """

}
