#!/usr/bin/env nextflow

process MERGE_SAMPLES {
    conda "conda-forge::pandas==1.5.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.5.2' :
        'quay.io/biocontainers/pandas:1.5.2' }"

    label 'process_medium'

    input:
    val(step)
    path(files)

    output:
    path "${step}*.csv", emit: fin_matrix, optional: true
    path "final_${step}*.csv", emit: celfie_fin_matrix, optional: true

    script:
    def args = ''
    def atlas_outer_join = params.skip_dmr_selection || params.include_na
    if (step=='test') {
        // if normal test samples, outer join
        args += '--how outer'
    } else if (step == 'refree') {
        // Bulk samples for the reference-free tools, which do not accept missing values
        args += '--how inner'
    } else if (step=='test_celfie') {
        // if test samples with Celfie structure outer_fillna with 0
        args += '--how outer_fillna'
    } else if (step == 'celfie_atlas') {
        // Read counts of the reference samples, summed per entity: a sample without
        // reads on a region adds no counts (outer join), as for the beta-value atlas
        args += atlas_outer_join ? '--how outer --celfie_atlas' : '--how inner --celfie_atlas'
    } else if (step == 'atlas') {
        // Without DMR selection (--skip_dmr_selection) or with --include_na, a region
        // missing in some reference samples is kept: the samples of each entity that
        // cover it are collapsed, and only the regions missing in all the samples of
        // an entity are removed afterwards (the deconvolution tools do not accept NAs)
        args += atlas_outer_join ? '--how outer' : '--how inner'
    }
    """
    build_matrix.py \
    --file_paths "${files}" \
    --outfile "${step}_matrix.csv" \
    $args
    """

}
