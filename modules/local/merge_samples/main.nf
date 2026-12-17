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
    if (step=='test') {
        // if normal test samples, outer join
        args += '--how outer'
    } else if (step=='test_celfie') {
        // if test samples with Celfie structure outer_fillna with 0
        args += '--how outer_fillna'
    } else if (step == 'celfie_atlas') {
        args += '--how inner --celfie_atlas'
    } else if (step == 'atlas') {
        // Without DMR selection the atlas is used as is by the deconvolution tools,
        // which do not accept missing values
        if (params.include_na && !params.skip_dmr_selection) {
            args += '--how outer'
        } else { args += '--how inner' }
    }
    """
    build_matrix.py \
    --file_paths "${files}" \
    --outfile "${step}_matrix.csv" \
    $args
    """

}
