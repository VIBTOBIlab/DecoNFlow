#!/usr/bin/env nextflow

include { PREPROCESSING                                     } from "../../../modules/local/dmr_selection_limma/preprocessing/main"
include { LIMMA                                             } from "../../../modules/local/dmr_selection_limma/limma/main"
include { MERGE_SAMPLES                                     } from "../../../modules/local/merge_samples/main"
include { COLLAPSE_REFERENCE                                } from "../../../modules/local/collapse_reference/main"


workflow markerSelection {
        take:
        samples         // channel: [ val(meta), val(entity), path(cov) ]
        regions         // value channel: path(regions)

        main:

        // Pass the input data and region file to the preprocessing module
        PREPROCESSING(samples, regions)

        // Merge the samples in a unique matrix
        procSamples = PREPROCESSING
                        .out
                        .filt_sample
                        .collect()
        MERGE_SAMPLES('atlas', procSamples)

        if (params.skip_dmr_selection) {
            // Use all the regions: collapse the reference samples per entity
            COLLAPSE_REFERENCE(MERGE_SAMPLES.out.fin_matrix)
            atlas_csv = COLLAPSE_REFERENCE.out.reference_csv
            atlas_tsv = COLLAPSE_REFERENCE.out.reference_tsv
        }
        else {
            // Select the DMRs among the regions with limma
            LIMMA(MERGE_SAMPLES.out.fin_matrix)
            atlas_csv = LIMMA.out.reference_csv
            atlas_tsv = LIMMA.out.reference_tsv
        }

        emit:
        atlas_csv                 = atlas_csv
        atlas_tsv                 = atlas_tsv
}
