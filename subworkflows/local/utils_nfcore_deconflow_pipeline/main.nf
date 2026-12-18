//
// Subworkflow with functionality specific to the VIBTOBIlab/DecoNFlow pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    def before_text = ""
    def after_text = '\n' + citationText() + '\n' + bannerText()

    def command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --bulk_samples bulk_samples.csv --regions regions.bed --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:

    //
    // Completion summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Deconvolution tools selected with the pipeline parameters. Also used by the
// DECONFLOW workflow, so that the tool lists are defined in one place only.
//

// "Classical" reference-based tools, which only need a reference matrix
def classicToolsSelected() {
    return params.meth_atlas || params.epidish || params.houseman_eq || params.houseman_ineq ||
        params.prmeth || params.methyl_resolver || params.episcore || params.cibersort || params.benchmark
}

// CelFiE and MetDecode, which need read counts instead of beta values: the read counts
// reference matrix (--count_ref_matrix) or the reference samples (--input), shared by both
def celfieRequested() {
    return params.celfie || params.benchmark
}

def metdecodeRequested() {
    return params.metdecode || params.benchmark
}

def celfieLikeToolsRequested() {
    return celfieRequested() || metdecodeRequested()
}

// CelFiE and MetDecode are skipped when they have neither the read counts reference matrix
// nor the reference samples (e.g. when a beta-value reference matrix replaces the reference samples)
def countsReferenceProvided() {
    return params.count_ref_matrix || params.input
}

def celfieSelected() {
    return celfieRequested() && countsReferenceProvided()
}

def metdecodeSelected() {
    return metdecodeRequested() && countsReferenceProvided()
}

def celfieLikeToolsSelected() {
    return celfieSelected() || metdecodeSelected()
}

// The atlas is built from the reference samples (--input) with the limma DMR selection
// only if a selected tool has no reference matrix of its own
def atlasFromReferenceSamples() {
    return (classicToolsSelected() && !params.ref_matrix) ||
        (celfieLikeToolsSelected() && !params.count_ref_matrix)
}

def refBasedToolsSelected() {
    return classicToolsSelected() || celfieLikeToolsSelected()
}

def refFreeToolsSelected() {
    return params.medecom || params.ref_freecell_mix || params.benchmark
}

// Software provided by conda environments (e.g. -profile conda or -profile mamba)
def condaEnabled() {
    return workflow.session.config.navigate('conda.enabled') as Boolean
}

// Regions are given as a file (--regions), or as the CpG islands of a genome (--cgi_genome)
def regionsProvided() {
    return params.regions || params.cgi_genome
}

//
// Check the combinations of pipeline parameters. Single parameters (types,
// allowed values, existing files, required ones) are validated against nextflow_schema.json.
//
def validateInputParameters() {
    if (!classicToolsSelected() && !celfieLikeToolsRequested() && !refFreeToolsSelected()) {
        error("\n----> ERROR: specify at least one deconvolution tool. <----\n")
    }
    // MeDeCom has no conda environment: its R package is only on GitHub and has C++ code to compile
    if ((params.medecom || params.benchmark) && condaEnabled()) {
        error("\n----> ERROR: MeDeCom (--medecom${params.benchmark ? ', included in --benchmark' : ''}) cannot run with conda, as it has no conda environment yet. Please use a container profile (e.g. -profile docker or -profile singularity). <----\n")
    }
    def skipped_tools = [
        [name: 'CelFiE', requested: celfieRequested()],
        [name: 'MetDecode', requested: metdecodeRequested()]
    ].findAll { tool -> tool.requested && !countsReferenceProvided() }.collect { tool -> tool.name }
    if (skipped_tools) {
        def names = skipped_tools.join(' and ')
        def reason = "${names} ${skipped_tools.size() == 1 ? 'needs' : 'need'} read counts: provide the read counts reference matrix (--count_ref_matrix) or the reference samples (--input)"
        if (params.ref_matrix) {
            reason += ", since the beta values of the reference matrix (--ref_matrix) cannot be used"
        }
        if (!classicToolsSelected() && !refFreeToolsSelected()) {
            error("\n----> ERROR: ${reason}. <----\n")
        }
        log.warn "${reason}. ${names} ${skipped_tools.size() == 1 ? 'is' : 'are'} skipped."
    }
    if (classicToolsSelected() && !params.ref_matrix && !params.input) {
        error("\n----> ERROR: Please provide either a reference matrix (--ref_matrix) or reference samples (--input) for reference-based deconvolution. <----\n")
    }
    if (atlasFromReferenceSamples() && !regionsProvided()) {
        def purpose = params.skip_dmr_selection ? "to build the atlas from the reference samples (--input)" : "for the limma DMR selection on the reference samples (--input)"
        error("\n----> ERROR: Please provide a regions file (--regions) or a genome to use its CpG islands as regions (--cgi_genome) ${purpose}. <----\n")
    }
    if (refFreeToolsSelected() && !regionsProvided()) {
        error("\n----> ERROR: Please provide a regions file (--regions) or a genome to use its CpG islands as regions (--cgi_genome) for reference-free deconvolution. <----\n")
    }
    if (params.skip_dmr_selection) {
        if (!atlasFromReferenceSamples()) {
            log.warn "The atlas is not built from the reference samples (--input): --skip_dmr_selection is ignored."
        }
        else {
            // Options of the limma DMR selection, with their defaults: warn about the ones changed by the user
            def limma_defaults = [adjp: 0.001, min_delta_beta: 0, rank_by: 'delta_beta', min_margin: 0, direction: 'both', top: 250, adj_method: 'BH', include_na: false]
            def ignored = limma_defaults.findAll { name, value -> !sameValue(params[name], value) }.keySet()
            if (ignored) {
                log.warn "The limma DMR selection is skipped (--skip_dmr_selection): ${ignored.collect { name -> '--' + name }.join(', ')} ${ignored.size() == 1 ? 'is' : 'are'} ignored."
            }
        }
    }
    else if (atlasFromReferenceSamples()) {
        // Each ranking of the DMRs has its own effect size filter: warn about the one of the other ranking
        def unused = params.rank_by == 'margin' ? [min_delta_beta: 0] : [min_margin: 0]
        def ignored = unused.findAll { name, value -> !sameValue(params[name], value) }.keySet()
        if (ignored) {
            log.warn "The DMRs are ranked by their ${params.rank_by == 'margin' ? 'margin' : 'delta beta'} (--rank_by ${params.rank_by}): ${ignored.collect { name -> '--' + name }.join(', ')} is ignored."
        }
    }
    if (params.regions && params.cgi_genome) {
        log.warn "Both a regions file (--regions) and a genome (--cgi_genome) were given: the regions file is used and --cgi_genome is ignored."
    }
    if (!refBasedToolsSelected() && params.input) {
        log.warn "No reference-based tool selected: the reference samples (--input) are ignored."
    }
    else if (params.input && !atlasFromReferenceSamples()) {
        // Each tool uses one reference: fail instead of silently ignoring the reference samples
        def replaced_by = []
        if (classicToolsSelected() && params.ref_matrix) {
            replaced_by << "the reference-based tools other than CelFiE and MetDecode use the reference matrix (--ref_matrix)"
        }
        if (celfieLikeToolsSelected() && params.count_ref_matrix) {
            replaced_by << "CelFiE and MetDecode use the read counts reference matrix (--count_ref_matrix)"
        }
        error("\n----> ERROR: The reference samples (--input) are not used by any selected tool: ${replaced_by.join(', ')}. Please remove --input, or the reference matrix that should not be used. <----\n")
    }
    if (!refBasedToolsSelected() && params.ref_matrix) {
        log.warn "No reference-based tool selected: the reference matrix (--ref_matrix) is ignored."
    }
    else if (!classicToolsSelected() && params.ref_matrix) {
        log.warn "The reference matrix (--ref_matrix) is only used by the reference-based tools other than CelFiE and MetDecode, and none is selected: it is ignored."
    }
    if (!celfieLikeToolsRequested() && params.count_ref_matrix) {
        log.warn "Neither CelFiE nor MetDecode is selected: the read counts reference matrix (--count_ref_matrix) is ignored."
    }
    if (params.ground_truth) {
        if (refBasedToolsSelected()) {
            validateGroundTruth()
        } else {
            log.warn "No reference-based tool selected: the ground truth (--ground_truth) is ignored, since reference-free tools do not estimate the cell types of the reference."
        }
    }
}

//
// Chromosome name of the first line of a plain or gzipped tab-separated file that is
// on a primary chromosome (1-22, X, Y, M, MT, with or without 'chr'), or null if none.
// Header lines and other contigs (e.g. chrUn_gl000220) are skipped, and the file is
// only read up to that line.
//
def firstPrimaryChromosome(path) {
    def stream = new java.io.BufferedInputStream(java.nio.file.Files.newInputStream(path))
    // Gzip is detected from its magic bytes, so that the file name does not matter
    stream.mark(2)
    def gzipped = stream.read() == 0x1f && stream.read() == 0x8b
    stream.reset()
    def input = gzipped ? new java.util.zip.GZIPInputStream(stream) : stream
    return new java.io.BufferedReader(new java.io.InputStreamReader(input)).withCloseable { reader ->
        reader.lines()
            .map { line -> line.split('\t', 2)[0] }
            .filter { chr -> chr ==~ /(chr)?([1-9]|1[0-9]|2[0-2]|X|Y|M|MT)/ }
            .findFirst()
            .orElse(null)
    }
}

//
// Check that a coverage file and the regions (regions file or reference matrix) it is
// intersected with both use, or both omit, the 'chr' prefix of the chromosome names.
// Otherwise no CpG overlaps the regions, and the sample would silently have no region.
//
def checkChrPrefix(cov, regions) {
    def cov_chr = firstPrimaryChromosome(cov)
    def regions_chr = firstPrimaryChromosome(regions)
    [[file: cov, chr: cov_chr], [file: regions, chr: regions_chr]].each { entry ->
        if (!entry.chr) {
            error("\n----> ERROR: No line on the chromosomes 1-22, X, Y or M (with or without the 'chr' prefix) in '${entry.file.name}'. <----\n")
        }
    }
    if (cov_chr.startsWith('chr') != regions_chr.startsWith('chr')) {
        error("\n----> ERROR: The chromosome names of the coverage file '${cov.name}' (e.g. '${cov_chr}') and of the regions '${regions.name}' (e.g. '${regions_chr}') must be both with or both without the 'chr' prefix. <----\n")
    }
    return true
}

//
// Coverage files [id, cov] whose chromosome names are checked against the regions
// (value channel) they are intersected with, before any preprocessing task runs
//
def checkCoverageChromosomes(covs, regions) {
    return covs
        .combine(regions)
        .map { id, cov, regions_file ->
            checkChrPrefix(cov, regions_file)
            tuple(id, cov)
        }
}

//
// Whether a parameter has its default value. Numbers are compared with a tolerance,
// since Float parameters (e.g. 0.001) are not exactly equal to their decimal literal.
//
def sameValue(value, default_value) {
    if (value == null) {
        return true
    }
    if (value instanceof Number && default_value instanceof Number) {
        return Math.abs((value as double) - (default_value as double)) < 1e-9
    }
    return value == default_value
}

//
// Check that the ground truth has a 'sample' column and the same cell types as each reference used
//
def validateGroundTruth() {
    def header = csvFields(firstLine(params.ground_truth), ',')
    if (header[0] != 'sample') {
        error("\n----> ERROR: The first column of the ground truth (--ground_truth) must be named 'sample', found '${header[0]}'. <----\n")
    }
    def truth_cell_types = header.drop(1).toSet()

    referencesCellTypes().each { reference, reference_cell_types ->
        def missing = reference_cell_types - truth_cell_types
        def extra = truth_cell_types - reference_cell_types
        if (missing || extra) {
            def details = []
            if (missing) {
                details << "missing in the ground truth: ${missing.sort().join(', ')}"
            }
            if (extra) {
                details << "not in the reference: ${extra.sort().join(', ')}"
            }
            error("\n----> ERROR: The cell types of the ground truth (--ground_truth) must be the same as in the ${reference} (${details.join('; ')}). <----\n")
        }
    }
}

//
// Cell types of each reference used by the selected tools, keyed by its description:
// the columns of the reference matrices, or the 'type' column of the reference samplesheet
//
def referencesCellTypes() {
    def references = [:]
    if (classicToolsSelected() && params.ref_matrix) {
        references['reference matrix (--ref_matrix)'] = csvFields(firstLine(params.ref_matrix), '\t').drop(3).toSet()
    }
    if (celfieLikeToolsSelected() && params.count_ref_matrix) {
        references['read counts reference matrix (--count_ref_matrix)'] = countMatrixCellTypes(params.count_ref_matrix)
    }
    if (atlasFromReferenceSamples()) {
        def lines = file(params.input).readLines().findAll { line -> line.trim() }
        def type_column = csvFields(lines[0], ',').indexOf('type')
        references['reference samples (--input)'] = lines.drop(1).collect { line -> csvFields(line, ',')[type_column] }.toSet()
    }
    return references
}

//
// Cell types of a count reference matrix, from its '<cell type>_meth' columns
//
def countMatrixCellTypes(String path) {
    return csvFields(firstLine(path), '\t')
        .drop(3)
        .findAll { column -> column.endsWith('_meth') }
        .collect { column -> column.substring(0, column.length() - '_meth'.length()) }
        .toSet()
}

//
// First line of a file, without reading the whole file
//
def firstLine(String path) {
    return file(path).withReader { reader -> reader.readLine() }
}

//
// Split a line of a delimited file, removing quotes and surrounding spaces
//
def csvFields(String line, String separator) {
    return line.split(separator, -1).collect { field -> field.trim().replaceAll('^"|"$', '') }
}

//
// Citation string for pipeline
//
def citationText() {
    return "If you use ${workflow.manifest.name} for your analysis please cite:\n\n" +
        "* The pipeline\n" +
        "  Giuili E, Van de Velde S, Kint S, et al. A benchmark of DNA methylation deconvolution methods\n" +
        "  for tumoral fraction estimation using DecoNFlow. bioRxiv (2025)\n" +
        "  ${workflow.manifest.doi}\n\n" +
        "* The nf-core framework\n" +
        "  https://doi.org/10.1038/s41587-020-0439-x\n\n" +
        "* Software dependencies\n" +
        "  https://github.com/VIBTOBIlab/DecoNFlow/blob/main/CITATIONS.md"
}

//
// Pipeline banner, made using https://patorjk.com/software/taag
//
def bannerText() {
    return """
        ==============================================================================================

            ██████╗*███████╗*██████╗*██████╗*███╗***██╗███████╗██╗******██████╗*██╗****██╗
            ██╔══██╗██╔════╝██╔════╝██╔═══██╗████╗**██║██╔════╝██║*****██╔═══██╗██║****██║
            ██║**██║█████╗**██║*****██║***██║██╔██╗*██║█████╗**██║*****██║***██║██║*█╗*██║
            ██║**██║██╔══╝**██║*****██║***██║██║╚██╗██║██╔══╝**██║*****██║***██║██║███╗██║
            ██████╔╝███████╗╚██████╗╚██████╔╝██║*╚████║██║*****███████╗╚██████╔╝╚███╔███╔╝
            ╚═════╝*╚══════╝*╚═════╝*╚═════╝*╚═╝**╚═══╝╚═╝*****╚══════╝*╚═════╝**╚══╝╚══╝*

        ==============================================================================================
        """.stripIndent()
}
