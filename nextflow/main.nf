#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

params.manifest = null
params.outdir = 'results'
params.translonscorer_bin = 'translonscorer'
params.entry = 'CHECK'

include { TRANSLONSCORER_CHECK as CHECK_WORKFLOW } from './subworkflows/translonscorer.nf'
include { TRANSLONSCORER_BUILD as BUILD_WORKFLOW } from './subworkflows/translonscorer.nf'
include { TRANSLONSCORER_SCORE as SCORE_WORKFLOW } from './subworkflows/translonscorer.nf'
include { TRANSLONSCORER_ANNOTATE as ANNOTATE_WORKFLOW } from './subworkflows/translonscorer.nf'

def manifest_channel() {
    if (!params.manifest) {
        error 'provide --manifest MANIFEST.tsv'
    }
    channel.fromPath(params.manifest, checkIfExists: true)
}

workflow {
    def entry = params.entry.toString().toUpperCase()
    if (entry == 'CHECK') {
        CHECK_WORKFLOW(manifest_channel())
    } else if (entry == 'BUILD') {
        BUILD_WORKFLOW(manifest_channel())
    } else if (entry == 'SCORE') {
        SCORE_WORKFLOW(manifest_channel())
    } else if (entry == 'ANNOTATE') {
        ANNOTATE_WORKFLOW(manifest_channel())
    } else {
        error "unknown --entry '${params.entry}'; choose CHECK, BUILD, SCORE or ANNOTATE"
    }
}
