process TS_ANNOTATE {
    tag "${job.id}"
    label 'ts_annotate'
    publishDir { "${params.outdir}/annotations/${job.id}" }, mode: (params.publish_mode ?: 'copy')

    input:
    tuple val(job_id), val(job), path(events_dir, stageAs: 'events'), path(store_dir, stageAs: 'store')

    output:
    tuple val(job_id), val(job), path('annotation'), emit: annotations

    script:
    def ts = params.translonscorer_bin ?: 'translonscorer'
    """
    set -euo pipefail
    ${ts} annotate run \\
        --events-dir ${events_dir} \\
        --store-dir ${store_dir} \\
        --data-version '${job.data_version}' \\
        --strategy '${job.strategy}' \\
        --out-dir annotation
    """

    stub:
    """
    mkdir -p annotation
    """
}
