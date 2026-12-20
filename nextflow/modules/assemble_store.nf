process TS_ASSEMBLE_SCORE_STORE {
    tag "${job.id}"
    label 'ts_assemble'
    publishDir { "${params.outdir}/scores/${job.id}" }, mode: (params.publish_mode ?: 'copy')

    input:
    tuple val(job_id), val(job), path(score_stores, stageAs: 'shard_store_*'), path(event_dirs, stageAs: 'events')

    output:
    tuple val(job_id), val(job), path('score_store'), emit: stores

    script:
    def ts = params.translonscorer_bin ?: 'translonscorer'
    def store_args = score_stores.collect { "--shard-store ${it}" }.join(' ')
    """
    set -euo pipefail
    ${ts} store assemble \\
        ${store_args} \\
        --out-dir score_store \\
        --events-dir events \\
        --data-version '${job.data_version}'
    """

    stub:
    """
    mkdir -p score_store
    """
}
