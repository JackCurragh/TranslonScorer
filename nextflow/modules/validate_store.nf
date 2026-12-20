process TS_VALIDATE_STORE {
    tag "${job.id}"
    label 'ts_small'
    publishDir { "${params.outdir}/validation/${job.id}" }, mode: (params.publish_mode ?: 'copy'), pattern: 'validation.json'

    input:
    tuple val(job_id), val(job), path(score_store, stageAs: 'score_store')

    output:
    tuple val(job_id), val(job), path(score_store), path('validation.json'), emit: validated

    script:
    def ts = params.translonscorer_bin ?: 'translonscorer'
    """
    set -euo pipefail
    ${ts} store validate \\
        --store-dir score_store \\
        --data-version '${job.data_version}' > validation.json
    """

    stub:
    """
    printf '{"ok": true}\\n' > validation.json
    """
}
