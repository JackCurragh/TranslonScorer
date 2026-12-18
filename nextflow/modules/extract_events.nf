process TS_EXTRACT_EVENTS {
    tag "${job.id}"
    label 'ts_extract'
    publishDir { "${params.outdir}/events/${job.id}" }, mode: 'copy'

    input:
    tuple val(job_id), val(job)

    output:
    tuple val(job_id), val(job), path('events'), emit: events

    script:
    def ts = params.translonscorer_bin ?: 'translonscorer'
    def source_flag = "--${job.candidate_source_type}"
    """
    set -euo pipefail
    mkdir -p events
    ${ts} events extract \\
        ${source_flag} '${job.candidate_source}' \\
        --context-gtf '${job.context_gtf}' \\
        --out-dir events \\
        --annotation-version '${job.annotation_version}'
    """

    stub:
    """
    mkdir -p events
    """
}
