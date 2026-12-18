process TS_SCORE_BIGWIG {
    tag "${job.id}:${partition}"
    label 'ts_score'
    publishDir { "${params.outdir}/progress/${job.id}/${partition}" }, mode: 'copy', pattern: 'progress.jsonl'

    input:
    tuple val(job_id), val(job), val(partition), path(events_dir, stageAs: 'source_events')

    output:
    tuple val(job_id), val(job), val(partition), path(events_dir), path('score_store'), emit: scores
    path 'progress.jsonl', emit: progress

    script:
    def ts = params.translonscorer_bin ?: 'translonscorer'
    def registration = job.registration ?: 'enforce'
    """
    set -euo pipefail
    mkdir -p score_store
    ${ts} shard-events \\
        --events-dir source_events \\
        --partition '${partition}' \\
        --out-dir shard_events
    ${ts} score-bigwig \\
        --events-dir shard_events \\
        --context-gtf '${job.context_gtf}' \\
        --calibration-gtf '${job.calibration_gtf}' \\
        --registration '${registration}' \\
        --track-site P \\
        --forward-bigwig '${job.forward_bigwig}' \\
        --reverse-bigwig '${job.reverse_bigwig}' \\
        --store-dir score_store \\
        --data-version '${job.data_version}' \\
        --annotation-version '${job.annotation_version}' \\
        --sample '${job.sample_name}' \\
        --batch-chrom \\
        --resume \\
        --progress jsonl \\
        --progress-file progress.jsonl
    """

    stub:
    """
    mkdir -p score_store
    touch progress.jsonl
    """
}
