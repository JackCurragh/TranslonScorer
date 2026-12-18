process TS_LIST_PARTITIONS {
    tag "${job.id}:${job.profile_id}"
    label 'ts_small'

    input:
    tuple val(job_id), val(job), path(events_dir)

    output:
    tuple val(job_id), val(job), path(events_dir), path('partitions.tsv'), emit: partitions

    script:
    def ts = params.translonscorer_bin ?: 'translonscorer'
    """
    set -euo pipefail
    ${ts} list-event-partitions --events-dir ${events_dir} > partitions.tsv
    """

    stub:
    """
    printf 'partition\\trows\\nchr1\\t1\\n' > partitions.tsv
    """
}
