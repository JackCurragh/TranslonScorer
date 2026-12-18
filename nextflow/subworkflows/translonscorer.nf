include { TS_VALIDATE_INPUTS } from '../modules/validate_inputs.nf'
include { TS_LIST_PARTITIONS } from '../modules/list_partitions.nf'
include { TS_SCORE_BIGWIG } from '../modules/score_bigwig.nf'
include { TS_ASSEMBLE_SCORE_STORE } from '../modules/assemble_store.nf'
include { TS_VALIDATE_STORE } from '../modules/validate_store.nf'
include { TS_EXTRACT_EVENTS } from '../modules/extract_events.nf'
include { TS_ANNOTATE } from '../modules/annotate.nf'

def manifest_jobs(manifest) {
    manifest.splitCsv(header: true, sep: '\t').map { row ->
        tuple(row.id as String, row)
    }
}

workflow TRANSLONSCORER_SCORE_EVENTS {
    take:
    event_jobs

    main:
    TS_LIST_PARTITIONS(event_jobs)

    shard_jobs = TS_LIST_PARTITIONS.out.partitions.flatMap { job_id, job, events_dir, partitions ->
        partitions.readLines()
            .drop(1)
            .findAll { line -> line.trim() }
            .collect { line ->
                tuple(job_id, job, line.split('\t', 2)[0], events_dir)
            }
    }
    TS_SCORE_BIGWIG(shard_jobs)

    grouped = TS_SCORE_BIGWIG.out.scores
        .groupTuple(by: 0)
        .map { job_id, jobs, _partitions, event_dirs, stores ->
            tuple(job_id, jobs[0], stores, event_dirs[0])
        }
    TS_ASSEMBLE_SCORE_STORE(grouped)
    TS_VALIDATE_STORE(TS_ASSEMBLE_SCORE_STORE.out.stores)

    emit:
    validated = TS_VALIDATE_STORE.out.validated
}

workflow TRANSLONSCORER_CHECK {
    take:
    manifest

    main:
    TS_VALIDATE_INPUTS(manifest, 'check')

    emit:
    resolved = TS_VALIDATE_INPUTS.out.manifest_out
    checksums = TS_VALIDATE_INPUTS.out.checksums
}

workflow TRANSLONSCORER_SCORE {
    take:
    manifest

    main:
    TS_VALIDATE_INPUTS(manifest, 'score')
    jobs = manifest_jobs(manifest).map { job_id, job ->
        tuple(job_id, job, file(job.events_dir, checkIfExists: true))
    }
    TRANSLONSCORER_SCORE_EVENTS(jobs)

    emit:
    validated = TRANSLONSCORER_SCORE_EVENTS.out.validated
}

workflow TRANSLONSCORER_BUILD {
    take:
    manifest

    main:
    TS_VALIDATE_INPUTS(manifest, 'build')
    jobs = manifest_jobs(manifest)
    TS_EXTRACT_EVENTS(jobs)
    event_jobs = TS_EXTRACT_EVENTS.out.events.map { job_id, job, events_dir ->
        tuple(job_id, job, events_dir)
    }
    TRANSLONSCORER_SCORE_EVENTS(event_jobs)

    emit:
    events = TS_EXTRACT_EVENTS.out.events
    validated = TRANSLONSCORER_SCORE_EVENTS.out.validated
}

workflow TRANSLONSCORER_ANNOTATE {
    take:
    manifest

    main:
    TS_VALIDATE_INPUTS(manifest, 'annotate')
    jobs = manifest_jobs(manifest).map { job_id, job ->
        tuple(
            job_id,
            job,
            file(job.events_dir, checkIfExists: true),
            file(job.store_dir, checkIfExists: true),
        )
    }
    TS_ANNOTATE(jobs)

    emit:
    annotations = TS_ANNOTATE.out.annotations
}
