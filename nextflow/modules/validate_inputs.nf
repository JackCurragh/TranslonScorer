process TS_VALIDATE_INPUTS {
    tag "${mode}:${manifest.baseName}"
    label 'ts_small'
    publishDir { "${params.outdir}/inputs/${mode}" }, mode: (params.publish_mode ?: 'copy')

    input:
    path manifest
    val mode

    output:
    path 'resolved_manifest.tsv', emit: manifest_out
    path 'input_checksums.tsv', emit: checksums

    script:
    """
    set -euo pipefail
    python3 ${projectDir}/bin/validate_manifest.py ${manifest} ${mode}
    """

    stub:
    """
    cp ${manifest} resolved_manifest.tsv
    printf 'path\\tkind\\tsha256\\n' > input_checksums.tsv
    """
}
