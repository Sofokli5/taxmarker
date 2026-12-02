// Killed on every attempt. Starts only after SATIVAEPANG_RETRIED is done, so its last failure cannot come first.
process KILLED {
    label 'process_single'

    input:
    val x

    script:
    """
    touch ${params.outdir}/killed.${workflow.sessionId}.${task.attempt}
    exit 137
    """
}

// Alive until KILLED's second and last attempt has failed.
process SLOW {
    label 'process_single'
    publishDir params.outdir, mode: 'copy'

    input:
    val x

    output:
    path 'done.txt'

    script:
    """
    for i in \$(seq 300); do [ -e ${params.outdir}/killed.${workflow.sessionId}.2 ] && break; sleep 1; done
    sleep 5
    echo done > done.txt
    """
}

// Killed twice, then succeeds: needs maxRetries = 2, which conf/base.config gives SATIVAEPANG_* steps.
process SATIVAEPANG_RETRIED {
    label 'process_single'
    publishDir params.outdir, mode: 'copy'

    input:
    val x

    output:
    path 'retried.txt'

    script:
    """
    if [ ${task.attempt} -lt 3 ]; then exit 137; fi
    echo attempt ${task.attempt} > retried.txt
    """
}

workflow {
    SATIVAEPANG_RETRIED(channel.of(1))
    KILLED(SATIVAEPANG_RETRIED.out.map { 1 })
    SLOW(channel.of(1))
}
