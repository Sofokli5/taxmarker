process KILLED {
    label 'process_single'

    input:
    val x

    script:
    """
    sleep 3
    exit 137
    """
}

process SLOW {
    label 'process_single'
    publishDir params.outdir, mode: 'copy'

    input:
    val x

    output:
    path 'done.txt'

    script:
    """
    sleep 15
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
    KILLED(channel.of(1))
    SLOW(channel.of(1))
    SATIVAEPANG_RETRIED(channel.of(1))
}
