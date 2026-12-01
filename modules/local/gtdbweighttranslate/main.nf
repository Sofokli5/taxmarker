process GTDBWEIGHTTRANSLATE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(sequences)
    path(bac120_metadata)
    path(ar53_metadata)

    output:
    tuple val(meta), path("*.weights.tsv"), emit: weights
    path "versions.yml",                    emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Nextflow stages an absent optional path as an empty list -- falsy in Groovy.
    def bac120_in = bac120_metadata ? "${bac120_metadata}" : ''
    def ar53_in   = ar53_metadata   ? "${ar53_metadata}"   : ''
    """
    gtdbweighttranslate.py "${sequences}" "${bac120_in}" "${ar53_in}" "${prefix}.weights.tsv"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.weights.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
