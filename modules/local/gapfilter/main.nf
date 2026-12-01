process GAPFILTER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(taxonomy), path(alignment)

    output:
    tuple val(meta), path("*.gapfiltered.tax"),   emit: taxonomy
    tuple val(meta), path("*.gapfiltered.fasta"), emit: alignment
    tuple val(meta), path("*.excluded.tsv"),      emit: excluded
    path "versions.yml",                          emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args   = task.ext.args   ?: ''
    """
    gapfilter.py "${taxonomy}" "${alignment}" \\
        "${prefix}.gapfiltered.tax" "${prefix}.gapfiltered.fasta" "${prefix}.excluded.tsv" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.gapfiltered.tax ${prefix}.gapfiltered.fasta ${prefix}.excluded.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
