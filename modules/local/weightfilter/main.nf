process WEIGHTFILTER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(taxonomy), path(sequences), path(weights), val(min_weight)

    output:
    tuple val(meta), path("*.weightfiltered.tax"),         emit: taxonomy
    tuple val(meta), path("*.weightfiltered.fasta"),       emit: sequences
    tuple val(meta), path("*.weightfiltered.ungapped.fasta"), emit: ungapped_sequences
    tuple val(meta), path("*.excluded.tsv"),               emit: excluded
    path "versions.yml",                                   emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Nextflow stages an absent optional path(weights) as an empty list -- falsy in
    // Groovy -- distinguishing "no --sequence_weights file given" from a real one.
    def weights_in = weights ? "${weights}" : ''
    """
    weightfilter.py "${taxonomy}" "${sequences}" "${weights_in}" "${min_weight}" \\
        "${prefix}.weightfiltered.tax" "${prefix}.weightfiltered.fasta" "${prefix}.weightfiltered.ungapped.fasta" "${prefix}.excluded.tsv"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.weightfiltered.tax ${prefix}.weightfiltered.fasta ${prefix}.weightfiltered.ungapped.fasta ${prefix}.excluded.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
