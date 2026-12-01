// Output is always plain text (SeqIO.write never re-compresses), so a gzipped
// input's real extension is one level in from its name, not its outer `.gz`.
def resolvedExtension(seq) {
    seq.name.endsWith('.gz') ? seq.name.tokenize('.')[-2] : seq.extension
}

process RESOLVETAXONOMY {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(taxonomy), path(sequences)
    val unresolved_pattern

    output:
    tuple val(meta), path("*.resolved.tax"),                     emit: taxonomy
    tuple val(meta), path("*.resolved.${resolvedExtension(sequences)}"), emit: sequences
    tuple val(meta), path("*.warnings.txt"),                     emit: warnings
    path "versions.yml",                                         emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Nextflow stages an absent optional path(taxonomy) as an empty list -- falsy in
    // Groovy -- rather than as a file, so this correctly distinguishes "no --taxonomy
    // file given" from a real one, without ever interpolating the literal text "[]"
    // into the command line.
    def taxonomy_in = taxonomy ? "${taxonomy}" : ''
    def sequences_ext = resolvedExtension(sequences)
    """
    resolvetaxonomy.py "${taxonomy_in}" "${sequences}" "${prefix}.resolved.tax" "${prefix}.resolved.${sequences_ext}" "${prefix}.warnings.txt" '${unresolved_pattern}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.resolved.tax ${prefix}.resolved.${resolvedExtension(sequences)} ${prefix}.warnings.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
