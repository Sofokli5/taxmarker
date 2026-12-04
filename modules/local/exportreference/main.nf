process EXPORTREFERENCE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(sequences), path(taxonomy), path(selection), path(verified, stageAs: 'verified/*'), path(mislabels)
    val(counts)
    val(species_rank)

    output:
    tuple val(meta), path("*.addSpecies.fna.gz"),     emit: addspecies
    tuple val(meta), path("*.assignTaxonomy.fna.gz"), emit: assigntaxonomy
    tuple val(meta), path("*.general.fna.gz"),        emit: general
    tuple val(meta), path("*.names.txt"),             emit: names
    tuple val(meta), path("*.warnings.txt"),          emit: warnings
    path "versions.yml",                              emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // An absent optional path stages as an empty list, which is falsy.
    def selection_in = selection ? "${selection}" : ''
    def mislabels_in = mislabels ? "${mislabels}" : ''
    """
    exportreference.py "${sequences}" "${taxonomy}" "${selection_in}" "${verified}" "${mislabels_in}" \\
        "${prefix}" "${prefix}.warnings.txt" "${species_rank}" ${counts.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files = counts.collectMany { n -> ["addSpecies", "assignTaxonomy", "general"].collect { f -> "${prefix}.${n == 'all' ? 'all' : 'n' + n}.${f}.fna.gz" } }.join(' ')
    def names = counts.collect { n -> "${prefix}.${n == 'all' ? 'all' : 'n' + n}.names.txt" }.join(' ')
    """
    for f in ${files}; do echo -n | gzip > \$f; done
    touch ${names} ${prefix}.warnings.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
