
process CHECKNAMECONSISTENCY {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(taxonomy), path(alignment)

    output:
    tuple val(meta), path("*.checked.tax"), path("*.checked.${alignment.extension}"), emit: checked
    path "versions.yml",                                                             emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Output names must differ from the input taxonomy/alignment filenames: Nextflow
    // stages inputs as symlinks, and Python's open(path, 'w') follows a symlink rather
    // than replacing it, so reusing the input's exact name would silently overwrite the
    // original source file through the symlink.
    """
    checknameconsistency.py "${taxonomy}" "${alignment}" "${prefix}.checked.tax" "${prefix}.checked.${alignment.extension}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        biopython: \$(python3 -c "import Bio; print(Bio.__version__)")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.checked.tax ${prefix}.checked.${alignment.extension}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
