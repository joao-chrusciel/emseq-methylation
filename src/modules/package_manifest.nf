process PACKAGE_MANIFEST {
    tag "${meta.id}"
    label 'cpu_low'
    container params.container_tools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(package_files, stageAs: 'pkg/*'), path(version_files, stageAs: 'versions/*'), path(calls_fingerprint)

    output:
    tuple val(meta), path("${meta.prefix}.versions.tsv"), emit: versions
    tuple val(meta), path("${meta.prefix}.fingerprint.tsv"), emit: fingerprint
    tuple val(meta), path("${meta.prefix}.contents.tsv"), emit: contents

    script:
    """
    package_manifest.py \\
        --prefix ${meta.prefix} \\
        --aligner ${params.aligner} \\
        --markdup ${params.markdup} \\
        --keep-removed ${params.keep_removed} \\
        --fastqc ${params.trim_fastqc} \\
        --calls-fingerprint ${calls_fingerprint} \\
        --versions versions/* \\
        --files pkg/*
    """

    stub:
    """
    package_manifest.py \\
        --prefix ${meta.prefix} \\
        --aligner ${params.aligner} \\
        --markdup ${params.markdup} \\
        --keep-removed ${params.keep_removed} \\
        --fastqc ${params.trim_fastqc} \\
        --calls-fingerprint ${calls_fingerprint} \\
        --versions versions/* \\
        --files pkg/* \\
        --stub
    """
}
