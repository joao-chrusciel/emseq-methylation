process PACKAGE_MANIFEST {
    tag "${meta.id}"
    container params.container_tools
    publishDir "${params.outdir}/package", mode: 'link', failOnError: true, pattern: "*.${params.label}.*"

    input:
    val meta
    path package_files, stageAs: 'pkg/*'
    path version_files, stageAs: 'versions/*'
    path calls_fingerprint

    output:
    path "${meta.prefix}.versions.tsv", emit: versions
    path "${meta.prefix}.fingerprint.tsv", emit: fingerprint
    path "${meta.prefix}.contents.tsv", emit: contents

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
