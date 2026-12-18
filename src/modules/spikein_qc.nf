process SPIKEIN_QC {
    tag "${meta.id}"
    label 'cpu_low'
    container params.container_tools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(cpg), path(chg), path(chh), path(aligned_flagstat), path(flagstat), path(idxstats)

    output:
    tuple val(meta), path("${meta.prefix}.contig_calls.tsv"), emit: contig_calls
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.spikein_qc.tsv'), emit: versions

    script:
    def P = meta.prefix
    """
    spikein_qc.py \\
        --cpg ${cpg} \\
        --chg ${chg} \\
        --chh ${chh} \\
        --idxstats ${idxstats} \\
        --sample ${meta.id} \\
        --out-spikein ${P}.spikein.tsv \\
        --out-contigs ${P}.contig_calls.tsv
    printf 'SPIKEIN_QC\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')" > versions.spikein_qc.tsv
    """

    stub:
    def P = meta.prefix
    """
    touch ${P}.spikein.tsv ${P}.contig_calls.tsv
    printf 'SPIKEIN_QC\\tpython\\tstub\\n' > versions.spikein_qc.tsv
    """
}
