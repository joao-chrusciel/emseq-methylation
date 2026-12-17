process QC_SUMMARY {
    tag "${meta.id}"
    container params.container_tools
    publishDir "${params.outdir}/package", mode: 'link', failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(tg_r1_json), path(tg_r2_json)
    tuple val(meta2), path(aligned_flagstat), path(flagstat), path(idxstats)
    tuple val(meta3), path(filter_counts)
    tuple val(meta4), path(cram_check)
    tuple val(meta5), path(contig_calls)
    path contigs

    output:
    path "${meta.prefix}.*", emit: pkg
    path 'versions.qc_summary.tsv', emit: versions

    script:
    def P = meta.prefix
    """
    qc_summary.py \\
        --sample ${meta.id} \\
        --tg-r1-json ${tg_r1_json} \\
        --tg-r2-json ${tg_r2_json} \\
        --clip-r2 ${params.trim_clip_r2} \\
        --three-prime-clip-r1 ${params.trim_three_prime_clip_r1} \\
        --aligned-flagstat ${aligned_flagstat} \\
        --final-flagstat ${flagstat} \\
        --final-idxstats ${idxstats} \\
        --filter-counts ${filter_counts} \\
        --cram-check ${cram_check} \\
        --contig-calls ${contig_calls} \\
        --contigs ${contigs} \\
        --out ${P}.qc_summary.tsv
    printf 'QC_SUMMARY\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')" > versions.qc_summary.tsv
    """

    stub:
    def P = meta.prefix
    """
    touch ${P}.qc_summary.tsv
    printf 'QC_SUMMARY\\tpython\\tstub\\n' > versions.qc_summary.tsv
    """
}
