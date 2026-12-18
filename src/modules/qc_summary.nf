process QC_SUMMARY {
    tag "${meta.id}"
    label 'cpu_low'
    container params.container_tools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(tg_r1_json), path(tg_r2_json), path(aligned_flagstat), path(flagstat), path(idxstats), path(filter_counts), path(cram_check), path(contig_calls)
    path contigs

    output:
    tuple val(meta), path("${meta.prefix}.qc_summary.tsv"), emit: summary
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.qc_summary.tsv'), emit: versions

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
        --calls-skip '${params.calls_check_skip ?: ''}' \\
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
