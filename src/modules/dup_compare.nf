process DUP_COMPARE {
    tag "${meta.id}"
    label 'cpu_mid'
    container params.container_tools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(aligned), path(aligned_bai), path(markdup), path(markdup_bai), path(drop)

    output:
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.dup_compare.tsv'), emit: versions

    script:
    def P = meta.prefix
    """
    dup_compare.py \\
        --aligned ${aligned} \\
        --drop ${drop} \\
        --markdup ${markdup} \\
        --min-mapq ${params.md_min_mapq} \\
        --threads ${task.cpus} \\
        --out ${P}.dup_compare.tsv
    samtools --version > st_version.txt 2>&1
    {
        printf 'DUP_COMPARE\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)"
        printf 'DUP_COMPARE\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')"
    } > versions.dup_compare.tsv
    """

    stub:
    def P = meta.prefix
    """
    touch ${P}.dup_compare.tsv
    printf 'DUP_COMPARE\\tsamtools\\tstub\\n' > versions.dup_compare.tsv
    """
}
