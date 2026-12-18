process FRAGMENT_FILTER {
    tag "${meta.id}"
    label 'cpu_mid'
    container params.container_tools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.filtered.bam"), path("${meta.id}.filtered.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.removed.bam"), path("${meta.id}.removed.bam.bai"), emit: removed
    tuple val(meta), path("${meta.id}.drop_qnames.txt"), emit: drop
    tuple val(meta), path("${meta.prefix}.filter_counts.tsv"), emit: counts
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.fragment_filter.tsv'), emit: versions

    script:
    def P = meta.prefix
    def S = meta.id
    def clear_dup = params.markdup == 'both' ? '--remove-flags 0x400' : ''
    def enabled = params.filter_enabled ? '--enabled' : '--disabled'
    """
    fragment_filter.py scan \\
        --bam ${bam} \\
        --threads ${task.cpus} \\
        --sample ${S} \\
        --xs-over-as ${params.filter_xs_over_as} \\
        --dark-min-g-fraction ${params.filter_dark_min_g_fraction} \\
        --dark-min-leading-g ${params.filter_dark_min_leading_g} \\
        ${enabled} \\
        --drop-out ${S}.drop_qnames.txt \\
        --counts-out scan_counts.tsv \\
        --reasons-out ${P}.drop_reasons.tsv.gz
    samtools view -@ ${task.cpus} -b \\
        -N ^${S}.drop_qnames.txt \\
        -U ${S}.removed.bam \\
        --save-counts ${P}.filter_pass2.json \\
        ${clear_dup} \\
        -o ${S}.filtered.bam \\
        ${bam}
    samtools index -@ ${task.cpus} ${S}.filtered.bam
    samtools index ${S}.removed.bam
    samtools idxstats ${bam} > aligned.idxstats.tsv
    removed_primary=\$(samtools view -c -F 0x900 ${S}.removed.bam)
    fragment_filter.py verify \\
        --scan scan_counts.tsv \\
        --pass2 ${P}.filter_pass2.json \\
        --idxstats aligned.idxstats.tsv \\
        --removed-primary "\$removed_primary" \\
        --out ${P}.filter_counts.tsv
    samtools --version > st_version.txt 2>&1
    {
        printf 'FRAGMENT_FILTER\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)"
        printf 'FRAGMENT_FILTER\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')"
    } > versions.fragment_filter.tsv
    """

    stub:
    def P = meta.prefix
    def S = meta.id
    """
    touch ${S}.filtered.bam ${S}.filtered.bam.bai ${S}.removed.bam ${S}.removed.bam.bai ${S}.drop_qnames.txt
    touch ${P}.filter_counts.tsv ${P}.filter_pass2.json
    printf '' | gzip > ${P}.drop_reasons.tsv.gz
    printf 'FRAGMENT_FILTER\\tsamtools\\tstub\\n' > versions.fragment_filter.tsv
    """
}
