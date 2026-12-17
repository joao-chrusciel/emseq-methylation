process BAM_QC {
    tag "${meta.id}"
    label 'cpu_mid'
    container params.container_samtools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(aligned), path(aligned_bai), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.prefix}.aligned.flagstat.txt"), path("${meta.prefix}.flagstat.txt"), path("${meta.prefix}.idxstats.tsv"), emit: stats
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.bam_qc.tsv'), emit: versions

    script:
    def P = meta.prefix
    """
    samtools flagstat -@ ${task.cpus} ${aligned} > ${P}.aligned.flagstat.txt
    samtools flagstat -@ ${task.cpus} ${bam} > ${P}.flagstat.txt
    samtools stats -@ ${task.cpus} ${bam} > ${P}.stats.txt
    samtools idxstats ${bam} > ${P}.idxstats.tsv
    samtools --version > st_version.txt 2>&1
    printf 'BAM_QC\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)" > versions.bam_qc.tsv
    """

    stub:
    def P = meta.prefix
    """
    touch ${P}.aligned.flagstat.txt ${P}.flagstat.txt ${P}.stats.txt ${P}.idxstats.tsv
    printf 'BAM_QC\\tsamtools\\tstub\\n' > versions.bam_qc.tsv
    """
}
