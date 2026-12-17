process PICARD_MARKDUPLICATES {
    tag "${meta.id}"
    label 'memory_high'
    container params.container_picard
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.markdup.bam"), emit: bam
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.picard.tsv'), emit: versions

    script:
    def P = meta.prefix
    def S = meta.id
    def xmx = Math.max(512, (task.memory.toMega() * 0.8) as long)
    """
    mkdir -p picard_tmp
    picard -Xmx${xmx}m MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${S}.markdup.bam \\
        --METRICS_FILE ${P}.markdup_metrics.txt \\
        --REMOVE_DUPLICATES false \\
        --OPTICAL_DUPLICATE_PIXEL_DISTANCE ${params.optical_pixel_distance} \\
        --VALIDATION_STRINGENCY LENIENT \\
        --PROGRAM_RECORD_ID null \\
        --TMP_DIR ./picard_tmp > ${P}.markdup.log 2>&1
    test -s ${S}.markdup.bam
    picard MarkDuplicates --version > pi_version.txt 2>&1 || true
    printf 'PICARD_MARKDUPLICATES\\tpicard\\t%s\\n' "\$(awk -F 'Version:' 'NF > 1 {print \$2; exit}' pi_version.txt)" > versions.picard.tsv
    """

    stub:
    def P = meta.prefix
    def S = meta.id
    """
    touch ${S}.markdup.bam ${P}.markdup_metrics.txt ${P}.markdup.log
    printf 'PICARD_MARKDUPLICATES\\tpicard\\tstub\\n' > versions.picard.tsv
    """
}
