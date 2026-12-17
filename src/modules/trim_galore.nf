process TRIM_GALORE {
    tag "${meta.id}"
    label 'cpu_high'
    container params.container_trimgalore
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*", enabled: params.stop_after == 'none'
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}/trimmed" }, mode: params.publish_mode, failOnError: true, enabled: params.stop_after == 'trim'

    input:
    tuple val(meta), path(r1), path(r2)

    output:
    tuple val(meta), path("${meta.id}_val_1.fq.gz"), path("${meta.id}_val_2.fq.gz"), emit: reads
    tuple val(meta), path("${meta.prefix}.R1.trimming_report.json"), path("${meta.prefix}.R2.trimming_report.json"), emit: json
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.trim_galore.tsv'), emit: versions

    script:
    def P = meta.prefix
    def adapter = params.trim_adapter == 'illumina' ? '--illumina' : ''
    def polyg = [auto: '', force: '--poly_g', off: '--no_poly_g'][params.trim_poly_g]
    def clip2 = params.trim_clip_r2 > 0 ? "--clip_R2 ${params.trim_clip_r2}" : ''
    def clip3 = params.trim_three_prime_clip_r1 > 0 ? "--three_prime_clip_R1 ${params.trim_three_prime_clip_r1}" : ''
    def fastqc = params.trim_fastqc ? '--fastqc' : ''
    def rename_fastqc = params.trim_fastqc ? """
    mv ${meta.id}_val_1_fastqc.html ${P}.R1_fastqc.html
    mv ${meta.id}_val_1_fastqc.zip ${P}.R1_fastqc.zip
    mv ${meta.id}_val_2_fastqc.html ${P}.R2_fastqc.html
    mv ${meta.id}_val_2_fastqc.zip ${P}.R2_fastqc.zip
    """ : ''
    """
    trim_galore \\
        --paired \\
        --quality ${params.trim_quality} \\
        --length ${params.trim_length} \\
        ${clip2} \\
        ${clip3} \\
        ${adapter} \\
        ${polyg} \\
        ${fastqc} \\
        --cores ${params.trim_cores} \\
        --compression ${params.trim_compression} \\
        --basename ${meta.id} \\
        -o . \\
        ${r1} ${r2} > ${P}.trim_galore.log 2>&1
    mv ${r1}_trimming_report.txt ${P}.R1.trimming_report.txt
    mv ${r1}_trimming_report.json ${P}.R1.trimming_report.json
    mv ${r2}_trimming_report.txt ${P}.R2.trimming_report.txt
    mv ${r2}_trimming_report.json ${P}.R2.trimming_report.json
    ${rename_fastqc}
    test -s ${meta.id}_val_1.fq.gz
    test -s ${meta.id}_val_2.fq.gz
    trim_galore --version > tg_version.txt 2>&1
    printf 'TRIM_GALORE\\ttrim_galore\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' tg_version.txt)" > versions.trim_galore.tsv
    """

    stub:
    def P = meta.prefix
    def fq = params.trim_fastqc ? "touch ${P}.R1_fastqc.html ${P}.R1_fastqc.zip ${P}.R2_fastqc.html ${P}.R2_fastqc.zip" : ''
    """
    printf '' | gzip > ${meta.id}_val_1.fq.gz
    printf '' | gzip > ${meta.id}_val_2.fq.gz
    touch ${P}.trim_galore.log ${P}.R1.trimming_report.txt ${P}.R2.trimming_report.txt
    printf '{}\\n' > ${P}.R1.trimming_report.json
    printf '{}\\n' > ${P}.R2.trimming_report.json
    ${fq}
    printf 'TRIM_GALORE\\ttrim_galore\\tstub\\n' > versions.trim_galore.tsv
    """
}
