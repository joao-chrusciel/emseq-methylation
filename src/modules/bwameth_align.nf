process BWAMETH_ALIGN {
    tag "${meta.id}"
    label 'cpu_high'
    container params.container_bwameth
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*", enabled: params.stop_after == 'none'
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}/aligned" }, mode: params.publish_mode, failOnError: true, enabled: params.stop_after == 'align'

    input:
    tuple val(meta), path(r1), path(r2)
    path index_dir
    val fasta_name

    output:
    tuple val(meta), path("${meta.id}.aligned.bam"), path("${meta.id}.aligned.bam.bai"), emit: bam
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.bwameth.tsv'), emit: versions

    script:
    def P = meta.prefix
    def S = meta.id
    def U = params.bwa_unpaired_penalty
    def K = params.bwa_batch_bases
    def rg = "@RG\\tID:${S}\\tSM:${S}\\tLB:${meta.library}\\tPL:ILLUMINA\\tPU:${S}"
    def sort_threads = Math.max(1, Math.min(4, (task.cpus as int).intdiv(4)))
    """
    export BWA_METH_SKIP_TIME_CHECKS=1
    mkdir -p sorttmp
    bwameth.py \\
        --reference ${index_dir}/${fasta_name} \\
        -t ${task.cpus} \\
        --read-group '${rg}' \\
        -U${U} -K${K} \\
        ${r1} ${r2} 2> ${P}.bwameth.log \\
        | samtools sort -@ ${sort_threads} -m 768M -T sorttmp/${S} -o ${S}.aligned.bam -
    samtools index -@ ${sort_threads} ${S}.aligned.bam
    grep -qF -- "-U${U} -K${K}" ${P}.bwameth.log || { echo 'STOP bwameth.py did not pass -U and -K to bwa' >&2; exit 1; }
    bwameth.py --version > bm_version.txt 2>&1
    bwa > bwa_version.txt 2>&1 || true
    samtools --version > st_version.txt 2>&1
    {
        printf 'BWAMETH_ALIGN\\tbwameth\\t%s\\n' "\$(awk '/^bwa-meth/ {print \$2}' bm_version.txt)"
        printf 'BWAMETH_ALIGN\\tbwa\\t%s\\n' "\$(awk '/^Version:/ {print \$2}' bwa_version.txt)"
        printf 'BWAMETH_ALIGN\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)"
    } > versions.bwameth.tsv
    """

    stub:
    def P = meta.prefix
    def S = meta.id
    """
    touch ${S}.aligned.bam ${S}.aligned.bam.bai ${P}.bwameth.log
    printf 'BWAMETH_ALIGN\\tbwameth\\tstub\\n' > versions.bwameth.tsv
    """
}
