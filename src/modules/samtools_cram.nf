process SAMTOOLS_CRAM {
    tag "${meta.id}"
    label 'cpu_mid'
    container params.container_samtools
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(bam), path(bai), path(removed), path(removed_bai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.prefix}.cram"), path("${meta.prefix}.cram.crai"), emit: cram
    tuple val(meta), path(params.keep_removed ? "${meta.prefix}.removed.cram" : "${meta.id}.removed.cram"), path(params.keep_removed ? "${meta.prefix}.removed.cram.crai" : "${meta.id}.removed.cram.crai"), emit: removed
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.samtools_cram.tsv'), emit: versions

    script:
    def P = meta.prefix
    def R = params.keep_removed ? "${meta.prefix}.removed.cram" : "${meta.id}.removed.cram"
    """
    ref=\$(readlink -f ${fasta})
    samtools view -@ ${task.cpus} -C -T "\$ref" --write-index -o ${P}.cram ${bam}
    samtools view -@ ${task.cpus} -C -T "\$ref" --write-index -o ${R} ${removed}
    htsfile ${P}.cram > ${P}.cram_format.txt
    grep -qF 'CRAM version 3.1' ${P}.cram_format.txt || { echo 'STOP the CRAM is not version 3.1' >&2; exit 1; }
    for c in ${P}.cram ${R}; do
        if samtools view -H "\$c" | grep '^@SQ' | grep -F "UR:\$PWD" > /dev/null; then
            echo "STOP \$c names the task folder as its reference (UR)" >&2
            exit 1
        fi
    done
    samtools --version > st_version.txt 2>&1
    printf 'SAMTOOLS_CRAM\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)" > versions.samtools_cram.tsv
    """

    stub:
    def P = meta.prefix
    def R = params.keep_removed ? "${meta.prefix}.removed.cram" : "${meta.id}.removed.cram"
    """
    touch ${P}.cram ${P}.cram.crai ${P}.cram_format.txt ${R} ${R}.crai
    printf 'SAMTOOLS_CRAM\\tsamtools\\tstub\\n' > versions.samtools_cram.tsv
    """
}
