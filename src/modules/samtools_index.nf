process SAMTOOLS_INDEX {
    tag "${meta.id}"
    label 'cpu_mid'
    container params.container_samtools

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path(bam, includeInputs: true), path("${bam}.bai"), emit: bam
    tuple val(meta), path('versions.samtools_index.tsv'), emit: versions

    script:
    """
    samtools index -@ ${task.cpus} ${bam}
    samtools --version > st_version.txt 2>&1
    printf 'SAMTOOLS_INDEX\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)" > versions.samtools_index.tsv
    """

    stub:
    """
    touch ${bam}.bai
    printf 'SAMTOOLS_INDEX\\tsamtools\\tstub\\n' > versions.samtools_index.tsv
    """
}
