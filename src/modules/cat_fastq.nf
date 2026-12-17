process CAT_FASTQ {
    tag "${meta.id}"
    label 'process_single'
    container params.container_tools

    input:
    tuple val(meta), path(r1, stageAs: 'r1/*/*'), path(r2, stageAs: 'r2/*/*')

    output:
    tuple val(meta), path("${meta.id}_1.fastq.gz"), path("${meta.id}_2.fastq.gz"), emit: reads

    script:
    """
    cat ${r1.join(' ')} > ${meta.id}_1.fastq.gz
    cat ${r2.join(' ')} > ${meta.id}_2.fastq.gz
    """

    stub:
    """
    printf '' | gzip > ${meta.id}_1.fastq.gz
    printf '' | gzip > ${meta.id}_2.fastq.gz
    """
}
