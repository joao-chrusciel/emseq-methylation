process CRAM_VERIFY {
    tag "${meta.id}"
    container params.container_tools
    publishDir "${params.outdir}/package", mode: 'link', failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path(removed), path(removed_bai)
    tuple val(meta3), path(cram), path(crai)
    tuple val(meta4), path(removed_cram), path(removed_crai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.prefix}.cram_check.tsv"), emit: check
    path "${meta.prefix}.*", emit: pkg
    path 'versions.cram_verify.tsv', emit: versions

    script:
    def P = meta.prefix
    """
    cram_compare.py \\
        --ref ${fasta} \\
        --threads ${task.cpus} \\
        --pair main ${bam} ${cram} \\
        --pair removed ${removed} ${removed_cram} \\
        --out ${P}.cram_check.tsv
    samtools --version > st_version.txt 2>&1
    {
        printf 'CRAM_VERIFY\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)"
        printf 'CRAM_VERIFY\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')"
    } > versions.cram_verify.tsv
    """

    stub:
    def P = meta.prefix
    """
    printf 'label\\tstatus\\n' > ${P}.cram_check.tsv
    printf 'CRAM_VERIFY\\tsamtools\\tstub\\n' > versions.cram_verify.tsv
    """
}
