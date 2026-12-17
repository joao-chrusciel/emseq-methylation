process REFERENCE_INDEX {
    tag "${params.reference_name}"
    label 'cpu_low'
    container params.container_tools
    publishDir "${params.genomes_root}/${params.reference_name}", mode: params.publish_mode, failOnError: true, pattern: "{${params.reference_name}.*,verify_report.txt}"

    input:
    path fasta
    path contigs

    output:
    path "${fasta}.fai", emit: fai
    path "${params.reference_name}.dict", emit: dict
    path 'verify_report.txt', emit: report
    path 'versions.reference_index.tsv', emit: versions

    script:
    def N = params.reference_name
    """
    samtools faidx ${fasta}
    samtools dict -u ${fasta} -o ${N}.dict ${fasta}
    build_reference.py verify \\
        --contigs ${contigs} \\
        --fai ${fasta}.fai \\
        --dict ${N}.dict > verify_report.txt
    samtools --version > st_version.txt 2>&1
    {
        printf 'REFERENCE_INDEX\\tsamtools\\t%s\\n' "\$(awk 'NR == 1 {print \$2}' st_version.txt)"
        printf 'REFERENCE_INDEX\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')"
    } > versions.reference_index.tsv
    """

    stub:
    def N = params.reference_name
    """
    touch ${fasta}.fai ${N}.dict verify_report.txt
    printf 'REFERENCE_INDEX\\tsamtools\\tstub\\n' > versions.reference_index.tsv
    """
}
