process REFERENCE_BUILD {
    tag "${params.reference_name}"
    label 'cpu_mid'
    container params.container_tools
    publishDir "${params.genomes_root}/${params.reference_name}", mode: params.publish_mode, failOnError: true, pattern: "{${params.reference_name}.*,build_report.txt}"

    input:
    path genome
    path genome_contigs
    path spikeins_table
    path spikein_fastas, stageAs: 'spikeins/*'

    output:
    path "${params.reference_name}.fa", emit: fasta
    path "${params.reference_name}.contigs.tsv", emit: contigs
    path 'build_report.txt', emit: report
    path 'versions.reference_build.tsv', emit: versions

    script:
    def N = params.reference_name
    def table = genome_contigs ? "--genome-contigs ${genome_contigs}" : ''
    def spikes = (spikein_fastas instanceof List ? spikein_fastas : [spikein_fastas]).collect { f -> "--spikein ${f}" }.join(' ')
    """
    build_reference.py build \\
        --genome ${genome} \\
        ${table} \\
        --spikeins ${spikeins_table} \\
        ${spikes} \\
        --fasta ${N}.fa \\
        --contigs ${N}.contigs.tsv > build_report.txt
    printf 'REFERENCE_BUILD\\tpython\\t%s\\n' "\$(python3 -c 'import platform; print(platform.python_version())')" > versions.reference_build.tsv
    """

    stub:
    def N = params.reference_name
    """
    touch ${N}.fa build_report.txt
    printf 'name\\tlength\\tmd5\\tsha512t24u\\taccession\\trole\\tsource_name\\tsource_file\\n' > ${N}.contigs.tsv
    printf 'REFERENCE_BUILD\\tpython\\tstub\\n' > versions.reference_build.tsv
    """
}
