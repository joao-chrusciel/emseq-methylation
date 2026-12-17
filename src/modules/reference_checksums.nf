process REFERENCE_CHECKSUMS {
    tag "${params.reference_name}"
    label 'cpu_low'
    container params.container_tools
    publishDir "${params.genomes_root}/${params.reference_name}", mode: params.publish_mode, failOnError: true

    input:
    path files, stageAs: 'ref/*'
    path index_dir, stageAs: 'ref/BwamethIndex'
    path version_files, stageAs: 'versions/*'

    output:
    path 'SHA256SUMS', emit: sums
    path "${params.reference_name}.versions.tsv", emit: versions

    script:
    def N = params.reference_name
    """
    printf 'process\\ttool\\tversion\\n' > ${N}.versions.tsv
    cat versions/* | LC_ALL=C sort -u >> ${N}.versions.tsv
    cp ${N}.versions.tsv ref/
    cd ref
    find -L . -type f | sed 's|^\\./||' | LC_ALL=C sort | while IFS= read -r f; do
        sha256sum "\$f"
    done > ../SHA256SUMS
    sha256sum -c ../SHA256SUMS > /dev/null
    """

    stub:
    def N = params.reference_name
    """
    printf 'process\\ttool\\tversion\\n' > ${N}.versions.tsv
    touch SHA256SUMS
    """
}
