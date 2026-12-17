process BWAMETH_INDEX {
    tag "${params.reference_name}"
    label 'index'
    container params.container_bwameth
    publishDir "${params.genomes_root}/${params.reference_name}", mode: params.publish_mode, failOnError: true, pattern: 'BwamethIndex'

    input:
    path fasta

    output:
    path 'BwamethIndex', emit: index_dir
    path 'versions.bwameth_index.tsv', emit: versions

    script:
    """
    mkdir BwamethIndex
    cp -L ${fasta} BwamethIndex/${fasta}
    cd BwamethIndex
    bwameth.py index ${fasta} > ../bwameth_index.log 2>&1
    cd ..
    bwameth.py --version > bm_version.txt 2>&1
    bwa > bwa_version.txt 2>&1 || true
    {
        printf 'BWAMETH_INDEX\\tbwameth\\t%s\\n' "\$(awk '/^bwa-meth/ {print \$2}' bm_version.txt)"
        printf 'BWAMETH_INDEX\\tbwa\\t%s\\n' "\$(awk '/^Version:/ {print \$2}' bwa_version.txt)"
    } > versions.bwameth_index.tsv
    """

    stub:
    """
    mkdir BwamethIndex
    touch BwamethIndex/${fasta}
    for s in '' .amb .ann .bwt .pac .sa; do
        touch "BwamethIndex/${fasta}.bwameth.c2t\$s"
    done
    printf 'BWAMETH_INDEX\\tbwameth\\tstub\\n' > versions.bwameth_index.tsv
    """
}
