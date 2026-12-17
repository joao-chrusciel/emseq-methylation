process METHYLDACKEL_EXTRACT {
    tag "${meta.id}"
    label 'cpu_high'
    container params.container_methyldackel
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.prefix}.CpG.bedGraph.gz"), path("${meta.prefix}.CHG.bedGraph.gz"), path("${meta.prefix}.CHH.bedGraph.gz"), emit: bedgraphs
    tuple val(meta), path("${meta.id}.calls_fingerprint.tsv"), emit: fingerprint
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.methyldackel_extract.tsv'), emit: versions

    script:
    def P = meta.prefix
    def S = meta.id
    def n_ot = params.md_nOT ? "--nOT ${params.md_nOT}" : ''
    def n_ob = params.md_nOB ? "--nOB ${params.md_nOB}" : ''
    """
    pids=()
    for c in CpG CHG CHH; do
        mkfifo ${S}_\${c}.bedGraph sha_\${c}.fifo lines_\${c}.fifo
        sha256sum < sha_\${c}.fifo > sha_\${c}.txt &
        pids+=(\$!)
        wc -l < lines_\${c}.fifo > lines_\${c}.txt &
        pids+=(\$!)
        { tee sha_\${c}.fifo lines_\${c}.fifo | bgzip -@ 2 -l 6 -c > ${P}.\${c}.bedGraph.gz; } < ${S}_\${c}.bedGraph &
        pids+=(\$!)
    done
    exec 3> ${S}_CpG.bedGraph 4> ${S}_CHG.bedGraph 5> ${S}_CHH.bedGraph
    md_rc=0
    MethylDackel extract \\
        -@ ${params.md_threads} \\
        -q ${params.md_min_mapq} \\
        -p ${params.md_min_phred} \\
        --maxInsertSize ${params.md_max_insert} \\
        --CHG --CHH \\
        ${n_ot} ${n_ob} \\
        -o ${S} \\
        ${fasta} ${bam} 2> ${P}.methyldackel.log || md_rc=\$?
    exec 3>&- 4>&- 5>&-
    for p in "\${pids[@]}"; do
        wait "\$p"
    done
    if [ "\$md_rc" != 0 ]; then
        echo "STOP MethylDackel extract exited \$md_rc" >&2
        exit 1
    fi
    if grep -E "Couldn't|\\[E::|rror" ${P}.methyldackel.log; then
        echo 'STOP MethylDackel extract reported an error' >&2
        exit 1
    fi
    printf 'context\\tuncompressed_sha256\\tuncompressed_lines\\n' > ${S}.calls_fingerprint.tsv
    for c in CpG CHG CHH; do
        n=\$(awk '{print \$1}' lines_\${c}.txt)
        if [ "\$n" -le 1 ]; then
            echo "STOP the \${c} bedGraph has no calls" >&2
            exit 1
        fi
        bgzip -t ${P}.\${c}.bedGraph.gz
        printf '%s\\t%s\\t%s\\n' "\$c" "\$(awk '{print \$1}' sha_\${c}.txt)" "\$n" >> ${S}.calls_fingerprint.tsv
    done
    rm -f ${S}_CpG.bedGraph ${S}_CHG.bedGraph ${S}_CHH.bedGraph sha_*.fifo lines_*.fifo
    MethylDackel --version > md_version.txt 2>&1
    printf 'METHYLDACKEL_EXTRACT\\tMethylDackel\\t%s\\n' "\$(awk 'NR == 1 {print \$1}' md_version.txt)" > versions.methyldackel_extract.tsv
    """

    stub:
    def P = meta.prefix
    def S = meta.id
    """
    for c in CpG CHG CHH; do
        printf '' | gzip > ${P}.\${c}.bedGraph.gz
    done
    touch ${P}.methyldackel.log
    printf 'context\\tuncompressed_sha256\\tuncompressed_lines\\n' > ${S}.calls_fingerprint.tsv
    printf 'METHYLDACKEL_EXTRACT\\tMethylDackel\\tstub\\n' > versions.methyldackel_extract.tsv
    """
}
