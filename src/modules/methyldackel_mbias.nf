process METHYLDACKEL_MBIAS {
    tag "${meta.id}"
    label 'cpu_mid'
    container params.container_methyldackel
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*"

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.methyldackel_mbias.tsv'), emit: versions

    script:
    def P = meta.prefix
    """
    for c in CpG CHG CHH; do
        case "\$c" in
            CpG) ctx='' ;;
            CHG) ctx='--noCpG --CHG' ;;
            CHH) ctx='--noCpG --CHH' ;;
        esac
        MethylDackel mbias \\
            -@ ${task.cpus} \\
            -q ${params.md_min_mapq} \\
            -p ${params.md_min_phred} \\
            --maxInsertSize ${params.md_max_insert} \\
            \$ctx \\
            ${fasta} ${bam} ${P}.mbias_\${c} \\
            --txt > ${P}.mbias_\${c}.txt 2> ${P}.mbias_\${c}.log
        if grep -E "Couldn't|\\[E::" ${P}.mbias_\${c}.log; then
            echo "STOP MethylDackel mbias reported an error for \${c}" >&2
            exit 1
        fi
        for s in OT OB; do
            for r in 1 2; do
                if ! awk -v s="\$s" -v r="\$r" '\$1 == s && \$2 == r {n++} END {exit n > 0 ? 0 : 1}' ${P}.mbias_\${c}.txt; then
                    echo "STOP the \${c} M-bias table has no rows for strand \$s read \$r" >&2
                    exit 1
                fi
            done
            test -s ${P}.mbias_\${c}_\${s}.svg
        done
    done
    MethylDackel --version > md_version.txt 2>&1
    printf 'METHYLDACKEL_MBIAS\\tMethylDackel\\t%s\\n' "\$(awk 'NR == 1 {print \$1}' md_version.txt)" > versions.methyldackel_mbias.tsv
    """

    stub:
    def P = meta.prefix
    """
    for c in CpG CHG CHH; do
        touch ${P}.mbias_\${c}.txt ${P}.mbias_\${c}.log ${P}.mbias_\${c}_OT.svg ${P}.mbias_\${c}_OB.svg
    done
    printf 'METHYLDACKEL_MBIAS\\tMethylDackel\\tstub\\n' > versions.methyldackel_mbias.tsv
    """
}
