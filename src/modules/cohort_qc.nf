process COHORT_QC {
    tag "${params.run_id}"
    label 'process_single'
    container params.container_tools
    publishDir "${params.results_root}/${params.run_id}", mode: params.publish_mode, failOnError: true

    input:
    path summaries, stageAs: 'summaries/*'

    output:
    path "qc_summary_${params.run_id}.tsv", emit: table

    script:
    """
    out=qc_summary_${params.run_id}.tsv
    printf 'sample\\tcheck\\tstatus\\tobserved\\texpected\\tnote\\n' > \$out
    for f in \$(ls summaries/*.qc_summary.tsv | LC_ALL=C sort); do
        s=\$(awk -F '\\t' '\$1 == "sample" {print \$3; exit}' "\$f")
        awk -F '\\t' -v OFS='\\t' -v s="\$s" 'NR > 1 && \$1 != "sample" {print s, \$0}' "\$f" >> \$out
    done
    """

    stub:
    """
    printf 'sample\\tcheck\\tstatus\\tobserved\\texpected\\tnote\\n' > qc_summary_${params.run_id}.tsv
    """
}
