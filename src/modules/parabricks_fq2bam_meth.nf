def pbrunArguments(meta, r1, r2, index_dir, fasta_name) {
    def S = meta.id
    def P = meta.prefix
    def rg = "@RG\\tID:${S}\\tSM:${S}\\tLB:${meta.library}\\tPL:ILLUMINA\\tPU:${S}"
    def md = params.markdup == 'picard' ? '--no-markdups' : "--out-duplicate-metrics ${P}.pb_duplicate_metrics.txt --optical-duplicate-pixel-distance ${params.optical_pixel_distance}"
    def low = params.pb_low_memory ? '--low-memory' : ''
    def monitor = params.pb_monitor_usage ? '--monitor-usage' : ''
    return [
        "--ref ${index_dir}/${fasta_name}",
        "--in-fq ${r1} ${r2} '${rg}'",
        "--out-bam ${S}.aligned.bam",
        "--bwa-options '-U ${params.bwa_unpaired_penalty} -K ${params.bwa_batch_bases}'",
        md,
        "--memory-limit ${params.pb_memory_limit_gb}",
        "--bwa-primary-cpus ${params.pb_primary_cpus}",
        '--num-gpus 1',
        low,
        monitor,
        "--tmp-dir \"\$PWD/pbtmp\"",
    ].findAll { s -> s }.join(' \\\n        ')
}

def unpairedGate(P) {
    if (params.bwa_unpaired_penalty == 100) {
        return ''
    }
    return "grep -qF -- 'overriding default value for `-U`' ${P}.parabricks.log || { echo 'STOP pbrun did not report the -U override' >&2; exit 1; }"
}

process PARABRICKS_FQ2BAM_METH {
    tag "${meta.id}"
    label 'gpu'
    container params.container_parabricks
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}" }, mode: params.publish_mode, failOnError: true, pattern: "*.${params.label}.*", enabled: params.stop_after == 'none'
    publishDir path: { "${params.results_root}/${params.run_id}/${meta.id}/aligned" }, mode: params.publish_mode, failOnError: true, enabled: params.stop_after == 'align'

    input:
    tuple val(meta), path(r1), path(r2)
    path index_dir
    val fasta_name

    output:
    tuple val(meta), path("${meta.id}.aligned.bam"), path("${meta.id}.aligned.bam.bai"), emit: bam
    tuple val(meta), path("${meta.prefix}.*"), emit: pkg
    tuple val(meta), path('versions.parabricks.tsv'), emit: versions
    path 'cuda_env.txt', emit: cuda

    script:
    def P = meta.prefix
    def S = meta.id
    if (task.memory && params.pb_memory_limit_gb >= task.memory.toGiga()) {
        error("STOP pb_memory_limit_gb (${params.pb_memory_limit_gb}) must be below the memory of the Parabricks task (${task.memory})")
    }
    if (task.cpus < params.pb_primary_cpus) {
        error("STOP the Parabricks task has ${task.cpus} CPUs, fewer than pb_primary_cpus (${params.pb_primary_cpus})")
    }
    """
    printf '%s\\n' "\${CUDA_VISIBLE_DEVICES:-unset}" > cuda_env.txt
    mkdir -p pbtmp
    pbrun fq2bam_meth \\
        ${pbrunArguments(meta, r1, r2, index_dir, fasta_name)} \\
        --logfile "\$PWD/pbrun_internal.log" \\
        --x3 > ${P}.parabricks.log 2>&1
    ${unpairedGate(P)}
    if [ -s pbrun_internal.log ]; then
        printf '\\n==== pbrun --logfile ====\\n' >> ${P}.parabricks.log
        cat pbrun_internal.log >> ${P}.parabricks.log
    fi
    test -s ${S}.aligned.bam
    if [ ! -s ${S}.aligned.bam.bai ]; then
        samtools index -@ 4 ${S}.aligned.bam
    fi
    pbrun version > pb_version.txt 2>&1
    printf 'PARABRICKS_FQ2BAM_METH\\tpbrun\\t%s\\n' "\$(awk '/^pbrun:/ {print \$2}' pb_version.txt)" > versions.parabricks.tsv
    """

    stub:
    def P = meta.prefix
    def S = meta.id
    def md_touch = params.markdup == 'picard' ? '' : "touch ${P}.pb_duplicate_metrics.txt"
    """
    printf '%s\\n' "\${CUDA_VISIBLE_DEVICES:-unset}" > cuda_env.txt
    mkdir -p pbtmp
    if command -v pbrun > /dev/null 2>&1; then
        pbrun fq2bam_meth \\
            ${pbrunArguments(meta, r1, r2, index_dir, fasta_name)} \\
            --dry-run \\
            --x3 > ${P}.parabricks.log 2>&1
        ${unpairedGate(P)}
        grep -qF 'All dry run checks passed' ${P}.parabricks.log
        pbrun version > pb_version.txt 2>&1
    else
        printf 'pbrun not found, dry run skipped\\n' > ${P}.parabricks.log
        printf 'pbrun: stub\\n' > pb_version.txt
    fi
    touch ${S}.aligned.bam ${S}.aligned.bam.bai
    ${md_touch}
    printf 'PARABRICKS_FQ2BAM_METH\\tpbrun\\t%s\\n' "\$(awk '/^pbrun:/ {print \$2}' pb_version.txt)" > versions.parabricks.tsv
    """
}
