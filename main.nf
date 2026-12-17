include { TRIM_GALORE } from './modules/local/trim_galore'
include { PARABRICKS_FQ2BAM_METH } from './modules/local/parabricks_fq2bam_meth'
include { BWAMETH_ALIGN } from './modules/local/bwameth_align'
include { FRAGMENT_FILTER } from './modules/local/fragment_filter'
include { PICARD_MARKDUPLICATES } from './modules/local/picard_markduplicates'
include { SAMTOOLS_INDEX } from './modules/local/samtools_index'
include { METHYLDACKEL_EXTRACT } from './modules/local/methyldackel_extract'
include { METHYLDACKEL_MBIAS } from './modules/local/methyldackel_mbias'
include { SAMTOOLS_CRAM } from './modules/local/samtools_cram'
include { CRAM_VERIFY } from './modules/local/cram_verify'
include { BAM_QC } from './modules/local/bam_qc'
include { SPIKEIN_QC } from './modules/local/spikein_qc'
include { DUP_COMPARE } from './modules/local/dup_compare'
include { QC_SUMMARY } from './modules/local/qc_summary'
include { PACKAGE_MANIFEST } from './modules/local/package_manifest'

def allowedParameters() {
    return [
        'sample', 'library', 'reads_1', 'reads_2', 'members_1', 'members_2', 'outdir', 'label',
        'reference_fasta', 'bwameth_index_dir', 'aligner', 'start_from', 'stop_after',
        'trim_quality', 'trim_length', 'trim_clip_r2', 'trim_three_prime_clip_r1', 'trim_adapter',
        'trim_poly_g', 'trim_cores', 'trim_compression', 'trim_fastqc',
        'bwa_unpaired_penalty', 'bwa_batch_bases',
        'pb_memory_limit_gb', 'pb_primary_cpus', 'pb_low_memory', 'pb_monitor_usage',
        'markdup', 'optical_pixel_distance',
        'filter_enabled', 'filter_xs_over_as', 'filter_dark_min_g_fraction', 'filter_dark_min_leading_g', 'keep_removed',
        'md_min_mapq', 'md_min_phred', 'md_max_insert', 'md_nOT', 'md_nOB', 'md_threads',
        'container_parabricks', 'container_trimgalore', 'container_methyldackel', 'container_bwameth',
        'container_picard', 'container_samtools', 'container_tools',
        'executor_cpus', 'executor_memory_gb', 'test_mode',
    ] as Set
}

def stopRun(String message) {
    error("STOP ${message}")
}

def requireChoice(String key, List choices) {
    if (!(params[key] in choices)) {
        stopRun("${key} must be one of ${choices.join(', ')}, not '${params[key]}'")
    }
}

def requireInt(String key, Integer min, Integer max = null) {
    def v = params[key]
    if (!(v instanceof Integer || v instanceof Long) || v < min || (max != null && v > max)) {
        stopRun("${key} must be an integer${max != null ? " from ${min} to ${max}" : " of at least ${min}"}, not '${v}'")
    }
}

def requireBool(String key) {
    if (!(params[key] instanceof Boolean)) {
        stopRun("${key} must be true or false, not '${params[key]}'")
    }
}

def requireFile(String key) {
    def v = params[key]
    if (!v || !file(v.toString()).isFile()) {
        stopRun("${key} must name an existing file, not '${v}'")
    }
}

def contigsTablePath() {
    return params.reference_fasta.toString().replaceAll(/\.fa$/, '.contigs.tsv')
}

def validateParameters() {
    def unknown = params.keySet().findAll { !(it in allowedParameters()) }
    if (unknown) {
        stopRun("unknown parameters: ${unknown.sort().join(', ')}")
    }
    requireBool('test_mode')
    def samplePattern = /^[A-Za-z][A-Za-z0-9_-]*$/
    if (!((params.sample ?: '').toString() ==~ samplePattern)) {
        stopRun("sample must match ${samplePattern}, not '${params.sample}'")
    }
    if (!((params.library ?: '').toString() ==~ /^[A-Za-z0-9_.-]+$/)) {
        stopRun("library must be a library identifier (letters, digits, '_', '.', '-'), not '${params.library}'")
    }
    if (!((params.label ?: '').toString() ==~ /^[A-Za-z0-9]+$/)) {
        stopRun("label must be letters and digits, not '${params.label}'")
    }
    if (!params.outdir || !params.outdir.toString().startsWith('/')) {
        stopRun("outdir must be an absolute path, not '${params.outdir}'")
    }
    if (file("${params.outdir}/package/SHA256SUMS").exists()) {
        stopRun("${params.outdir}/package is sealed (SHA256SUMS); nothing is published into a sealed package")
    }
    ['package', 'trimmed', 'aligned'].each { sub ->
        if (file("${params.outdir}/${sub}").exists() && !workflow.resume) {
            stopRun("${params.outdir}/${sub} exists; a new launch never publishes into an existing folder (resume the interrupted run with -resume, or give a new outdir)")
        }
    }
    requireChoice('aligner', ['parabricks', 'bwameth'])
    requireChoice('start_from', ['raw', 'trimmed'])
    requireChoice('stop_after', ['trim', 'align', 'none'])
    requireChoice('trim_adapter', ['auto', 'illumina'])
    requireChoice('trim_poly_g', ['auto', 'force', 'off'])
    requireChoice('markdup', ['picard', 'parabricks', 'both'])
    if (params.start_from == 'trimmed' && params.stop_after != 'align') {
        stopRun("start_from trimmed is only for alignment-only runs (stop_after align)")
    }
    if (params.aligner == 'bwameth' && params.markdup != 'picard') {
        stopRun("markdup ${params.markdup} needs Parabricks duplicate flags; with aligner bwameth use markdup picard")
    }
    ['trim_fastqc', 'pb_low_memory', 'pb_monitor_usage', 'filter_enabled', 'keep_removed'].each { requireBool(it) }
    requireInt('trim_quality', 0, 60)
    requireInt('trim_length', 1)
    requireInt('trim_clip_r2', 0)
    requireInt('trim_three_prime_clip_r1', 0)
    requireInt('trim_cores', 1)
    requireInt('trim_compression', 1, 9)
    requireInt('bwa_unpaired_penalty', 0)
    requireInt('bwa_batch_bases', 1)
    requireInt('pb_memory_limit_gb', 1)
    requireInt('pb_primary_cpus', 1)
    requireInt('optical_pixel_distance', 0)
    requireInt('filter_xs_over_as', 0)
    requireInt('filter_dark_min_leading_g', 1)
    requireInt('md_min_mapq', 0)
    requireInt('md_min_phred', 1)
    requireInt('md_max_insert', 1)
    requireInt('md_threads', 1)
    requireInt('executor_cpus', 1)
    requireInt('executor_memory_gb', 1)
    def frac = params.filter_dark_min_g_fraction
    if (!(frac instanceof Number) || frac <= 0 || frac > 1) {
        stopRun("filter_dark_min_g_fraction must be a number in (0, 1], not '${frac}'")
    }
    ['md_nOT', 'md_nOB'].each { k ->
        def v = params[k] == null ? '' : params[k].toString()
        if (v != '' && !(v ==~ /^[0-9]+,[0-9]+,[0-9]+,[0-9]+$/)) {
            stopRun("${k} must be empty or four integers A,B,C,D, not '${v}'")
        }
    }
    requireFile('reads_1')
    requireFile('reads_2')
    if (file(params.reads_1.toString()).name == file(params.reads_2.toString()).name) {
        stopRun("reads_1 and reads_2 must have different file names")
    }
    ['reads_1', 'reads_2'].each { k ->
        if (!(params[k].toString() ==~ /.*\.(fq|fastq)\.gz$/)) {
            stopRun("${k} must be a gzip FASTQ ending in .fq.gz or .fastq.gz, not '${params[k]}'")
        }
    }
    ['members_1', 'members_2'].each { k ->
        if (params[k] && !file(params[k].toString()).isFile()) {
            stopRun("${k} must be empty or name an existing file, not '${params[k]}'")
        }
    }
    requireFile('reference_fasta')
    if (!(params.reference_fasta.toString() ==~ /.*\.fa$/)) {
        stopRun("reference_fasta must end in .fa")
    }
    if (!file("${params.reference_fasta}.fai").isFile()) {
        stopRun("${params.reference_fasta}.fai is missing")
    }
    if (!file(contigsTablePath()).isFile()) {
        stopRun("the contigs table ${contigsTablePath()} is missing")
    }
    def idx = file(params.bwameth_index_dir.toString())
    if (!idx.isDirectory()) {
        stopRun("bwameth_index_dir must be a folder, not '${params.bwameth_index_dir}'")
    }
    def faName = file(params.reference_fasta.toString()).name
    def idxFa = idx.resolve(faName)
    if (!idxFa.isFile()) {
        stopRun("${idx} has no ${faName}")
    }
    if (idxFa.size() != file(params.reference_fasta.toString()).size()) {
        stopRun("${idxFa} and ${params.reference_fasta} differ in size")
    }
    ['', '.amb', '.ann', '.bwt', '.pac', '.sa'].each { s ->
        if (!idx.resolve("${faName}.bwameth.c2t${s}").isFile()) {
            stopRun("${idx} has no ${faName}.bwameth.c2t${s}")
        }
    }
    ['container_parabricks', 'container_trimgalore', 'container_methyldackel', 'container_bwameth',
     'container_picard', 'container_samtools', 'container_tools'].each { requireFile(it) }
}

workflow {
    validateParameters()

    def meta = [id: params.sample.toString(), prefix: "${params.sample}.${params.label}".toString(), library: params.library.toString()]
    def fasta = file(params.reference_fasta.toString())
    def fai = file("${params.reference_fasta}.fai")
    def contigs = file(contigsTablePath())
    def index_dir = file(params.bwameth_index_dir.toString())
    def fasta_name = fasta.name

    log.info "emseq-realign ${workflow.manifest.version}: sample ${meta.id}, label ${params.label}, aligner ${params.aligner}, markdup ${params.markdup}, start_from ${params.start_from}, stop_after ${params.stop_after}"

    ch_input = Channel.of([meta, file(params.reads_1.toString()), file(params.reads_2.toString())])
    ch_versions = Channel.empty()
    ch_pkg = Channel.empty()

    if (params.start_from == 'raw') {
        TRIM_GALORE(ch_input)
        ch_trimmed = TRIM_GALORE.out.reads
        ch_versions = ch_versions.mix(TRIM_GALORE.out.versions)
        ch_pkg = ch_pkg.mix(TRIM_GALORE.out.pkg)
    } else {
        ch_trimmed = ch_input
    }

    if (params.stop_after != 'trim') {
        if (params.aligner == 'parabricks') {
            PARABRICKS_FQ2BAM_METH(ch_trimmed, index_dir, fasta_name)
            ch_aligned = PARABRICKS_FQ2BAM_METH.out.bam
            ch_versions = ch_versions.mix(PARABRICKS_FQ2BAM_METH.out.versions)
            ch_pkg = ch_pkg.mix(PARABRICKS_FQ2BAM_METH.out.pkg)
        } else {
            BWAMETH_ALIGN(ch_trimmed, index_dir, fasta_name)
            ch_aligned = BWAMETH_ALIGN.out.bam
            ch_versions = ch_versions.mix(BWAMETH_ALIGN.out.versions)
            ch_pkg = ch_pkg.mix(BWAMETH_ALIGN.out.pkg)
        }
    }

    if (params.stop_after == 'none') {
        FRAGMENT_FILTER(ch_aligned)
        ch_versions = ch_versions.mix(FRAGMENT_FILTER.out.versions)
        ch_pkg = ch_pkg.mix(FRAGMENT_FILTER.out.pkg)

        if (params.markdup == 'parabricks') {
            ch_final = FRAGMENT_FILTER.out.bam
        } else {
            PICARD_MARKDUPLICATES(FRAGMENT_FILTER.out.bam)
            SAMTOOLS_INDEX(PICARD_MARKDUPLICATES.out.bam)
            ch_final = SAMTOOLS_INDEX.out.bam
            ch_versions = ch_versions.mix(PICARD_MARKDUPLICATES.out.versions, SAMTOOLS_INDEX.out.versions)
            ch_pkg = ch_pkg.mix(PICARD_MARKDUPLICATES.out.pkg)
        }

        if (params.markdup == 'both') {
            DUP_COMPARE(ch_aligned, ch_final, FRAGMENT_FILTER.out.drop)
            ch_versions = ch_versions.mix(DUP_COMPARE.out.versions)
            ch_pkg = ch_pkg.mix(DUP_COMPARE.out.pkg)
        }

        METHYLDACKEL_EXTRACT(ch_final, fasta, fai)
        METHYLDACKEL_MBIAS(ch_final, fasta, fai)
        SAMTOOLS_CRAM(ch_final, FRAGMENT_FILTER.out.removed, fasta, fai)
        CRAM_VERIFY(ch_final, FRAGMENT_FILTER.out.removed, SAMTOOLS_CRAM.out.cram, SAMTOOLS_CRAM.out.removed, fasta, fai)
        BAM_QC(ch_aligned, ch_final)
        SPIKEIN_QC(METHYLDACKEL_EXTRACT.out.bedgraphs, BAM_QC.out.stats)
        QC_SUMMARY(TRIM_GALORE.out.json, BAM_QC.out.stats, FRAGMENT_FILTER.out.counts, CRAM_VERIFY.out.check, SPIKEIN_QC.out.contig_calls, contigs)

        ch_versions = ch_versions.mix(
            METHYLDACKEL_EXTRACT.out.versions,
            METHYLDACKEL_MBIAS.out.versions,
            SAMTOOLS_CRAM.out.versions,
            CRAM_VERIFY.out.versions,
            BAM_QC.out.versions,
            SPIKEIN_QC.out.versions,
            QC_SUMMARY.out.versions
        )
        ch_pkg = ch_pkg.mix(
            METHYLDACKEL_EXTRACT.out.pkg,
            METHYLDACKEL_MBIAS.out.pkg,
            SAMTOOLS_CRAM.out.pkg,
            CRAM_VERIFY.out.pkg,
            BAM_QC.out.pkg,
            SPIKEIN_QC.out.pkg,
            QC_SUMMARY.out.pkg
        )

        PACKAGE_MANIFEST(meta, ch_pkg.collect(), ch_versions.collect(), METHYLDACKEL_EXTRACT.out.fingerprint)
    }
}
