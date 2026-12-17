include { PROCESSING } from './sub_workflows/PROCESSING'

def allowedParameters() {
    return [
        'samplesheet', 'run_id', 'results_root', 'publish_mode', 'label',
        'reference_fasta', 'bwameth_index_dir', 'aligner', 'start_from', 'stop_after',
        'trim_quality', 'trim_length', 'trim_clip_r2', 'trim_three_prime_clip_r1', 'trim_adapter',
        'trim_poly_g', 'trim_cores', 'trim_compression', 'trim_fastqc',
        'bwa_unpaired_penalty', 'bwa_batch_bases',
        'pb_memory_limit_gb', 'pb_primary_cpus', 'pb_low_memory', 'pb_monitor_usage',
        'markdup', 'optical_pixel_distance',
        'filter_enabled', 'filter_xs_over_as', 'filter_dark_min_g_fraction', 'filter_dark_min_leading_g', 'keep_removed',
        'md_min_mapq', 'md_min_phred', 'md_max_insert', 'md_nOT', 'md_nOB', 'md_threads',
        'calls_check_skip',
        'container_parabricks', 'container_trimgalore', 'container_methyldackel', 'container_bwameth',
        'container_picard', 'container_samtools', 'container_tools',
        'slurm_queue', 'slurm_gpu_queue', 'slurm_options', 'slurm_gpu_options',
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

def requireText(String key) {
    if (!(params[key] instanceof CharSequence) || !params[key].toString().trim()) {
        stopRun("${key} must name a container image, not '${params[key]}'")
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
    def unknown = params.keySet().findAll { k -> !(k in allowedParameters()) }
    if (unknown) {
        stopRun("unknown parameters: ${unknown.sort().join(', ')}")
    }
    if (!((params.run_id ?: '').toString() ==~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/)) {
        stopRun("run_id must start with a letter or digit and use only letters, digits, '_', '.' or '-', not '${params.run_id}'")
    }
    if (!((params.label ?: '').toString() ==~ /^[A-Za-z0-9]+$/)) {
        stopRun("label must be letters and digits, not '${params.label}'")
    }
    requireChoice('publish_mode', ['copy', 'link', 'symlink'])
    requireFile('samplesheet')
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
    ['trim_fastqc', 'pb_low_memory', 'pb_monitor_usage', 'filter_enabled', 'keep_removed'].each { k -> requireBool(k) }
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
    def images = ['container_trimgalore', 'container_methyldackel', 'container_picard', 'container_samtools', 'container_tools']
    images << (params.aligner == 'parabricks' ? 'container_parabricks' : 'container_bwameth')
    images.each { k -> requireText(k) }
    def frac = params.filter_dark_min_g_fraction
    if (!(frac instanceof Number) || frac <= 0 || frac > 1) {
        stopRun("filter_dark_min_g_fraction must be a number in (0, 1], not '${frac}'")
    }
    def skip = params.calls_check_skip == null ? '' : params.calls_check_skip.toString()
    if (!(skip ==~ /^([A-Za-z0-9_.|-]+(,[A-Za-z0-9_.|-]+)*)?$/)) {
        stopRun("calls_check_skip must be empty or contig names separated by commas, not '${skip}'")
    }
    ['md_nOT', 'md_nOB'].each { k ->
        def v = params[k] == null ? '' : params[k].toString()
        if (v != '' && !(v ==~ /^[0-9]+,[0-9]+,[0-9]+,[0-9]+$/)) {
            stopRun("${k} must be empty or four integers A,B,C,D, not '${v}'")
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
}


def readSamplesheet(String path) {
    def text = file(path).text.replace('\uFEFF', '').replace('\r\n', '\n').replace('\r', '\n')
    def lines = text.split('\n').findAll { line -> line.trim() }
    if (lines.size() < 2) {
        stopRun("the samplesheet ${path} has no sample rows")
    }
    def header = lines[0].split(',', -1).collect { h -> h.trim() }
    def required = ['sample', 'fastq_1', 'fastq_2']
    def optional = ['library', 'lane']
    def missing = required.findAll { h -> !(h in header) }
    def extra = header.findAll { h -> !(h in required + optional) }
    if (missing || extra || header.toSet().size() != header.size()) {
        stopRun("the samplesheet header must be sample,fastq_1,fastq_2 with optional library and lane columns, not '${lines[0]}'")
    }
    def base = file(path).parent
    def rows = []
    lines.drop(1).eachWithIndex { line, i ->
        def cells = line.split(',', -1).collect { c -> c.trim() }
        if (cells.size() != header.size()) {
            stopRun("samplesheet row ${i + 2} has ${cells.size()} fields, the header has ${header.size()}")
        }
        def row = [header, cells].transpose().collectEntries { kv -> [(kv[0]): kv[1]] }
        def sample = row.sample
        if (!(sample ==~ /^[A-Za-z][A-Za-z0-9_-]*$/) || sample in ['pipeline_info']) {
            stopRun("samplesheet row ${i + 2}: sample must start with a letter and use only letters, digits, '_' or '-', not '${sample}'")
        }
        def reads = ['fastq_1', 'fastq_2'].collect { k ->
            def v = row[k]
            if (!(v ==~ /.*\.(fq|fastq)\.gz$/)) {
                stopRun("samplesheet row ${i + 2}: ${k} must be a gzip FASTQ ending in .fq.gz or .fastq.gz, not '${v}'")
            }
            def f = v.startsWith('/') || v ==~ /^[a-z]+:\/\/.*/ ? file(v) : base.resolve(v)
            if (!f.exists()) {
                stopRun("samplesheet row ${i + 2}: ${k} names a missing file, '${v}'")
            }
            f
        }
        if (reads[0].name == reads[1].name) {
            stopRun("samplesheet row ${i + 2}: fastq_1 and fastq_2 must have different file names")
        }
        def library = row.library ?: sample
        if (!(library ==~ /^[A-Za-z0-9_.-]+$/)) {
            stopRun("samplesheet row ${i + 2}: library must use only letters, digits, '_', '.' or '-', not '${library}'")
        }
        rows << [sample: sample, library: library, lane: row.lane ?: '', r1: reads[0], r2: reads[1], line: i + 2]
    }
    def bySample = rows.groupBy { r -> r.sample }
    bySample.each { sample, rs ->
        if (rs.collect { r -> r.library }.unique().size() > 1) {
            stopRun("sample ${sample} has more than one library in the samplesheet")
        }
        if (rs.collect { r -> r.lane }.unique().size() != rs.size()) {
            stopRun("sample ${sample} has more than one row with the same lane; give each row of a sample its own lane")
        }
    }
    return bySample.collect { sample, rs ->
        def sorted = rs.sort { a, b -> a.lane <=> b.lane ?: a.line <=> b.line }
        def meta = [id: sample, prefix: "${sample}.${params.label}".toString(), library: sorted[0].library]
        [meta, sorted.collect { r -> r.r1 }, sorted.collect { r -> r.r2 }]
    }
}

def checkResultsFolder(List samples) {
    if (workflow.resume) {
        return
    }
    def runDir = file("${params.results_root}/${params.run_id}")
    def taken = samples.collect { s -> s[0].id }.findAll { id -> runDir.resolve(id).exists() }
    if (taken) {
        stopRun("${runDir} already holds ${taken.join(', ')}; a new launch never publishes into an existing sample folder (resume with -resume, or give a new run_id)")
    }
}

workflow {
    validateParameters()
    def samples = readSamplesheet(params.samplesheet.toString())
    checkResultsFolder(samples)

    def fasta = file(params.reference_fasta.toString())
    def fai = file("${params.reference_fasta}.fai")
    def contigs = file(contigsTablePath())
    def index_dir = file(params.bwameth_index_dir.toString())

    log.info "${workflow.manifest.name} ${workflow.manifest.version}: run ${params.run_id}, ${samples.size()} samples, aligner ${params.aligner}, markdup ${params.markdup}, start_from ${params.start_from}, stop_after ${params.stop_after}"

    PROCESSING(channel.fromList(samples), fasta, fai, contigs, index_dir)
}
