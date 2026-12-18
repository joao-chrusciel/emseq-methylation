include { CAT_FASTQ } from '../modules/cat_fastq'
include { TRIM_GALORE } from '../modules/trim_galore'
include { PARABRICKS_FQ2BAM_METH } from '../modules/parabricks_fq2bam_meth'
include { BWAMETH_ALIGN } from '../modules/bwameth_align'
include { FRAGMENT_FILTER } from '../modules/fragment_filter'
include { PICARD_MARKDUPLICATES } from '../modules/picard_markduplicates'
include { SAMTOOLS_INDEX } from '../modules/samtools_index'
include { METHYLDACKEL_EXTRACT } from '../modules/methyldackel_extract'
include { METHYLDACKEL_MBIAS } from '../modules/methyldackel_mbias'
include { SAMTOOLS_CRAM } from '../modules/samtools_cram'
include { CRAM_VERIFY } from '../modules/cram_verify'
include { BAM_QC } from '../modules/bam_qc'
include { SPIKEIN_QC } from '../modules/spikein_qc'
include { DUP_COMPARE } from '../modules/dup_compare'
include { QC_SUMMARY } from '../modules/qc_summary'
include { PACKAGE_MANIFEST } from '../modules/package_manifest'
include { COHORT_QC } from '../modules/cohort_qc'

workflow PROCESSING {
    take:
    ch_samples
    fasta
    fai
    contigs
    index_dir

    main:
    def fasta_name = fasta.name

    ch_split = ch_samples.branch { _meta, r1, _r2 ->
        merge: r1.size() > 1
        single: true
    }
    CAT_FASTQ(ch_split.merge)
    ch_input = ch_split.single
        .map { meta, r1, r2 -> [meta, r1[0], r2[0]] }
        .mix(CAT_FASTQ.out.reads)

    ch_versions = channel.empty()
    ch_pkg = channel.empty()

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
            DUP_COMPARE(ch_aligned.join(ch_final).join(FRAGMENT_FILTER.out.drop))
            ch_versions = ch_versions.mix(DUP_COMPARE.out.versions)
            ch_pkg = ch_pkg.mix(DUP_COMPARE.out.pkg)
        }

        METHYLDACKEL_EXTRACT(ch_final, fasta, fai)
        METHYLDACKEL_MBIAS(ch_final, fasta, fai)
        SAMTOOLS_CRAM(ch_final.join(FRAGMENT_FILTER.out.removed), fasta, fai)
        CRAM_VERIFY(
            ch_final
                .join(FRAGMENT_FILTER.out.removed)
                .join(SAMTOOLS_CRAM.out.cram)
                .join(SAMTOOLS_CRAM.out.removed),
            fasta,
            fai
        )
        BAM_QC(ch_aligned.join(ch_final))
        SPIKEIN_QC(METHYLDACKEL_EXTRACT.out.bedgraphs.join(BAM_QC.out.stats))
        QC_SUMMARY(
            TRIM_GALORE.out.json
                .join(BAM_QC.out.stats)
                .join(FRAGMENT_FILTER.out.counts)
                .join(CRAM_VERIFY.out.check)
                .join(SPIKEIN_QC.out.contig_calls),
            contigs
        )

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

        ch_pkg_by_sample = ch_pkg
            .groupTuple()
            .map { meta, files -> [meta, files.flatten()] }
        ch_versions_by_sample = ch_versions
            .groupTuple()
            .map { meta, files -> [meta, files.flatten()] }

        PACKAGE_MANIFEST(
            ch_pkg_by_sample
                .join(ch_versions_by_sample)
                .join(METHYLDACKEL_EXTRACT.out.fingerprint)
        )

        COHORT_QC(QC_SUMMARY.out.summary.map { _meta, tsv -> tsv }.collect())
    }
}
