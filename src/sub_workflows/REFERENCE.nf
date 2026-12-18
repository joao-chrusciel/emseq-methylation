include { REFERENCE_BUILD } from '../modules/reference_build'
include { REFERENCE_INDEX } from '../modules/reference_index'
include { BWAMETH_INDEX } from '../modules/bwameth_index'
include { REFERENCE_CHECKSUMS } from '../modules/reference_checksums'

workflow REFERENCE {
    take:
    genome
    genome_contigs
    spikeins_table
    spikein_fastas

    main:
    REFERENCE_BUILD(genome, genome_contigs, spikeins_table, spikein_fastas)
    REFERENCE_INDEX(REFERENCE_BUILD.out.fasta, REFERENCE_BUILD.out.contigs)
    BWAMETH_INDEX(REFERENCE_BUILD.out.fasta)

    ch_files = REFERENCE_BUILD.out.fasta
        .mix(REFERENCE_BUILD.out.contigs, REFERENCE_BUILD.out.report)
        .mix(REFERENCE_INDEX.out.fai, REFERENCE_INDEX.out.dict, REFERENCE_INDEX.out.report)
        .collect()
    ch_versions = REFERENCE_BUILD.out.versions
        .mix(REFERENCE_INDEX.out.versions, BWAMETH_INDEX.out.versions)
        .collect()

    REFERENCE_CHECKSUMS(ch_files, BWAMETH_INDEX.out.index_dir, ch_versions)
}
