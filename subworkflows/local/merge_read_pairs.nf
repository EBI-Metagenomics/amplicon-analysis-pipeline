include { FASTP                } from '../../modules/nf-core/fastp/main'
include { SEQTK_SEQ            } from '../../modules/nf-core/seqtk/seq/main'

/*
    Merged read pairs plus single-end reads, as FASTQ and FASTA.

    paired-end checked_reads ──► FASTP ────────┐
    single-end QC'd reads ─────────────────────┴──► merged_reads ──► SEQTK_SEQ ──► merged_fasta

    fastp merges after trimming, so this FASTP run gets the raw pairs and the same QC
    arguments as READS_QC's. It can't replace that run: with merging on, fastp only
    writes the pairs it couldn't merge to its paired output. Pairs that don't merge
    are dropped here.
*/
workflow MERGE_READ_PAIRS {

    take:
    checked_reads  // [meta, fastq(s)]: raw reads that passed READS_QC's checks
    qc_reads       // [meta, fastq(s)]: READS_QC output
    qc_fastp_json  // [meta, json]: READS_QC fastp report

    main:
    ch_versions = channel.empty()

    FASTP(
        checked_reads
            .filter { meta, _fastq -> !meta.single_end }
            .map { meta, fastq -> [meta, fastq, []] },
        false,                     // keep the reads that pass
        params.save_trimmed_fail,
        true,                      // merge pairs
    )
    ch_versions = ch_versions.mix(FASTP.out.versions.first())

    merged_reads = qc_reads
        .filter { meta, _fastq -> meta.single_end }
        .mix(FASTP.out.reads_merged)

    SEQTK_SEQ(merged_reads)
    ch_versions = ch_versions.mix(SEQTK_SEQ.out.versions.first())

    emit:
    merged_reads = merged_reads           // [meta, fastq]
    merged_fasta = SEQTK_SEQ.out.fastx    // [meta, fasta]
    // The report of the fastp run behind each run's merged reads
    fastp_json   = qc_fastp_json
        .filter { meta, _json -> meta.single_end }
        .mix(FASTP.out.json)        // [meta, json]
    versions     = ch_versions
}
