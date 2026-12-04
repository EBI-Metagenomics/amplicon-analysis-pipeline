include { SEQFU_CHECK            } from '../../modules/ebi-metagenomics/seqfu/check/main'
include { FASTQSUFFIXHEADERCHECK } from '../../modules/ebi-metagenomics/fastqsuffixheadercheck/main'
include { PIMENTO_GENERATEBCV    } from '../../modules/ebi-metagenomics/pimento/generatebcv/main'
include { LIBRARYSTRATEGYCHECK   } from '../../modules/ebi-metagenomics/librarystrategycheck/main'
include { FASTP                  } from '../../modules/nf-core/fastp/main'

/*
    Sanity checks, then quality control of the reads that pass them. Pairs stay pairs.

    reads ──► SEQFU_CHECK ──► FASTQSUFFIXHEADERCHECK (paired-end only)
          ──► PIMENTO_GENERATEBCV ──► LIBRARYSTRATEGYCHECK (amplicon runs only)
          ──► checked_reads (raw) ──► FASTP ──► reads
*/
workflow READS_QC {

    take:
    reads  // [meta, fastq(s)]

    main:
    ch_versions = channel.empty()

    SEQFU_CHECK(reads)
    ch_versions = ch_versions.mix(SEQFU_CHECK.out.versions.first())

    passed_seqfu = SEQFU_CHECK.out.tsv
        .splitCsv(sep: "\t", elem: 1)
        .filter { _meta, seqfu_res -> seqfu_res[0] == "OK" }
        .map { meta, _seqfu_res -> meta }
        .join(reads)
        .branch { meta, _reads ->
            pe: !meta.single_end
            se: true
        }

    FASTQSUFFIXHEADERCHECK(passed_seqfu.pe)
    ch_versions = ch_versions.mix(FASTQSUFFIXHEADERCHECK.out.versions.first())

    passed_suffix_header = FASTQSUFFIXHEADERCHECK.out.json
        .filter { _meta, sufhd_res -> sufhd_res.countLines() == 0 }
        .map { meta, _sufhd_res -> meta }
        .join(reads)
        .mix(passed_seqfu.se)

    // The library strategy is inferred from the first read of each pair
    PIMENTO_GENERATEBCV(
        passed_suffix_header.map { meta, fastq ->
            [meta, "auto", "auto", meta.single_end ? fastq : fastq[0]]
        }
    )
    ch_versions = ch_versions.mix(PIMENTO_GENERATEBCV.out.versions.first())

    LIBRARYSTRATEGYCHECK(PIMENTO_GENERATEBCV.out.tsv)
    ch_versions = ch_versions.mix(LIBRARYSTRATEGYCHECK.out.versions.first())

    checked_reads = LIBRARYSTRATEGYCHECK.out.library_check_out
        .filter { _meta, strategy -> strategy == "AMPLICON" }
        .map { meta, _strategy -> meta }
        .join(reads)

    FASTP(
        checked_reads.map { meta, fastq -> [meta, fastq, []] },
        false,                     // keep the reads that pass
        params.save_trimmed_fail,
        false,                     // don't merge pairs
    )
    ch_versions = ch_versions.mix(FASTP.out.versions.first())

    emit:
    seqfu_check         = SEQFU_CHECK.out.tsv                       // [meta, tsv]
    suffix_header_check = FASTQSUFFIXHEADERCHECK.out.json           // [meta, json]
    amplicon_check      = LIBRARYSTRATEGYCHECK.out.library_check_out // [meta, strategy]
    checked_reads       = checked_reads                             // [meta, fastq(s)]: raw reads that passed every check
    reads               = FASTP.out.reads                        // [meta, fastq(s)]: QC'd reads
    fastp_json          = FASTP.out.json                         // [meta, json]
    versions            = ch_versions
}
