include { SEQFU_CHECK            } from '../../modules/ebi-metagenomics/seqfu/check/main'
include { FASTQSUFFIXHEADERCHECK } from '../../modules/ebi-metagenomics/fastqsuffixheadercheck/main'
include { PIMENTO_GENERATEBCV    } from '../../modules/ebi-metagenomics/pimento/generatebcv/main'
include { LIBRARYSTRATEGYCHECK   } from '../../modules/ebi-metagenomics/librarystrategycheck/main'
include { FASTP as FASTP_TRIM   } from '../../modules/nf-core/fastp/main'
include { FASTP as FASTP_MERGE  } from '../../modules/nf-core/fastp/main'
include { FASTP as FASTP_LENGTH } from '../../modules/nf-core/fastp/main'
include { SEQTK_SEQ             } from '../../modules/nf-core/seqtk/seq/main'

/*
    Sanity checks, then fastp QC of the reads that pass them, as pairs and as merged pairs.

    reads ──► SEQFU_CHECK ──► FASTQSUFFIXHEADERCHECK (paired-end only)
          ──► PIMENTO_GENERATEBCV ──► LIBRARYSTRATEGYCHECK (amplicon runs only)
          ──► FASTP_TRIM ──┬──► FASTP_LENGTH ──► reads (pairs stay pairs)
                           ├──► FASTP_MERGE (paired-end only) ──┐
                           │    single-end reads ───────────────┴──► merged_reads ──► SEQTK_SEQ ──► merged_fasta
                           └──► no_reads (nothing left after trimming)

    FASTP_TRIM only trims. FASTP_MERGE and FASTP_LENGTH apply fastp's quality and length
    filters, so for merged reads they run on the merged read, not on each mate: a pair with
    one short or low-quality mate can still merge into a read worth keeping (see
    conf/modules.config).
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

    FASTP_TRIM(
        checked_reads.map { meta, fastq -> [meta, fastq, []] },
        false,                     // keep the reads that pass
        params.save_trimmed_fail,
        false,                     // don't merge pairs
    )
    ch_versions = ch_versions.mix(FASTP_TRIM.out.versions.first())

    // fastp writes zero-byte .gz files when trimming leaves no reads, and can't read them back
    trimmed = FASTP_TRIM.out.reads.branch { _meta, fastq ->
        empty: [fastq].flatten().any { it.size() == 0 }
        reads: true
    }

    FASTP_LENGTH(
        trimmed.reads.map { meta, fastq -> [meta, fastq, []] },
        false,
        params.save_trimmed_fail,
        false,
    )
    ch_versions = ch_versions.mix(FASTP_LENGTH.out.versions.first())

    // Only merged pairs are kept; pairs that don't merge are dropped here
    FASTP_MERGE(
        trimmed.reads
            .filter { meta, _fastq -> !meta.single_end }
            .map { meta, fastq -> [meta, fastq, []] },
        false,
        params.save_trimmed_fail,
        true,                      // merge pairs
    )
    ch_versions = ch_versions.mix(FASTP_MERGE.out.versions.first())

    merged_reads = FASTP_LENGTH.out.reads
        .filter { meta, _fastq -> meta.single_end }
        .mix(FASTP_MERGE.out.reads_merged)

    SEQTK_SEQ(merged_reads)
    ch_versions = ch_versions.mix(SEQTK_SEQ.out.versions.first())

    emit:
    seqfu_check         = SEQFU_CHECK.out.tsv                       // [meta, tsv]
    suffix_header_check = FASTQSUFFIXHEADERCHECK.out.json           // [meta, json]
    amplicon_check      = LIBRARYSTRATEGYCHECK.out.library_check_out // [meta, strategy]
    reads               = FASTP_LENGTH.out.reads                    // [meta, fastq(s)]: QC'd reads, pairs kept as pairs
    merged_reads        = merged_reads                              // [meta, fastq]: merged pairs, or single-end QC'd reads
    merged_fasta        = SEQTK_SEQ.out.fastx                       // [meta, fasta]
    no_reads            = trimmed.empty                             // [meta, fastq(s)]: runs with no reads left after trimming
    fastp_json          = FASTP_TRIM.out.json                       // [meta, json]: one report per fastp step
        .mix(FASTP_MERGE.out.json, FASTP_LENGTH.out.json)
    versions            = ch_versions
}
