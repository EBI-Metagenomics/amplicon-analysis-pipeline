
include { MAPSEQ                    } from '../../modules/ebi-metagenomics/mapseq/main'
include { MAPSEQ2ASVTABLE           } from '../../modules/local/mapseq2asvtable/main.nf'
include { MAKE_ASV_TAX_COUNT_TABLES } from '../../modules/local/make_asv_tax_count_tables/main.nf'
include { KRONA_KTIMPORTTEXT        } from '../../modules/ebi-metagenomics/krona/ktimporttext/main'

/*
    ASV taxonomy with MAPseq against SILVA-SSU and PR2, then per-region (and, for
    multi-region runs, concatenated-region) taxonomy counts and Krona plots.

    dada2_output  one item per run, all regions
      │
      ▼
    MAPSEQ  ASV seqs vs SILVA-SSU, PR2
      │
      ▼
    MAPSEQ2ASVTABLE  one table per run + database, all regions
      │
      ├──► per_region_input ───────────────────────┐
      │      one per run + region + database       │
      │      + dada2_output, split by region       │
      │      + extracted_var_path for that region  │
      │                                            │
      └──► concat_input ───────────────────────────┤
             one per run + database                │
             multi-region runs only                │
             + dada2_output                        │
             + concat_var_regions                  │
                                                   ▼
                                       MAKE_ASV_TAX_COUNT_TABLES
                                                   │
                                                   ▼
                                           KRONA_KTIMPORTTEXT

    A run with two regions and both databases gives 2 x 2 per-region + 2 concatenated
    = 6 MAKE_ASV_TAX_COUNT_TABLES jobs; a single-region run gets 2.

    Each database channel holds one [db_meta, db] item, or nothing if it is disabled.
*/
workflow MAPSEQ_ASV_KRONA {

    take:
        dada2_output        // [meta, maps, asv_seqs, filt_reads]; meta.var_region lists the run's regions
        concat_var_regions  // [meta, concat_str, concat_vars] for multi-region runs
        extracted_var_path  // [meta, var_region, extracted_var]
        silva_ssu
        pr2

    main:

        ch_versions = channel.empty()

        mapseq_in = dada2_output
            .combine(silva_ssu.mix(pr2))
            .multiMap { meta, _maps, asv_seqs, _filt_reads, db_meta, db ->
                asvs: [meta + [asv_label: db_meta.asv_label, tax_ranks: db_meta.tax_ranks], asv_seqs]
                db:   [db.fasta, db.tax, db.mscluster]
            }

        MAPSEQ(mapseq_in.asvs, mapseq_in.db)
        ch_versions = ch_versions.mix(MAPSEQ.out.versions.first())

        MAPSEQ2ASVTABLE(MAPSEQ.out.mseq.map { meta, mseq -> [meta, mseq, meta.tax_ranks] })
        ch_versions = ch_versions.mix(MAPSEQ2ASVTABLE.out.versions.first())

        // One taxonomy table per run+database, covering all of the run's regions
        asv_tax_tables = MAPSEQ2ASVTABLE.out.asvtaxtable
            .map { meta, table -> [meta.subMap('id', 'single_end', 'var_regions_size'), meta.var_region, meta.asv_label, table] }

        // Per region: [meta, var_region, maps, filt_reads, extracted_var, asv_label, table]
        per_region_input = dada2_output
            .map { meta, maps, _asv_seqs, filt_reads ->
                [meta.subMap('id', 'single_end', 'var_regions_size'), meta.var_region, maps, filt_reads] }
            .transpose(by: 1)
            .join(
                extracted_var_path.map { meta, var_region, extracted_var ->
                    [meta.subMap('id', 'single_end', 'var_regions_size'), var_region, extracted_var] },
                by: [0, 1]
            )
            .combine(asv_tax_tables.transpose(by: 1), by: [0, 1])
            .map { meta, var_region, maps, filt_reads, extracted_var, asv_label, table ->
                [meta + [var_region: var_region, asv_label: asv_label], maps, table, filt_reads, extracted_var, asv_label] }

        // All regions of a multi-region run together
        concat_input = dada2_output
            .map { meta, maps, _asv_seqs, filt_reads -> [meta.subMap('id', 'single_end', 'var_regions_size'), maps, filt_reads] }
            .combine(asv_tax_tables.map { meta, _var_region, asv_label, table -> [meta, asv_label, table] }, by: 0)
            .map { meta, maps, filt_reads, asv_label, table -> [meta.subMap('id', 'single_end'), meta, maps, filt_reads, asv_label, table] }
            .combine(
                concat_var_regions.map { meta, concat_str, concat_vars -> [meta.subMap('id', 'single_end'), concat_str, concat_vars] },
                by: 0
            )
            .map { _run, meta, maps, filt_reads, asv_label, table, concat_str, concat_vars ->
                [meta + [var_region: concat_str, asv_label: asv_label], maps, table, filt_reads, concat_vars, asv_label] }

        MAKE_ASV_TAX_COUNT_TABLES(per_region_input.mix(concat_input))
        ch_versions = ch_versions.mix(MAKE_ASV_TAX_COUNT_TABLES.out.versions.first())

        KRONA_KTIMPORTTEXT(MAKE_ASV_TAX_COUNT_TABLES.out.asv_krona_counts)
        ch_versions = ch_versions.mix(KRONA_KTIMPORTTEXT.out.versions.first())

    emit:
        versions = ch_versions
}
