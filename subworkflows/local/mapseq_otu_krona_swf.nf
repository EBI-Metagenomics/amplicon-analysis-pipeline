include { MAPSEQ                } from '../../modules/ebi-metagenomics/mapseq/main'
include { MAPSEQ2BIOM           } from '../../modules/ebi-metagenomics/mapseq2biom/main'
include { KRONA_KTIMPORTTEXT    } from '../../modules/ebi-metagenomics/krona/ktimporttext/main'
include { FILTER_MAPSEQ_BY_MASK } from '../../modules/local/filter_mapseq_by_mask/main'
include { ITS_SANITY_CHECKER    } from '../../modules/local/its_sanity_checker/main'
include { MERGE_MAPSEQ          } from '../../modules/local/merge_mapseq/main'
include { PUBLISH_OTU_RESULTS   } from '../../modules/local/publish_otu_results/main'
include { PUBLISH_MASKED_ITS    } from '../../modules/local/publish_masked_its/main'

/*
    OTU taxonomy of rRNA reads with MAPseq. Which reads go to which database is fixed:

      SSU reads  -> SILVA-SSU, PR2, ITSoneDB, UNITE   (16S/18S are followed by ITS)
      LSU reads  -> SILVA-LSU,      ITSoneDB, UNITE   (23S/28S are preceded by ITS)
      5.8S reads ->                 ITSoneDB, UNITE   (5.8S sits between ITS1 and ITS2)

    ITS results are filtered by the rRNA mask, sanity-checked per run+target, and the
    passing targets are merged per database before publishing:

    SSU reads ───┬──► MAPSEQ  SILVA-SSU, PR2 ───────────────────────────┐
    LSU reads ───┼──► MAPSEQ  SILVA-LSU ────────────────────────────────┤
    5.8S reads ──┤                                                      │
                 └──► MAPSEQ  ITSoneDB, UNITE (one job per target)      │
                        │                                               │
                        ▼                                               │
    masked reads ──┬─► FILTER_MAPSEQ_BY_MASK                            │
                   │     drop annotations outside the mask,             │
                   │     then drop header-only results                  │
                   │    │                                               │
                   │    ▼                                               │
                   ├─► ITS_SANITY_CHECKER                               │
                   │     per run + target: UNITE + ITSoneDB + mask      │
                   │    │                                               │
                   │    ├─► MERGE_MAPSEQ ───────────────────────────────┤
                   │    │     filtered results of passing targets,      │
                   │    │     per run + database                        │
                   │    ▼                                               │
                   └──► PUBLISH_MASKED_ITS                              │
                          runs where any target passed                  │
                                                                        ▼
                                                                   MAPSEQ2BIOM
                                                                        │
                                                                        ▼
                                                                KRONA_KTIMPORTTEXT
                                                                        │
                                                                        ▼
                                                               PUBLISH_OTU_RESULTS
                                                                 non-empty only

    Each database channel holds one [db_meta, db] item, or nothing if it is disabled.
*/
workflow MAPSEQ_OTU_KRONA {

    take:
    ssu_fasta          // [meta, fasta]
    lsu_fasta          // [meta, fasta]
    five_eightS_fasta  // [meta, fasta]
    masked_reads       // [meta, fasta]: reads with SSU/LSU/5.8S masked out; may be empty
    silva_ssu
    silva_lsu
    pr2
    itsonedb
    unite

    main:
    ch_versions = channel.empty()

    def its_db_ids = ['itsonedb', 'unite']
    its_dbs = itsonedb.mix(unite)

    ssu         = ssu_fasta.map { meta, fasta -> [meta + [target: 'SSU'], fasta] }
    lsu         = lsu_fasta.map { meta, fasta -> [meta + [target: 'LSU'], fasta] }
    five_eightS = five_eightS_fasta.map { meta, fasta -> [meta + [target: 'ITS'], fasta] }

    mapseq_input = ssu.combine(silva_ssu.mix(pr2))
        .mix(lsu.combine(silva_lsu))
        .mix(ssu.mix(lsu, five_eightS).combine(its_dbs))
        .multiMap { meta, fasta, db_meta, db ->
            reads: [meta + [db_id: db_meta.id, db_label: db_meta.db_label], fasta]
            db:    [db.fasta, db.tax, db.mscluster]
        }

    MAPSEQ(mapseq_input.reads, mapseq_input.db)
    ch_versions = ch_versions.mix(MAPSEQ.out.versions.first())

    mseq = MAPSEQ.out.mseq
        .branch { meta, _mseq ->
            its: meta.db_id in its_db_ids
            ssu_lsu: true
        }

    /* ITS: mask filter, sanity check, merge */

    masked_reads_by_run = masked_reads.map { meta, masked -> [meta.id, masked] }

    // An empty mask gives an empty filtered file, so unmasked annotations can't slip through
    FILTER_MAPSEQ_BY_MASK(
        mseq.its
            .map { meta, its_mseq -> [meta.id, meta, its_mseq] }
            .combine(masked_reads_by_run, by: 0)
            .map { _id, meta, its_mseq, masked -> [meta, its_mseq, masked] }
    )

    // Drop files with no hits (just the header line)
    // ponytail: countLines() streams each file in the driver; emit a hit count from the task if that gets slow
    filtered_its = FILTER_MAPSEQ_BY_MASK.out.mseq
        .filter { _meta, its_mseq -> its_mseq.countLines() > 1 }
        .branch { meta, _mseq ->
            unite: meta.db_id == 'unite'
            itsonedb: meta.db_id == 'itsonedb'
        }

    // One check per run+target, with [] for a database that has no hits.
    // A run+target where neither database has hits is never checked, so it records no failure.
    its_check_input = filtered_its.itsonedb.map { meta, its_mseq -> [meta.subMap('id', 'target'), its_mseq] }
        .join(filtered_its.unite.map { meta, its_mseq -> [meta.subMap('id', 'target'), its_mseq] }, remainder: true)
        .map { run_target, itsonedb_mseq, unite_mseq -> [run_target.id, run_target, itsonedb_mseq ?: [], unite_mseq ?: []] }
        .combine(masked_reads_by_run, by: 0)
        .map { _id, run_target, itsonedb_mseq, unite_mseq, its_reads -> [run_target, itsonedb_mseq, unite_mseq, its_reads] }

    ITS_SANITY_CHECKER(its_check_input)

    its_sanity = ITS_SANITY_CHECKER.out.its_sanity_check_out
        .splitJson()
        .map { meta, tests ->
            def passed = tests.tax_assignment_count_test && tests.mapping_proportion_test && tests.rank_proportion_test
            [meta.id, meta.target, passed]
        }

    // Merge the passing targets per run+database
    MERGE_MAPSEQ(
        filtered_its.unite.mix(filtered_its.itsonedb)
            .map { meta, its_mseq -> [meta.id, meta.target, meta, its_mseq] }
            .combine(its_sanity, by: [0, 1])
            .filter { _id, _target, _meta, _mseq, passed -> passed }
            .map { _id, target, meta, its_mseq, _passed -> [meta.subMap('id', 'db_id', 'db_label'), target, its_mseq] }
            .groupTuple()
            .map { meta, targets, its_mseqs -> [meta + [targets: targets], its_mseqs] }
    )

    its_passed_runs = its_sanity
        .filter { _id, _target, passed -> passed }
        .map { id, _target, _passed -> [id] }
        .unique()

    PUBLISH_MASKED_ITS(
        masked_reads
            .filter { _meta, masked -> masked.size() > 0 }
            .map { meta, masked -> [meta.id, meta, masked] }
            .combine(its_passed_runs, by: 0)
            .map { _id, meta, masked -> [meta, masked] }
    )

    /* Taxonomy tables and Krona plots for SSU/LSU and merged ITS results */

    to_publish = mseq.ssu_lsu.mix(MERGE_MAPSEQ.out.mseq)

    db_otu_by_id = silva_ssu.mix(silva_lsu, pr2, its_dbs)
        .map { db_meta, db -> [db_meta.id, db.otu, db_meta.db_label] }

    mapseq2biom_input = to_publish
        .map { meta, otu_mseq -> [meta.db_id, meta, otu_mseq] }
        .combine(db_otu_by_id, by: 0)
        .multiMap { _db_id, meta, otu_mseq, otu, db_label ->
            mseq: [meta, otu_mseq]
            db:   [otu, db_label]
        }

    MAPSEQ2BIOM(mapseq2biom_input.mseq, mapseq2biom_input.db)
    ch_versions = ch_versions.mix(MAPSEQ2BIOM.out.versions.first())

    KRONA_KTIMPORTTEXT(MAPSEQ2BIOM.out.krona_input)
    ch_versions = ch_versions.mix(KRONA_KTIMPORTTEXT.out.versions.first())

    otu_results = to_publish
        .join(MAPSEQ2BIOM.out.krona_input)
        .join(MAPSEQ2BIOM.out.biom_out)
        .join(KRONA_KTIMPORTTEXT.out.html)
        .filter { _meta, _mseq, krona_input, _biom, _html -> krona_input.size() > 0 }

    PUBLISH_OTU_RESULTS(otu_results)
    ch_versions = ch_versions.mix(PUBLISH_OTU_RESULTS.out.versions.first())

    ssu_lsu_runs = otu_results
        .filter { meta, _mseq, _krona_input, _biom, _html -> !(meta.db_id in its_db_ids) }
        .map { meta, _mseq, _krona_input, _biom, _html -> meta.subMap('id') }
        .unique()

    emit:
    ssu_lsu_runs   = ssu_lsu_runs   // [id: id] for runs with SSU/LSU taxonomy
    its_sanity     = its_sanity     // [id, target, passed]
    its_sanity_mqc = ITS_SANITY_CHECKER.out.its_sanity_check_out_mqc
    versions       = ch_versions
}
