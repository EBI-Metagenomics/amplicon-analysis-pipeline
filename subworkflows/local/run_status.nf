/*
    Writes each run to qc_passed_runs.csv and/or qc_failed_runs.csv, with a status.

    Every source is turned into [run id, flag]; classifyRun() turns a run's flags into its statuses.
    Runs with no flags at all appear in neither file.
*/

/*
    Returns [passed: status or null, failed: [statuses]]:

    | passed            | when                                                        |
    |-------------------|-------------------------------------------------------------|
    | all_results       | DADA2 results, and SSU/LSU or ITS taxonomy                  |
    | asvs_only         | DADA2 results only                                          |
    | dada2_stats_fail  | SSU/LSU or ITS taxonomy, and DADA2 stats failed             |
    | no_asvs           | SSU/LSU or ITS taxonomy, and no DADA2 flag                  |

    | failed                    | when                                                    |
    |---------------------------|---------------------------------------------------------|
    | seqfu_fail, sfxhd_fail,   | the check failed (one row per failed check)             |
    | libstrat_fail, no_reads   |                                                         |
    | no_otus_dada2_stats_fail  | DADA2 stats failed and nothing else                     |
    | its_sanity_check_fail     | an ITS target failed and the run has no passed status   |
*/
def classifyRun(List flags) {
    def taxonomy = flags.findAll { flag -> flag in ['has_dada2_results', 'dada2_stats_fail', 'has_ssu_lsu_taxonomies', 'has_its_taxonomies'] }
    def only_dada2_stats_fail = taxonomy == ['dada2_stats_fail']
    def has_passed = taxonomy && !only_dada2_stats_fail

    def dada2 = 'has_dada2_results' in flags
    def otus = 'has_ssu_lsu_taxonomies' in flags || 'has_its_taxonomies' in flags

    def passed = null
    if (has_passed) {
        if (dada2 && otus) {
            passed = 'all_results'
        } else if (dada2) {
            passed = 'asvs_only'
        } else if (otus) {
            passed = 'dada2_stats_fail' in flags ? 'dada2_stats_fail' : 'no_asvs'
        } else {
            error("Unexpected run status flags: ${flags}")
        }
    }

    def failed = flags.findAll { flag -> flag in ['seqfu_fail', 'sfxhd_fail', 'libstrat_fail', 'no_reads'] }
    if (only_dada2_stats_fail) {
        // ponytail: the leading space is in today's output (Q3); drop it once downstream readers agree
        failed << ' no_otus_dada2_stats_fail'
    }
    if ('its_sanity_check_fail' in flags && !has_passed) {
        failed << 'its_sanity_check_fail'
    }

    return [passed: passed, failed: failed]
}

workflow RUN_STATUS {

    take:
    seqfu_check          // [meta, tsv]
    suffix_header_check  // [meta, json]: empty when the check passes
    amplicon_check       // [meta, library strategy]
    no_reads             // [meta, file]: runs empty after fastp, or with no cmsearch hits
    dada2_stats_fail     // [meta, 'true' | 'false']
    ssu_lsu_runs         // [id: id]
    its_sanity           // [id, target, passed]

    main:
    run_status = channel.empty()
        .mix(
            seqfu_check
                .splitCsv(sep: "\t", elem: 1)
                .filter { _meta, row -> row[0] != "OK" }
                .map { meta, _row -> [meta.id, 'seqfu_fail'] },
            suffix_header_check
                .filter { _meta, json -> json.countLines() != 0 }
                .map { meta, _json -> [meta.id, 'sfxhd_fail'] },
            amplicon_check
                .filter { _meta, strategy -> strategy != "AMPLICON" }
                .map { meta, _strategy -> [meta.id, 'libstrat_fail'] },
            no_reads.map { meta, _file -> [meta.id, 'no_reads'] },
            dada2_stats_fail.map { meta, stats_fail -> [meta.id, stats_fail == 'true' ? 'dada2_stats_fail' : 'has_dada2_results'] },
            ssu_lsu_runs.map { run -> [run.id, 'has_ssu_lsu_taxonomies'] },
            its_sanity.map { id, _target, passed -> [id, passed ? 'has_its_taxonomies' : 'its_sanity_check_fail'] },
        )
        .groupTuple()
        .map { id, flags -> [id, classifyRun(flags)] }

    run_status
        .filter { _id, status -> status.passed }
        .map { id, status -> "${id},${status.passed}" }
        .collectFile(name: "qc_passed_runs.csv", storeDir: "${params.outdir}", newLine: true, cache: false)

    run_status
        .flatMap { id, status -> status.failed.collect { failed -> "${id},${failed}" } }
        .collectFile(name: "qc_failed_runs.csv", storeDir: "${params.outdir}", newLine: true, cache: false)
}
