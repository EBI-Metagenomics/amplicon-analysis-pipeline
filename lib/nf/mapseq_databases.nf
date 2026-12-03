/*
    MAPseq reference database slots.

    Each slot has a fixed role (target, tax_ranks). Labels only name outputs.
    A slot is enabled when its `<slot>_db` prefix is set. The prefix names the
    four files written by reference-databases-preprocessing-pipeline:
    <prefix>.fasta, <prefix>-tax.txt, <prefix>.otu, <prefix>.fasta.mscluster
*/

// ITS slots get masked, sanity-checked and merged before publishing.
// Values are the keys its_sanity_checker.py expects in its read_assignments JSON.
def itsSlots() {
    return [unite: 'UNITE', itsonedb: 'ITSoneDB']
}

def mapseqDatabases(params) {
    if (params.containsKey('mapseq_databases')) {
        error("mapseq_databases was removed in v6.3.0. Set one prefix per database instead (--silva_ssu_db, --silva_lsu_db, --pr2_db, --itsonedb_db, --unite_db); see README.md")
    }
    def slots = [
        [id: 'silva_ssu', target: 'SSU', tax_ranks: 'DADA2-SILVA'],
        [id: 'silva_lsu', target: 'LSU', tax_ranks: null         ],
        [id: 'pr2',       target: 'SSU', tax_ranks: 'DADA2-PR2'  ],
        [id: 'itsonedb',  target: 'ITS', tax_ranks: null         ],
        [id: 'unite',     target: 'ITS', tax_ranks: null         ],
    ]
    return slots
        .findAll { slot -> params[slot.id + '_db'] != null }
        .collect { slot ->
            def prefix = params[slot.id + '_db']
            def meta = slot + [
                db_label : params[slot.id + '_label'],
                asv_label: slot.tax_ranks ? params[slot.id + '_asv_label'] : null,
                run_otu  : !params.skip_otu,
                run_asv  : slot.tax_ranks != null && !params.skip_asv,
            ]
            def db = [
                fasta    : file("${prefix}.fasta",           checkIfExists: true),
                tax      : file("${prefix}-tax.txt",         checkIfExists: true),
                otu      : file("${prefix}.otu",             checkIfExists: true),
                mscluster: file("${prefix}.fasta.mscluster", checkIfExists: true),
            ]
            [meta, db]
        }
}
