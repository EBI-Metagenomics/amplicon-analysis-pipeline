
process ITS_SANITY_CHECKER {
    tag "${meta.id}:${meta.target ?: 'unknown'}"
    label 'light'
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        "https://depot.galaxyproject.org/singularity/mgnify-pipelines-toolkit:${params.mpt_version}":
        "biocontainers/mgnify-pipelines-toolkit:${params.mpt_version}" }"

    input:
    // [] for a database with no hits
    tuple val(meta), path(itsonedb_mseq), path(unite_mseq), path(its_reads)

    output:
    tuple val(meta), path("*_its_sanity_check.json")   , emit: its_sanity_check_out
    tuple val(meta), path("*_its_sanity_check_mqc.tsv"), emit: its_sanity_check_out_mqc
    path "versions.yml"                                , emit: versions

    script:
    def tax_assignment_count_test_threshold = params.tax_assignment_count_test_threshold
    def mapping_proportion_test_threshold = params.mapping_proportion_test_threshold
    def rank_proportion_test_threshold = params.rank_proportion_test_threshold
    def output_prefix = meta.target ? "${meta.id}_${meta.target}" : meta.id
    """
    its_sanity_checker.py \\
        ${itsonedb_mseq ? "--itsonedb_mseq ${itsonedb_mseq}" : ''} \\
        ${unite_mseq ? "--unite_mseq ${unite_mseq}" : ''} \\
        --its_reads ${its_reads} \\
        --tax_assignment_count_test_threshold ${tax_assignment_count_test_threshold} \\
        --mapping_proportion_test_threshold ${mapping_proportion_test_threshold} \\
        --rank_proportion_test_threshold ${rank_proportion_test_threshold} \\
        -p ${output_prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mgnify-pipelines-toolkit: ${params.mpt_version}
    END_VERSIONS
    """

}
