// Modification sites on the target genes for one dataset, from both searches.
// Flags caveats; filters nothing on score or localisation.
process TARGET_REPORT {
    tag "${accession}"
    // ptm-python image (Python 3.13.18; target_report.py uses the standard
    // library only), URI from docs/containers.tsv via params.containers.
    container params.containers['ptm-python']

    publishDir "${params.publish_dir}/step2/${params.batch}/${accession}/target_report", mode: 'copy',
        pattern: '*.tsv'

    input:
    tuple val(accession), val(searches), path(psms, stageAs: 'psm/?/psm.tsv'), path(search_params, stageAs: 'params/?/search_params.tsv')
    path fasta
    path targets, stageAs: 'input/target_genes.tsv'

    output:
    tuple val(accession), path("target_sites.tsv"), path("target_gene_summary.tsv"), path("target_report_counts.tsv"), emit: report
    path "versions.yml", emit: versions

    script:
    def search_args = [searches, psms, search_params].transpose()
        .collect { s, p, q -> "--search '${s}' '${p}' '${q}'" }.join(' ')
    """
    target_report.py --accession '${accession}' ${search_args} \\
        --fasta '${fasta}' --targets '${targets}' \\
        --flag-loc-prob ${params.report_flag_loc_prob} --outdir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    def search_args = [searches, psms, search_params].transpose()
        .collect { s, p, q -> "--search '${s}' '${p}' '${q}'" }.join(' ')
    """
    target_report.py --accession '${accession}' ${search_args} \\
        --fasta '${fasta}' --targets '${targets}' \\
        --flag-loc-prob ${params.report_flag_loc_prob} --outdir .
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
