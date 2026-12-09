// One FragPipe headless search of one dataset (all its RAW files together).
// The workflow file is generated inside the task from the template shipped in
// this container (bin/make_fragpipe_workflow.py), so template and FragPipe
// version always match. Identification only: no quantification.
//
// Licence keys come from Nextflow secrets MSFRAGGER_KEY and IONQUANT_KEY
// (nextflow secrets set ...); they are never written to params or config.
process FRAGPIPE_SEARCH {
    tag "${accession} ${search}"
    // UNVERIFIED: tag not yet pulled; biocontainers tag of bioconda fragpipe 24.0 build hdfd78af_2.
    container 'quay.io/biocontainers/fragpipe:24.0--hdfd78af_2'
    secret 'MSFRAGGER_KEY'
    secret 'IONQUANT_KEY'

    publishDir "${params.publish_dir}/step2/${params.batch}/${accession}/${search}", mode: 'copy',
        saveAs: { fn -> fn == 'versions.yml' ? null : fn.tokenize('/')[-1] }

    input:
    tuple val(accession), val(search), path(raws, stageAs: 'raw/*')
    path fasta
    path acquisition
    path settings
    path mods

    output:
    tuple val(accession), val(search), path("fp_out/psm.tsv"), path("search_params.tsv"), emit: psm
    path "fp_out/{peptide,protein}.tsv", emit: tables
    path "fp_out/fragpipe.workflow", emit: workflow
    path "fp_out/log_*.txt", emit: log
    path "versions.yml", emit: versions

    script:
    // FragPipe's --ram is the Java heap for its tools; leave room for the rest.
    def ram = Math.max(1, (task.memory.toGiga() * 0.85) as int)
    def raw_args = (raws instanceof List ? raws : [raws]).collect { r -> "'${r}'" }.join(' ')
    """
    export HOME="\$PWD/.home"
    mkdir -p "\$HOME" tools fp_out

    # Locate the conda prefix of this image (the bioconda wrapper expects CONDA_PREFIX).
    PREFIX=\$(cd "\$(dirname "\$(command -v fragpipe)")/.." && pwd)
    set -- "\$PREFIX"/share/fragpipe-*/
    if [ \$# -ne 1 ] || [ ! -d "\$1" ]; then echo "Expected one FragPipe install under \$PREFIX/share" >&2; exit 1; fi
    FP_HOME=\${1%/}

    # FragPipe wants MSFragger (with its ext/ folder), IonQuant and diaTracer in one folder.
    for pat in 'msfragger-*/MSFragger-*/MSFragger-*.jar' 'ionquant-*/IonQuant-*/IonQuant-*.jar' 'diatracer-*/diatracer-*/diaTracer-*.jar'; do
        set -- "\$PREFIX"/share/\$pat
        if [ \$# -ne 1 ] || [ ! -f "\$1" ]; then echo "Expected one jar matching \$pat" >&2; exit 1; fi
        ln -s "\$1" tools/
    done
    ln -s "\$(dirname "\$(readlink tools/MSFragger-*.jar)")/ext" tools/ext

    make_fragpipe_workflow.py \\
        --template-dir "\$FP_HOME/workflows" \\
        --mods '${mods}' --search '${search}' --settings '${settings}' \\
        --acquisition '${acquisition}' --accession '${accession}' \\
        --fasta "\$PWD/${fasta}" \\
        --missed-cleavages ${params.search_missed_cleavages} \\
        --max-mods ${params.search_max_mods} \\
        --max-combinations ${params.search_max_combinations} \\
        --db-slices ${params.search_db_slices} \\
        --outdir . ${raw_args}

    CONDA_PREFIX="\$PREFIX" fragpipe \\
        --msfragger_key "\$MSFRAGGER_KEY" --ionquant_key "\$IONQUANT_KEY" \\
        --headless --threads ${task.cpus} --ram ${ram} \\
        --workflow fragpipe.workflow --manifest fragpipe.manifest \\
        --workdir "\$PWD/fp_out" --config-tools-folder "\$PWD/tools"

    # FragPipe's exit status alone is not trusted: require the report tables.
    for f in psm peptide protein; do
        n=\$(wc -l < "fp_out/\$f.tsv")
        if [ "\$n" -lt 2 ]; then echo "fp_out/\$f.tsv is missing or has no rows" >&2; exit 1; fi
    done
    echo "${accession} ${search}: \$(( \$(wc -l < fp_out/psm.tsv) - 1 )) PSMs at 1% FDR"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fragpipe: \$(basename "\$FP_HOME" | sed 's/^fragpipe-//')
        msfragger: \$(basename tools/MSFragger-*.jar .jar | sed 's/^MSFragger-//')
        philosopher: \$(philosopher version 2>&1 | sed -n 's/.*version=\\(v[0-9][^ ]*\\).*/\\1/p' | head -1)
    END_VERSIONS
    """

    stub:
    def raw_args = (raws instanceof List ? raws : [raws]).collect { r -> "'${r}'" }.join(' ')
    """
    mkdir -p fp_out
    cp '${projectDir}/tests/data/stub_psm_${search}.tsv' fp_out/psm.tsv
    for f in peptide protein; do printf 'Peptide\\nPEPTIDEK\\n' > "fp_out/\$f.tsv"; done
    printf '# Workflow: stub\\n' > fp_out/fragpipe.workflow
    printf 'stub\\n' > fp_out/log_stub.txt
    make_fragpipe_workflow.py \\
        --template-dir '${projectDir}/tests/data/fragpipe_workflows' \\
        --mods '${mods}' --search '${search}' --settings '${settings}' \\
        --acquisition '${acquisition}' --accession '${accession}' \\
        --fasta "\$PWD/${fasta}" \\
        --missed-cleavages ${params.search_missed_cleavages} \\
        --max-mods ${params.search_max_mods} \\
        --max-combinations ${params.search_max_combinations} \\
        --db-slices ${params.search_db_slices} \\
        --outdir . ${raw_args}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fragpipe: stub
    END_VERSIONS
    """
}
