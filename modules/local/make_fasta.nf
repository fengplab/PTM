// Search database: UniProt reference proteome (Swiss-Prot reviewed, canonical
// only) plus common contaminants and reversed decoys, built with the same
// Philosopher that FragPipe bundles. Runs once per project: storeDir keeps the
// result on BeeGFS and later runs and batches reuse it, so every dataset is
// searched against the same database release.
process MAKE_FASTA {
    tag "${proteome}"
    // UNVERIFIED: tag not yet pulled; biocontainers tag of bioconda fragpipe 24.0 build hdfd78af_2.
    container 'quay.io/biocontainers/fragpipe:24.0--hdfd78af_2'

    storeDir "${params.project_dir}/resources/fasta/${proteome}_reviewed_canonical"
    publishDir "${params.publish_dir}/resources/fasta", mode: 'copy', pattern: '*_info.tsv'

    input:
    val proteome
    path targets

    output:
    path "${proteome}_reviewed_canonical_contam_decoys.fasta", emit: fasta
    path "${proteome}_reviewed_canonical_fasta_info.tsv", emit: info
    path "versions.yml", emit: versions

    script:
    def stem = "${proteome}_reviewed_canonical"
    """
    export HOME="\$PWD/.home"
    mkdir -p "\$HOME" build
    PHILOSOPHER_VERSION=\$(philosopher version 2>&1 | sed -n 's/.*version=\\(v[0-9][^ ]*\\).*/\\1/p' | head -1)
    test -n "\$PHILOSOPHER_VERSION"

    check_fasta.py query --proteome '${proteome}' --reviewed --out before.tsv
    STAMP=\$(date -u +%Y-%m-%dT%H:%M:%SZ)
    (
        cd build
        philosopher workspace --init --nocheck
        philosopher database --id '${proteome}' --reviewed --contam --contamprefix
        philosopher workspace --clean --nocheck
    )
    check_fasta.py query --proteome '${proteome}' --reviewed --out after.tsv

    n=\$(find build -maxdepth 1 -name '*-decoys-*.fas' | wc -l)
    if [ "\$n" -ne 1 ]; then echo "Expected one Philosopher FASTA, found \$n" >&2; exit 1; fi
    mv build/*-decoys-*.fas tmp.fasta
    check_fasta.py check --fasta tmp.fasta --fasta-name '${stem}_contam_decoys.fasta' \\
        --before before.tsv --after after.tsv --targets '${targets}' \\
        --downloaded-utc "\$STAMP" --philosopher "\$PHILOSOPHER_VERSION" \\
        --out '${stem}_fasta_info.tsv'
    mv tmp.fasta '${stem}_contam_decoys.fasta'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        philosopher: \$PHILOSOPHER_VERSION
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    def stem = "${proteome}_reviewed_canonical"
    """
    cp '${projectDir}/tests/data/stub_search.fasta' '${stem}_contam_decoys.fasta'
    printf 'fasta\\tuniprot_release\\n%s\\tstub\\n' '${stem}_contam_decoys.fasta' > '${stem}_fasta_info.tsv'
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        philosopher: stub
    END_VERSIONS
    """
}
