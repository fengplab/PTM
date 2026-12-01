// Download all samplesheet files of one PRIDE accession in a single pridepy call,
// then verify every file independently against the size and MD5 from the step 0
// manifest before it becomes a task output.
//
// Why one task per accession: per-file tasks each called PRIDE's API (status,
// file list, checksums) and parallel bursts returned HTTP 500. One
// download-files-by-list call lists the project's files once (and fetches the
// checksum file once) for the whole accession, and does not call /status.
//
// pridepy 0.0.16 options checked against its source (pridepy.py,
// download/base.py, download/pride.py) and docs/usage.md:
//   download-files-by-list -a accession -F file with one file name per line
//   -o output folder (files land flat: <folder>/<file name>)
//   -p protocol (default here: aspera, ascp bundled with pridepy, port 33001;
//      failed files fall back to the other protocols; exits non-zero if any
//      file could not be downloaded)
//   --aspera-maximum-bandwidth (pridepy default 100M)
//   --checksum-check : validate against PRIDE's checksum file
//   --skip-if-downloaded-already : on a retry, keep files already present
// Names pridepy cannot find are only logged as a warning, so the size/MD5 check
// below (which fails on a missing file) is what guarantees nothing is dropped.
//
// Pacing: tasks of different accessions start their first API call
// download_stagger seconds apart (slot offset among max_downloads); a failed
// pridepy call is retried after download_retry_waits seconds (default 1, 2, 4,
// 8 minutes). The size/MD5 check is not retried.
// RAW files stay in the work directory (BeeGFS) for the later search step and
// are never published. SDRF files are published to NFS.
process DOWNLOAD_ACCESSION {
    tag "${accession} (${metas.size()} files)"
    // ptm-python image (Python 3.13.18 + pridepy 0.0.16 from pixi.lock), URI from
    // docs/containers.tsv via params.containers (see nextflow.config).
    container params.containers['ptm-python']
    maxForks params.max_downloads

    publishDir "${params.publish_dir}/step1/${params.batch}/${accession}/sdrf",
        mode: 'copy',
        saveAs: { fn ->
            def name = fn.tokenize('/')[-1]
            metas.any { m -> m.kind == 'sdrf' && m.file_name == name } ? name : null
        }

    input:
    tuple val(accession), val(metas)

    output:
    tuple val(accession), val(metas), path("files/*"), emit: files
    path "versions.yml", emit: versions

    script:
    def stagger = ((task.index - 1) % params.max_downloads) * params.download_stagger
    def retry_waits = params.download_retry_waits.join(' ')
    // File names are restricted to [A-Za-z0-9._+-] by main.nf, so plain single
    // quotes are safe; printf repeats its format for every group of arguments.
    def file_args = metas.collect { m -> "'${m.file_name}'" }.join(' ')
    def expected_args = metas.collect { m -> "'${m.file_name}' ${m.size_bytes} '${m.md5 ?: '-'}'" }.join(' ')
    """
    printf '%s\\n' ${file_args} > files.txt
    printf '%s\\t%s\\t%s\\n' ${expected_args} > expected.tsv
    echo "[download] ${accession}: \$(wc -l < files.txt) files requested" >&2

    # Stagger the first PRIDE API call of tasks that start together.
    echo "[download] task ${task.index}: waiting ${stagger}s before the first request" >&2
    sleep ${stagger}

    ok=0
    attempt=0
    for wait_s in 0 ${retry_waits}; do
        attempt=\$((attempt + 1))
        if [ "\$wait_s" -gt 0 ]; then
            echo "[download] attempt \$((attempt - 1)) failed; retrying in \${wait_s}s (files already downloaded are kept)" >&2
            sleep "\$wait_s"
        fi
        echo "[download] attempt \$attempt: pridepy download-files-by-list -p ${params.download_protocol}" >&2
        if pridepy download-files-by-list \\
            -a '${accession}' \\
            -F files.txt \\
            -o dl \\
            -p '${params.download_protocol}' \\
            --aspera-maximum-bandwidth '${params.aspera_max_bandwidth}' \\
            --checksum-check \\
            --skip-if-downloaded-already; then
            ok=1
            break
        fi
    done
    if [ "\$ok" -ne 1 ]; then
        echo "[download] giving up on ${accession} after \$attempt attempts" >&2
        exit 1
    fi

    # Verify every requested file against the manifest (missing files fail here),
    # then move it into files/; nothing else is emitted.
    mkdir -p files
    n_ok=0
    while IFS=\$'\\t' read -r name size md5; do
        if [ "\$md5" = "-" ]; then
            verify_file.py --file "dl/\$name" --size "\$size" --allow-no-md5
        else
            verify_file.py --file "dl/\$name" --size "\$size" --md5 "\$md5"
        fi
        mv "dl/\$name" "files/\$name"
        n_ok=\$((n_ok + 1))
    done < expected.tsv
    echo "[download] ${accession}: ${metas.size()} files requested, \$n_ok verified" >&2
    [ "\$n_ok" -eq ${metas.size()} ]

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pridepy: \$(pridepy --version | sed 's/.*version //')
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    def names = metas.collect { m -> "'files/${m.file_name}'" }.join(' ')
    """
    mkdir -p files
    for f in ${names}; do printf 'stub\\n' > "\$f"; done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pridepy: stub
    END_VERSIONS
    """
}
