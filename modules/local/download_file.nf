// Download one PRIDE file with pridepy 0.0.16, then verify it independently against
// the size and MD5 from the step 0 manifest before it becomes a task output.
// pridepy options checked against the 0.0.16 source (pridepy.py, download/pride.py)
// and docs/usage.md:
//   download-file-by-name -a accession -f exact file name -o output folder
//   -p protocol (default here: aspera, via the ascp client bundled with pridepy,
//      port 33001); on failure pridepy falls back to the other protocols and
//      raises (non-zero exit) if every one fails
//   --aspera-maximum-bandwidth : Aspera rate cap (pridepy default 100M)
//   --checksum-check : pridepy also validates against PRIDE's checksum file
// PRIDE API calls (status, file list, checksums) are throttled by PRIDE, and
// concurrent bursts returned HTTP 500 on the cluster. So:
//   - parallel tasks start their first API call download_stagger seconds apart
//     (offset by the task's slot among max_downloads), in addition to the
//     slurm profile's submitRateLimit;
//   - a failed pridepy call is retried after download_retry_waits seconds
//     (default 1, 2, 4 and 8 minutes; 5 attempts in all). The size/MD5 check is
//     not retried: a mismatch after a completed transfer fails the task at once.
// RAW files stay in the work directory (BeeGFS) for the later search step and
// are never published. SDRF files are published to NFS.
process DOWNLOAD_FILE {
    tag "${meta.accession}/${meta.file_name}"
    // ptm-python image (Python 3.13.18 + pridepy 0.0.16 from pixi.lock), URI from
    // docs/containers.tsv via params.containers (see nextflow.config).
    container params.containers['ptm-python']
    maxForks params.max_downloads

    publishDir "${params.publish_dir}/step1/${params.batch}/${meta.accession}/sdrf",
        mode: 'copy',
        saveAs: { fn -> (meta.kind == 'sdrf' && fn == meta.file_name) ? fn : null }

    input:
    tuple val(meta), val(_url)

    output:
    tuple val(meta), path("${meta.file_name}"), emit: file
    path "versions.yml", emit: versions

    script:
    def md5_arg = meta.md5 ? "--md5 ${meta.md5}" : "--allow-no-md5"
    def stagger = ((task.index - 1) % params.max_downloads) * params.download_stagger
    def retry_waits = params.download_retry_waits.join(' ')
    """
    # Stagger the first PRIDE API call of tasks that start together.
    echo "[download] task ${task.index}: waiting ${stagger}s before the first request" >&2
    sleep ${stagger}

    ok=0
    attempt=0
    for wait_s in 0 ${retry_waits}; do
        attempt=\$((attempt + 1))
        if [ "\$wait_s" -gt 0 ]; then
            echo "[download] attempt \$((attempt - 1)) failed; retrying in \${wait_s}s" >&2
            rm -rf dl
            sleep "\$wait_s"
        fi
        echo "[download] attempt \$attempt: pridepy -p ${params.download_protocol}" >&2
        if pridepy download-file-by-name \\
            -a '${meta.accession}' \\
            -f '${meta.file_name}' \\
            -o dl \\
            -p '${params.download_protocol}' \\
            --aspera-maximum-bandwidth '${params.aspera_max_bandwidth}' \\
            --checksum-check; then
            ok=1
            break
        fi
    done
    if [ "\$ok" -ne 1 ]; then
        echo "[download] giving up on ${meta.file_name} after \$attempt attempts" >&2
        exit 1
    fi

    verify_file.py --file 'dl/${meta.file_name}' --size ${meta.size_bytes} ${md5_arg}
    mv 'dl/${meta.file_name}' '${meta.file_name}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pridepy: \$(pridepy --version | sed 's/.*version //')
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """

    stub:
    """
    printf 'stub\\n' > '${meta.file_name}'
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pridepy: stub
    END_VERSIONS
    """
}
