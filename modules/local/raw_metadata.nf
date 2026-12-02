// Read acquisition metadata from one Thermo RAW file with ThermoRawFileParser 1.4.5.
// Flags checked against the v1.4.5 source (MainClass.cs):
//   metadata : -i input, -o output dir, -f 4 = no spectra output (default would
//              be MGF when -m is given), -m 0 = JSON metadata, -c metadata file
//   filters  : -f 1 = mzML, -L 2- = MS levels 2 and above, -s = write to stdout
//              (implies silent logging)
// The MS2/MS3 filter strings (mzML cvParam MS:1000512, one per spectrum) give the
// mass analyzer (FTMS/ITMS), activation and SPS-MS3, which the metadata JSON does
// not. They are taken from the mzML stream and reduced to counts of distinct
// patterns (decimal numbers such as precursor m/z, energies and ranges removed),
// so no mzML file is written.
// The `query` subcommand is not used: in 1.4.5 (and upstream master) it reads
// isolationWidth.Value without a null check (Query/ProxiSpectrumReader.cs), and
// crashed with "Nullable object must have a value" on a PXD059089 file whose
// scans lack the "MS2 Isolation Width:" trailer. The mzML writer guards this
// case (MzMlSpectrumWriter.cs).
process RAW_METADATA {
    tag "${meta.accession}/${meta.file_name}"
    // UNVERIFIED: tag derived from the bioconda build string (thermorawfileparser
    // 1.4.5, build h05cac1d_1, noarch, package MD5 8a293809015a7760c8c4ab6dc5dde173);
    // quay.io was unreachable from the build session.
    container 'quay.io/biocontainers/thermorawfileparser:1.4.5--h05cac1d_1'

    input:
    tuple val(meta), path(raw)

    output:
    tuple val(meta), path("${meta.accession}__${meta.stem}.metadata.json"), path("${meta.accession}__${meta.stem}.filters.txt"), emit: json
    path "versions.yml", emit: versions

    script:
    def prefix = "${meta.accession}__${meta.stem}"
    """
    ThermoRawFileParser.sh -i '${raw}' -o . -f 4 -m 0 -c '${prefix}.metadata.json'
    test -s '${prefix}.metadata.json'

    # One line per distinct filter-string pattern: "<count> <pattern>".
    ThermoRawFileParser.sh -i '${raw}' -f 1 -L 2- -s \\
        | sed -n '/accession="MS:1000512"/s/.*value="\\([^"]*\\)".*/\\1/p' \\
        | sed -E 's/[0-9]+\\.[0-9]+//g' \\
        | sort | uniq -c > '${prefix}.filters.txt'
    if [ ! -s '${prefix}.filters.txt' ]; then
        echo "No MS2/MS3 filter strings in ${meta.file_name}" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        thermorawfileparser: \$(ThermoRawFileParser.sh --version)
    END_VERSIONS
    """

    stub:
    def prefix = "${meta.accession}__${meta.stem}"
    """
    cat > '${prefix}.metadata.json' <<'EOF'
    {"InstrumentProperties":[{"accession":"MS:1000494","cvLabel":"MS","name":"Thermo Scientific instrument model","value":"Stub Orbitrap"}],
     "MsData":[{"accession":"PRIDE:0000481","cvLabel":"PRIDE","name":"Number of MS1 spectra","value":"10"},
               {"accession":"PRIDE:0000482","cvLabel":"PRIDE","name":"Number of MS2 spectra","value":"100"}],
     "ScanSettings":[{"accession":"MS:1000422","cvLabel":"MS","name":"beam-type collision-induced dissociation","value":"HCD"}]}
    EOF
    printf '%7d %s\\n' 100 'FTMS + c NSI d Full ms2 @hcd [-]' > '${prefix}.filters.txt'
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        thermorawfileparser: stub
    END_VERSIONS
    """
}
