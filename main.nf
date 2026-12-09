// PTM re-analysis of public PRIDE datasets.
// Step 1 (intake): download RAW and SDRF files with MD5 checks, read acquisition
// metadata from every RAW file, and summarise it per dataset. The per-dataset
// acquisition table decides the search parameters of the next step.
// Step 2 (search): build the search database once per project, search every
// dataset with FragPipe (one search per entry of params.searches), and report
// modification sites on the target genes.

include { DOWNLOAD_ACCESSION } from './modules/local/download_accession'
include { RAW_METADATA       } from './modules/local/raw_metadata'
include { SUMMARISE_RAWMETA  } from './modules/local/summarise_rawmeta'
include { MAKE_FASTA         } from './modules/local/make_fasta'
include { FRAGPIPE_SEARCH    } from './modules/local/fragpipe_search'
include { TARGET_REPORT      } from './modules/local/target_report'

workflow {
    // Images from docs/containers.tsv that processes in this workflow use. A name
    // missing from the TSV would leave `container` null and run the task outside
    // Singularity without any error, so stop before any task starts.
    def required_containers = ['ptm-python']
    def missing_containers = required_containers.findAll { n -> !params.containers[n] }
    if (missing_containers) {
        error "No published image for ${missing_containers} in ${params.containers_tsv} (build and record it with scripts/build_containers.sh)"
    }
    if (!params.samplesheet) {
        error "Missing --samplesheet (make it with bin/make_samplesheet.py)"
    }
    if (!params.publish_dir) {
        error "Missing --publish_dir (NFS publish directory; see conf/params_cluster.yaml)"
    }
    if (!params.batch) {
        error "Missing --batch (name of this download batch, e.g. pilot)"
    }
    if (!params.project_dir) {
        error "Missing --project_dir (BeeGFS project directory; see conf/params_cluster.yaml)"
    }
    if (!params.searches) {
        error "params.searches is empty"
    }

    ch_samplesheet = channel.value(file(params.samplesheet, checkIfExists: true))

    // Sample identity comes from the samplesheet rows, never from file globbing.
    ch_rows = channel.fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            ['accession', 'file_name', 'kind', 'size_bytes', 'url'].each { col ->
                if (!row[col]) {
                    error "Samplesheet row missing '${col}': ${row}"
                }
            }
            if (!(row.accession ==~ /PXD\d{6}/)) {
                error "Bad accession '${row.accession}'"
            }
            if (!(row.file_name ==~ /[A-Za-z0-9._+-]+/)) {
                error "Unsupported characters in file name '${row.file_name}'"
            }
            if (!(row.kind in ['raw', 'sdrf'])) {
                error "Unknown kind '${row.kind}' for ${row.file_name}"
            }
            if (row.kind == 'raw' && !(row.md5 ==~ /[0-9a-f]{32}/)) {
                error "RAW file ${row.file_name} has no valid MD5"
            }
            def stem = row.file_name.replaceFirst(/(?i)\.raw$/, '')
            def meta = [
                accession : row.accession,
                file_name : row.file_name,
                kind      : row.kind,
                size_bytes: row.size_bytes as Long,
                md5       : row.md5 ?: '',
                stem      : stem,
            ]
            [meta, row.url]
        }

    // Duplicate accession/file pairs would silently overwrite each other.
    ch_rows
        .map { meta, _url -> "${meta.accession}/${meta.file_name}" }
        .toList()
        .map { keys ->
            def dups = keys.countBy { k -> k }.findAll { _k, n -> n > 1 }.keySet()
            if (dups) {
                error "Duplicate samplesheet entries: ${dups}"
            }
            log.info "Samplesheet: ${keys.size()} files"
            keys.size()
        }

    // One download task per accession: a single pridepy call (and a single PRIDE
    // file listing) for all of its files. Rows are sorted by file name so the
    // task input, and therefore its -resume hash, does not depend on row order.
    ch_by_accession = ch_rows
        .map { meta, _url -> [meta.accession, meta] }
        .groupTuple()
        .map { accession, metas -> [accession, metas.sort { m -> m.file_name }] }
    DOWNLOAD_ACCESSION(ch_by_accession)

    // Back to one item per file, matched to its samplesheet row by exact file
    // name (never by glob order). Every row must have exactly one file.
    ch_files = DOWNLOAD_ACCESSION.out.files.flatMap { accession, metas, files ->
        def by_name = (files instanceof List ? files : [files]).collectEntries { f -> [(f.name): f] }
        if (by_name.size() != metas.size()) {
            error "${accession}: ${metas.size()} files requested but ${by_name.size()} returned"
        }
        metas.collect { m ->
            if (!by_name.containsKey(m.file_name)) {
                error "${accession}: ${m.file_name} missing from the download output"
            }
            [m, by_name[m.file_name]]
        }
    }

    ch_raw = ch_files.filter { meta, _f -> meta.kind == 'raw' }
    RAW_METADATA(ch_raw)

    ch_json = RAW_METADATA.out.json
        .map { _meta, m, q -> [m, q] }
        .flatten()
        .collect()
    SUMMARISE_RAWMETA(ch_samplesheet, ch_json)

    // ---- Step 2: search ----
    // Every dataset needs a row in the search settings (label, alkylation,
    // enzyme, template); check before any search starts.
    def settings_file = file(params.search_settings, checkIfExists: true)
    def settings_acc = settings_file.readLines().drop(1).findAll { line -> line.trim() }.collect { line -> line.split('\t')[0] }
    ch_raw
        .map { meta, _f -> meta.accession }
        .unique()
        .map { acc ->
            if (!(acc in settings_acc)) {
                error "${acc} has no row in ${params.search_settings}"
            }
            acc
        }

    ch_targets = file(params.target_genes, checkIfExists: true)
    MAKE_FASTA(params.proteome_id, ch_targets)

    // All RAW files of a dataset go into one search, sorted by name so the
    // task hash does not depend on download order.
    ch_search_in = ch_raw
        .map { meta, f -> [meta.accession, f] }
        .groupTuple()
        .map { acc, files -> [acc, files.sort { f -> f.name }] }
        .combine(channel.fromList(params.searches))
        .map { acc, files, search -> [acc, search, files] }
    FRAGPIPE_SEARCH(
        ch_search_in,
        MAKE_FASTA.out.fasta,
        SUMMARISE_RAWMETA.out.per_dataset,
        settings_file,
        file(params.search_mods, checkIfExists: true),
    )

    // Both searches of a dataset, in the order of params.searches.
    ch_report_in = FRAGPIPE_SEARCH.out.psm
        .groupTuple(size: params.searches.size())
        .map { acc, searches, psms, pars ->
            def order = searches.collect { s -> params.searches.indexOf(s) }
            def idx = (0..<searches.size()).toList().sort { i -> order[i] }
            [acc, idx.collect { i -> searches[i] }, idx.collect { i -> psms[i] }, idx.collect { i -> pars[i] }]
        }
    TARGET_REPORT(ch_report_in, MAKE_FASTA.out.fasta, ch_targets)

    DOWNLOAD_ACCESSION.out.versions
        .mix(RAW_METADATA.out.versions, SUMMARISE_RAWMETA.out.versions,
             MAKE_FASTA.out.versions, FRAGPIPE_SEARCH.out.versions, TARGET_REPORT.out.versions)
        .map { f -> f.text.trim() + '\n' }
        .unique()
        .collectFile(
            name: 'software_versions.yml',
            storeDir: "${params.publish_dir}/step1/${params.batch}/pipeline_info",
            sort: true,
        )
}
