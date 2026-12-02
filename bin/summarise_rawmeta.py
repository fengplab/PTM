#!/usr/bin/env python3
"""Summarise ThermoRawFileParser 1.4.5 output into per-file and per-dataset tables.

For every RAW row in the samplesheet the input directory must hold:
  <accession>__<file stem>.metadata.json   from: ThermoRawFileParser.sh -m 0 -f 4 -c ...
  <accession>__<file stem>.filters.txt     from: ThermoRawFileParser.sh -f 1 -L 2- -s, filter
                                           strings (mzML cvParam MS:1000512) with decimal
                                           numbers removed, then `sort | uniq -c`

JSON layouts were read from the ThermoRawFileParser v1.4.5 source:
  metadata (Writer/Metadata.cs, MetadataWriter.cs): object with lists
    InstrumentProperties / MsData / ScanSettings of {accession, cvLabel, name, value};
    MS2 dissociation types are ScanSettings entries (e.g. MS:1000422 ... value "HCD").
  filters: lines "<count> <pattern>", e.g.
    "  34 ITMS + c ESI d Full ms2 @cid [-]"  (pattern of every MS2/MS3 scan).

The MS2 mass analyzer (Orbitrap "FTMS" vs ion trap "ITMS") is not in the metadata,
so it is read from the filter strings of every MS2/MS3 scan. These decide the
fragment tolerance used in the search, so a file with no MS2 scans, an
unrecognised analyzer, or filter counts that differ from the metadata's MS2/MS3
counts is an error.

Outputs: rawfile_acquisition.tsv (one row per RAW file) and
         dataset_acquisition.tsv (one row per accession).
"""
import argparse
import collections
import csv
import json
import os
import re
import sys

ANALYZERS = ("FTMS", "ITMS", "ASTMS")
ACT_RE = re.compile(r"@([a-z]+)")
LEVEL_RE = re.compile(r"\bms(\d+)\b")
LINE_RE = re.compile(r"^\s*(\d+)\s+(\S.*?)\s*$")
SPS_RE = re.compile(r"\bsps\b")

FILE_COLS = ["accession", "file_name", "instrument_model", "n_ms1", "n_ms2", "n_ms3",
             "metadata_dissociation", "ms2_analyzer", "ms2_activation", "ms3_analyzer",
             "sps_ms3", "min_charge", "max_charge", "n_filter_ms2", "n_filter_ms3"]
DATASET_COLS = ["accession", "n_raw", "instrument_models", "ms2_analyzer", "ms2_activation",
                "n_files_with_ms3", "n_files_sps_ms3", "heterogeneous"]


def log(msg):
    sys.stderr.write("[summarise_rawmeta] %s\n" % msg)


def stem(name):
    return name[:-4] if name.lower().endswith(".raw") else os.path.splitext(name)[0]


def terms(obj, key):
    return [t for t in (obj.get(key) or []) if isinstance(t, dict)]


def term_value(obj, key, name, default="NA"):
    for t in terms(obj, key):
        if t.get("name") == name:
            return t.get("value") if t.get("value") not in (None, "") else default
    return default


def parse_metadata(path):
    with open(path) as fh:
        m = json.load(fh)
    dissoc = sorted(set(t.get("value") for t in terms(m, "ScanSettings")
                        if "dissociation" in (t.get("name") or "") and t.get("value")))
    return {
        "instrument_model": term_value(m, "InstrumentProperties", "Thermo Scientific instrument model"),
        "n_ms1": term_value(m, "MsData", "Number of MS1 spectra", "0"),
        "n_ms2": term_value(m, "MsData", "Number of MS2 spectra", "0"),
        "n_ms3": term_value(m, "MsData", "Number of MS3 spectra", "0"),
        "min_charge": term_value(m, "MsData", "MS min charge"),
        "max_charge": term_value(m, "MsData", "MS max charge"),
        "metadata_dissociation": ",".join(dissoc) if dissoc else "NA",
    }


def parse_filter(fs):
    tok = fs.split()
    analyzer = tok[0] if tok and tok[0] in ANALYZERS else "UNKNOWN"
    acts = ACT_RE.findall(fs)
    return analyzer, acts, bool(SPS_RE.search(fs))


def parse_filters(path):
    """Tally "<count> <pattern>" lines into analyzer/activation/SPS per MS level."""
    ms2_an, ms2_act, ms3_an = collections.Counter(), collections.Counter(), collections.Counter()
    sps = False
    n = collections.Counter()
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            m = LINE_RE.match(line)
            if not m:
                raise ValueError("%s: unexpected line %r" % (path, line))
            count, fs = int(m.group(1)), m.group(2)
            lvl = LEVEL_RE.search(fs)
            level = lvl.group(1) if lvl else "UNKNOWN"
            analyzer, acts, is_sps = parse_filter(fs)
            n[level] += count
            if level == "2":
                ms2_an[analyzer] += count
                if acts:
                    ms2_act[acts[0].upper()] += count
            elif level == "3":
                ms3_an[analyzer] += count
                sps = sps or is_sps
    fmt = lambda c: ",".join(sorted(c)) if c else "NA"
    return {
        "ms2_analyzer": fmt(ms2_an), "ms2_activation": fmt(ms2_act),
        "ms3_analyzer": fmt(ms3_an), "sps_ms3": "yes" if sps else "no",
        "n_filter_ms2": str(n["2"]), "n_filter_ms3": str(n["3"]),
        "_n_other_levels": sum(v for k, v in n.items() if k not in ("2", "3")),
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--indir", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)

    with open(a.samplesheet) as fh:
        raw = [r for r in csv.DictReader(fh) if r["kind"] == "raw"]
    if not raw:
        raise SystemExit("no raw rows in samplesheet")

    rows, errors = [], []
    for r in raw:
        base = os.path.join(a.indir, "%s__%s" % (r["accession"], stem(r["file_name"])))
        mpath, fpath = base + ".metadata.json", base + ".filters.txt"
        missing = [p for p in (mpath, fpath) if not os.path.exists(p)]
        if missing:
            errors.append("%s/%s: missing %s" % (r["accession"], r["file_name"], missing))
            continue
        row = {"accession": r["accession"], "file_name": r["file_name"]}
        row.update(parse_metadata(mpath))
        row.update(parse_filters(fpath))
        n_other = row.pop("_n_other_levels")
        label = "%s/%s" % (r["accession"], r["file_name"])
        if int(row["n_ms2"]) == 0 or int(row["n_filter_ms2"]) == 0:
            errors.append("%s: no MS2 scans (metadata %s, filter strings %s)"
                          % (label, row["n_ms2"], row["n_filter_ms2"]))
        # Every MS2/MS3 spectrum must be accounted for in the filter strings.
        for lvl in ("2", "3"):
            if int(row["n_ms" + lvl]) != int(row["n_filter_ms" + lvl]):
                errors.append("%s: metadata reports %s MS%s spectra but %s MS%s filter strings were read"
                              % (label, row["n_ms" + lvl], lvl, row["n_filter_ms" + lvl], lvl))
        if n_other:
            errors.append("%s: %d filter strings with an MS level other than 2 or 3" % (label, n_other))
        if "UNKNOWN" in row["ms2_analyzer"]:
            errors.append("%s/%s: unrecognised MS2 analyzer in filter strings"
                          % (r["accession"], r["file_name"]))
        rows.append(row)

    by_acc = collections.OrderedDict()
    for row in rows:
        by_acc.setdefault(row["accession"], []).append(row)
    ds_rows = []
    for acc, rs in by_acc.items():
        def tally(col):
            c = collections.Counter(x[col] for x in rs)
            return ";".join("%s(%d)" % (k, v) for k, v in sorted(c.items()))
        combos = set((x["instrument_model"], x["ms2_analyzer"], x["ms2_activation"], x["sps_ms3"]) for x in rs)
        ds_rows.append({
            "accession": acc, "n_raw": str(len(rs)),
            "instrument_models": tally("instrument_model"),
            "ms2_analyzer": tally("ms2_analyzer"), "ms2_activation": tally("ms2_activation"),
            "n_files_with_ms3": str(sum(1 for x in rs if int(x["n_ms3"]) > 0)),
            "n_files_sps_ms3": str(sum(1 for x in rs if x["sps_ms3"] == "yes")),
            "heterogeneous": "yes" if len(combos) > 1 else "no",
        })

    os.makedirs(a.outdir, exist_ok=True)
    for name, cols, data in (("rawfile_acquisition.tsv", FILE_COLS, rows),
                             ("dataset_acquisition.tsv", DATASET_COLS, ds_rows)):
        with open(os.path.join(a.outdir, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(data)

    log("RAW files in samplesheet: %d; summarised: %d; errors: %d" % (len(raw), len(rows), len(errors)))
    for e in errors:
        log("ERROR " + e)
    return 1 if errors or len(rows) != len(raw) else 0


if __name__ == "__main__":
    sys.exit(main())
