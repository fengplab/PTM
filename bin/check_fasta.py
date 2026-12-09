#!/usr/bin/env python3
"""Record and check the search database built by `philosopher database`.

Two subcommands:

  query  Ask the UniProt REST API for the current release and the number of
         reviewed entries in a proteome; write them to a one-row TSV. Run it
         before and after the download, so a release change mid-download is
         caught.
  check  Count target, contaminant and decoy entries in the FASTA, require the
         target count to equal UniProt's reviewed count and every target gene
         symbol to be present, and write fasta_info.tsv.

Standard library only (runs with the FragPipe container's Python 3.11).
"""
import argparse
import csv
import re
import sys
import urllib.parse
import urllib.request

UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
GN_RE = re.compile(r"\bGN=(\S+)")


def die(msg):
    sys.exit(f"check_fasta: {msg}")


def query(a):
    q = f"proteome:{a.proteome}"
    if a.reviewed:
        q += " AND reviewed:true"
    url = UNIPROT + "?" + urllib.parse.urlencode({"query": q, "format": "list", "size": 1})
    with urllib.request.urlopen(url, timeout=120) as r:
        headers = {k.lower(): v for k, v in r.headers.items()}
    # x-total-results is documented; x-uniprot-release is
    # UNVERIFIED: header name taken from UniProt practice, not yet seen in a response here.
    release = headers.get("x-uniprot-release")
    total = headers.get("x-total-results")
    if not release or not total:
        die(f"UniProt response lacks x-uniprot-release or x-total-results: {sorted(headers)}")
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["proteome", "reviewed_only", "uniprot_release", "uniprot_entries", "query"])
        w.writerow([a.proteome, "yes" if a.reviewed else "no", release, total, q])


def read_one(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if len(rows) != 1:
        die(f"{path}: expected one row")
    return rows[0]


def classify(header, decoy, contam):
    name = header[1:]
    if name.startswith(decoy):
        return "decoy"
    if name.startswith(contam):
        return "contaminant"
    return "target"


def check(a):
    before, after = read_one(a.before), read_one(a.after)
    if (before["uniprot_release"], before["uniprot_entries"]) != (after["uniprot_release"], after["uniprot_entries"]):
        die(f"UniProt changed during the download: {before} vs {after}; rerun")
    counts = {"target": 0, "contaminant": 0, "decoy": 0}
    genes = set()
    with open(a.fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                kind = classify(line.rstrip("\n"), a.decoy_prefix, a.contam_prefix)
                counts[kind] += 1
                if kind == "target":
                    m = GN_RE.search(line)
                    if m:
                        genes.add(m.group(1))
    expected = int(before["uniprot_entries"])
    if counts["target"] != expected:
        die(f"{counts['target']} target entries in the FASTA but UniProt reports {expected}")
    if counts["decoy"] != counts["target"] + counts["contaminant"]:
        die(f"{counts['decoy']} decoys for {counts['target'] + counts['contaminant']} target and contaminant entries")
    with open(a.targets, newline="") as fh:
        wanted = [r["gene_symbol"] for r in csv.DictReader(fh, delimiter="\t")]
    missing = [g for g in wanted if g not in genes]
    if missing:
        die(f"target gene symbols not in the FASTA (GN=): {missing}")
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["fasta", "proteome", "reviewed_only", "isoforms", "uniprot_release",
                    "downloaded_utc", "philosopher", "n_target", "n_contaminant", "n_decoy",
                    "decoy_prefix", "contaminant_prefix", "n_target_genes_found"])
        w.writerow([a.fasta_name, before["proteome"], before["reviewed_only"], "no",
                    before["uniprot_release"], a.downloaded_utc, a.philosopher,
                    counts["target"], counts["contaminant"], counts["decoy"],
                    a.decoy_prefix, a.contam_prefix, len(wanted)])
    print(f"FASTA: {counts['target']} target, {counts['contaminant']} contaminant, "
          f"{counts['decoy']} decoy entries; UniProt {before['uniprot_release']}; "
          f"all {len(wanted)} target genes present")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    q = sub.add_parser("query")
    q.add_argument("--proteome", required=True)
    q.add_argument("--reviewed", action="store_true")
    q.add_argument("--out", required=True)
    c = sub.add_parser("check")
    c.add_argument("--fasta", required=True)
    c.add_argument("--fasta-name", required=True)
    c.add_argument("--before", required=True)
    c.add_argument("--after", required=True)
    c.add_argument("--targets", required=True)
    c.add_argument("--decoy-prefix", default="rev_")
    c.add_argument("--contam-prefix", default="contam_")
    c.add_argument("--downloaded-utc", required=True)
    c.add_argument("--philosopher", required=True)
    c.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    query(a) if a.cmd == "query" else check(a)


if __name__ == "__main__":
    main()
