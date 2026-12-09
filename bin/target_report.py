#!/usr/bin/env python3
"""Modification sites on the target genes, from FragPipe psm.tsv files.

Inputs, for one dataset:
- psm.tsv and search_params.tsv of each search (FDR-filtered by Philosopher:
  1% PSM, peptide and protein level);
- the search FASTA (to place peptides on every target protein);
- assets/target_genes.tsv.

Outputs:
- target_sites.tsv: one row per (search, gene, protein, position, residue,
  modification) with PSM counts, best scores, localisation and caveat flags;
- target_gene_summary.tsv: per gene, whether and how often it was identified;
- target_report_counts.tsv: rows in and out at each step.

Nothing is filtered on localisation or score here; caveats are flags.
Identification only: no quantification.

Coordinates: positions in "Assigned Modifications" are 1-based within the
peptide; protein positions are 1-based (UniProt convention). A peptide at
0-based string offset o in the protein puts peptide position p at protein
position o + p.
"""
import argparse
import csv
import os
import re
import sys
from collections import defaultdict

MASS_TOL = 0.002   # Da, to match reported mod masses to the searched ones
FIXED = {"C": 57.021464}  # carbamidomethyl, ignored as a site (fixed mod)
REQUIRED = ["Spectrum", "Peptide", "Modified Peptide", "Expectation", "Probability",
            "Assigned Modifications", "Gene", "Mapped Genes"]
MOD_RE = re.compile(r"^\s*(?:(\d+)([A-Z])|(N-term)|(C-term))\((-?\d+(?:\.\d+)?)\)\s*$")
LOC_HEADER_RE = re.compile(r"([A-Za-z]+):(\d+\.\d+)")
LOC_VALUE_RE = re.compile(r"([A-Z])(?:\((\d*\.?\d+)\))?")
GN_RE = re.compile(r"\bGN=(\S+)")
FLAGS = {
    "Acetyl": "K+42: acetyl and trimethyl differ by 0.036 Da",
    "Trimethyl": "K+42: acetyl and trimethyl differ by 0.036 Da",
    "Methyl": "methylation mass mimics amino-acid substitutions",
    "Methyl_TMT": "methylation mass mimics amino-acid substitutions",
    "Dimethyl": "methylation mass mimics amino-acid substitutions",
    "Deamidation": "often a preparation artefact; 0.019 Da from the 13C isotope peak",
    "GlyGly": "same mass as a double carbamidomethyl-K artefact",
    "Phosphoribosyl": "same mass as phospho + pentose; inspect spectra",
}
SITE_COLS = ["accession", "search", "gene", "protein", "protein_position", "residue",
             "modification", "mass", "n_psms", "n_peptides", "peptides",
             "best_expectation", "best_probability", "max_localization_prob",
             "shared_with_other_genes", "flags"]


def die(msg):
    sys.exit(f"target_report: {msg}")


def out_path(outdir, name):
    """Refuse to write through an existing link (e.g. a staged input file)."""
    path = os.path.join(outdir, name)
    if os.path.islink(path):
        die(f"{path} is a link; refusing to overwrite what it points to")
    return path


def read_tsv(path):
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return r.fieldnames or [], list(r)


def read_fasta(path):
    """Target entries only (no decoys/contaminants): accession -> (gene, sequence)."""
    out, acc, gene, seq = {}, None, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if acc:
                    out[acc] = (gene, "".join(seq))
                name = line[1:].split()[0]
                acc = None if name.startswith(("rev_", "contam_")) else name
                m = GN_RE.search(line)
                gene, seq = (m.group(1) if m else None), []
            elif acc:
                seq.append(line.strip())
    if acc:
        out[acc] = (gene, "".join(seq))
    return out


def parse_mods(text):
    """'N-term(304.2071), 5K(304.2071)' -> [(pos, residue_or_term, mass)]."""
    out = []
    if not text.strip():
        return out
    for part in text.split(","):
        m = MOD_RE.match(part)
        if not m:
            die(f"cannot parse modification '{part}' in '{text}'")
        if m.group(1):
            out.append((int(m.group(1)), m.group(2), float(m.group(5))))
        else:
            out.append((1 if m.group(3) else -1, "N-term" if m.group(3) else "C-term", float(m.group(5))))
    return out


def mod_lookup(params):
    """search_params rows -> list of (residue tokens, masses accepted, name, report)."""
    table = []
    for r in params:
        res = r["residues"]
        tokens = {"N-term"} if res in ("[^", "n^") else set(res)
        mass = float(r["mass_entered"])
        masses = {mass}
        for aa, fx in FIXED.items():  # reported either relative to fixed or as total
            if aa in tokens and r["alkylation"] == "carbamidomethyl":
                masses.add(mass + fx)
        table.append((tokens, masses, r["name"], r["report"], res))
    return table


def name_mod(table, residue, mass):
    hits = [(n, rep, res) for toks, ms, n, rep, res in table
            if residue in toks and any(abs(mass - m) <= MASS_TOL for m in ms)]
    if residue == "C" and not hits and abs(mass - FIXED["C"]) <= MASS_TOL:
        return None  # fixed carbamidomethyl
    if not hits:
        die(f"modification {residue}({mass}) is not one of the searched modifications")
    if len({h[0] for h in hits}) > 1:
        # Protein N-term acetyl vs peptide N-term label are separated by mass,
        # so more than one name means the table itself is ambiguous.
        die(f"ambiguous modification {residue}({mass}): {hits}")
    return hits[0]


def loc_columns(fields):
    cols = []
    for f in fields:
        m = LOC_HEADER_RE.search(f)
        if m and "Best" not in f:
            cols.append((f, set(m.group(1)), float(m.group(2))))
    return cols


def loc_prob(row, cols, pos, residue, mass):
    """PTMProphet probability at peptide position pos, if a column covers it."""
    for col, residues, cmass in cols:
        if residue in residues and abs(cmass - mass) <= 0.01:
            val = row.get(col, "")
            p, i = None, 0
            for m in LOC_VALUE_RE.finditer(val):
                i += 1
                if i == pos and m.group(2) is not None:
                    p = float(m.group(2))
            return p
    return None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--accession", required=True)
    ap.add_argument("--search", nargs=3, action="append", required=True,
                    metavar=("NAME", "PSM_TSV", "PARAMS_TSV"))
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--flag-loc-prob", type=float, default=0.75,
                    help="flag (not filter) sites with localisation below this")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args(argv)

    _, trows = read_tsv(a.targets)
    targets = [r["gene_symbol"] for r in trows]
    proteins = read_fasta(a.fasta)
    by_gene = defaultdict(list)
    for acc, (gene, seq) in proteins.items():
        if gene in targets:
            by_gene[gene].append((acc, seq))
    missing = [g for g in targets if g not in by_gene]
    if missing:
        die(f"target genes not in the FASTA: {missing}")

    counts = []
    psms_by_search = {}
    spectra = defaultdict(dict)  # spectrum -> {search: modified peptide}
    for name, psm_path, params_path in a.search:
        fields, rows = read_tsv(psm_path)
        miss = [c for c in REQUIRED if c not in fields]
        if miss:
            die(f"{psm_path}: missing columns {miss}")
        if not rows:
            die(f"{psm_path}: no PSMs")
        _, params = read_tsv(params_path)
        if {p["search"] for p in params} != {name} or {p["accession"] for p in params} != {a.accession}:
            die(f"{params_path} is not for {a.accession} {name}")
        psms_by_search[name] = (fields, rows, mod_lookup(params))
        for r in rows:
            spectra[r["Spectrum"]][name] = r["Modified Peptide"] or r["Peptide"]
        counts.append((name, "psms_in", len(rows)))
    if len(psms_by_search) != len(a.search):
        die("duplicate search names")

    sites = {}
    gene_stats = {g: defaultdict(lambda: [0, set()]) for g in targets}
    for name, (fields, rows, table) in psms_by_search.items():
        lcols = loc_columns(fields)
        if not lcols:
            print(f"{name}: no PTMProphet localisation columns found; localisation left blank")
        n_target = 0
        for r in rows:
            genes = {r["Gene"]} | {g.strip() for g in r["Mapped Genes"].split(",") if g.strip()}
            hit = [g for g in targets if g in genes]
            if not hit:
                continue
            n_target += 1
            shared = "yes" if len(genes - {""}) > 1 else "no"
            pep = r["Peptide"]
            other = {s: mp for s, mp in spectra[r["Spectrum"]].items() if s != name}
            conflict = any(mp != (r["Modified Peptide"] or pep) for mp in other.values())
            mods = parse_mods(r["Assigned Modifications"])
            for g in hit:
                st = gene_stats[g][name]
                st[0] += 1
                st[1].add(pep)
                for acc, seq in by_gene[g]:
                    start = seq.find(pep)
                    while start >= 0:
                        for pos, res, mass in mods:
                            if res == "C-term":
                                continue
                            p = len(pep) if pos == -1 else pos
                            aa = pep[p - 1]
                            named = name_mod(table, "N-term" if res == "N-term" else aa, mass)
                            if named is None:
                                continue
                            mname, report, _ = named
                            if report != "yes":
                                continue
                            key = (name, g, acc, start + p, aa, mname)
                            s = sites.setdefault(key, {"mass": mass, "psms": 0, "peps": set(),
                                                       "exp": None, "prob": None, "loc": None,
                                                       "shared": shared, "conflict": False})
                            s["psms"] += 1
                            s["peps"].add(r["Modified Peptide"] or pep)
                            e, pr = float(r["Expectation"]), float(r["Probability"])
                            s["exp"] = e if s["exp"] is None else min(s["exp"], e)
                            s["prob"] = pr if s["prob"] is None else max(s["prob"], pr)
                            lp = None if res == "N-term" else loc_prob(r, lcols, p, aa, mass)
                            if lp is not None:
                                s["loc"] = lp if s["loc"] is None else max(s["loc"], lp)
                            s["conflict"] = s["conflict"] or conflict
                            if shared == "yes":
                                s["shared"] = "yes"
                        start = seq.find(pep, start + 1)
        counts.append((name, "target_gene_psms", n_target))

    with open(out_path(a.outdir, "target_sites.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(SITE_COLS)
        for key in sorted(sites, key=lambda k: (k[1], k[2], k[3], k[0], k[5])):
            name, g, acc, pos, aa, mname = key
            s = sites[key]
            flags = []
            if mname in FLAGS:
                flags.append(FLAGS[mname])
            if s["loc"] is not None and s["loc"] < a.flag_loc_prob:
                flags.append(f"localisation below {a.flag_loc_prob}")
            if s["conflict"]:
                flags.append("a spectrum is assigned differently in another search")
            w.writerow([a.accession, name, g, acc, pos, aa, mname, f"{s['mass']:.4f}", s["psms"],
                        len(s["peps"]), ";".join(sorted(s["peps"])), f"{s['exp']:.3g}",
                        f"{s['prob']:.4f}", "" if s["loc"] is None else f"{s['loc']:.3f}",
                        s["shared"], "; ".join(flags)])
    counts.append(("all", "site_rows_out", len(sites)))

    names = [n for n, _, _ in a.search]
    with open(out_path(a.outdir, "target_gene_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "gene", "proteins_in_fasta"]
                   + [f"{n}_{c}" for n in names for c in ("psms", "peptides", "modified_sites")])
        for g in targets:
            row = [a.accession, g, ";".join(acc for acc, _ in by_gene[g])]
            for n in names:
                st = gene_stats[g][n]
                row += [st[0], len(st[1]), sum(1 for k in sites if k[0] == n and k[1] == g)]
            w.writerow(row)

    with open(out_path(a.outdir, "target_report_counts.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["search", "step", "count"])
        w.writerows(counts)
    for c in counts:
        print("\t".join(map(str, c)))


if __name__ == "__main__":
    main()
