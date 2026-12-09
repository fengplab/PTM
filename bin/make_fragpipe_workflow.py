#!/usr/bin/env python3
"""Write a FragPipe workflow and manifest for one dataset and one search.

Starts from a FragPipe built-in template (the copy shipped in the FragPipe
container, so it always matches the FragPipe version that runs it) and sets
only what this project decides:

- variable and fixed modifications, from conf/search_mods.tsv;
- isobaric label and alkylation, from assets/search_settings.tsv;
- fragment tolerance, from the MS2 analyser measured in step 1
  (dataset_acquisition.tsv): ion trap 0.6 Da, Orbitrap 20 ppm;
- missed cleavages and variable-mod limits, from pipeline parameters;
- no quantification (IonQuant, TMT-Integrator and SAINTexpress off);
- PTMProphet localisation on, with the searched modifications.

Masses in search_mods.tsv are total shifts from the unmodified residue.
MSFragger adds a variable mod on top of any fixed mod on the same residue,
so a residue's fixed mass is subtracted here (e.g. phosphoribose on
carbamidomethyl-C is entered as 212.00859 - 57.02146 = 154.98713).

Every template key this script sets must already exist in the template
(database.db-path excepted), so a changed template fails loudly.

Standard library only (runs with the FragPipe container's Python 3.11).
"""
import argparse
import csv
import os
import re
import sys
from pathlib import Path

TAG_MASS = {"TMT": 229.162932, "TMTpro": 304.207146, "none": 0.0}
ALKYLATION_MASS = {"carbamidomethyl": 57.021464, "none": 0.0}
TEMPLATE_ENZYME = {"trypsin": "stricttrypsin"}
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
TERMINI = {"[^", "]^", "n^", "c^"}
FIXED_NAME = {  # FragPipe fix-mods table row names for each residue
    "G": "G (glycine)", "A": "A (alanine)", "S": "S (serine)", "P": "P (proline)",
    "V": "V (valine)", "T": "T (threonine)", "C": "C (cysteine)", "L": "L (leucine)",
    "I": "I (isoleucine)", "N": "N (asparagine)", "D": "D (aspartic acid)",
    "Q": "Q (glutamine)", "K": "K (lysine)", "E": "E (glutamic acid)",
    "M": "M (methionine)", "H": "H (histidine)", "F": "F (phenylalanine)",
    "R": "R (arginine)", "Y": "Y (tyrosine)", "W": "W (tryptophan)",
}
VAR_SLOTS = 16  # rows in FragPipe's variable-mod table
FRAGMENT_TOL = {"ITMS": ("0.6", "0"), "FTMS": ("20", "1")}  # value, units (0 Da, 1 ppm)
ANALYZER_RE = re.compile(r"^(ITMS|FTMS)\(\d+\)$")


def die(msg):
    sys.exit(f"make_fragpipe_workflow: {msg}")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def one_row(rows, key, value, what):
    hits = [r for r in rows if r.get(key) == value]
    if len(hits) != 1:
        die(f"{what}: expected exactly one row with {key}={value}, found {len(hits)}")
    return hits[0]


def fmt(x):
    """Mass as FragPipe writes it: up to 6 decimals, no trailing zeros."""
    s = f"{x:.6f}".rstrip("0")
    return s + "0" if s.endswith(".") else s


def escape(value):
    """Java properties escaping as FragPipe writes it."""
    return value.replace("\\", "\\\\").replace("=", "\\=").replace(":", "\\:")


def read_template(path):
    lines = Path(path).read_text().replace("\r\n", "\n").split("\n")
    keys = {}
    for i, line in enumerate(lines):
        if line and not line.startswith("#") and "=" in line:
            keys[line.split("=", 1)[0]] = i
    return lines, keys


def raw_value(lines, keys, key):
    if key not in keys:
        die(f"template has no key '{key}'")
    return lines[keys[key]].split("=", 1)[1]


def residue_tokens(residues):
    if residues in TERMINI:
        return [residues]
    bad = set(residues) - AMINO_ACIDS
    if not residues or bad:
        die(f"unsupported residue string '{residues}'")
    return list(residues)


def build_mods(mod_rows, search, label, fixed):
    """Return [(name, residues, mass, max, report)] for the variable-mod table."""
    tag = TAG_MASS[label]
    labelled = label != "none"
    rows = [r for r in mod_rows if r["search"] == search]
    if not rows:
        die(f"no modifications for search '{search}'")
    out, seen = [], set()
    for r in rows:
        if r["labelled_only"] == "yes" and not labelled:
            continue
        total = float(r["mass"]) + (tag if r["add_tag"] == "yes" else 0.0)
        if total == 0.0:
            continue
        # Split residues by the fixed mass already on them (see module docstring).
        groups = {}
        for tok in residue_tokens(r["residues"]):
            groups.setdefault(fixed.get(tok, 0.0), []).append(tok)
        for offset, toks in sorted(groups.items()):
            mass = round(total - offset, 6)
            res = "".join(toks)
            if (res, mass) in seen:
                continue
            seen.add((res, mass))
            out.append((r["name"], res, mass, int(r["max_per_peptide"]), r["report"]))
    if len(out) > VAR_SLOTS:
        die(f"{len(out)} variable modifications; FragPipe allows {VAR_SLOTS}")
    return out


def fixed_table(template_value, alkylation):
    """Reset the label/K/N-term fixed mods; set C from the alkylation."""
    entries = [e.strip() for e in template_value.split(";")]
    out, fixed = [], {}
    names = {v: k for k, v in FIXED_NAME.items()}
    for e in entries:
        mass, name, enabled, pos = e.split(",")
        mass = 0.0
        if name == "C (cysteine)":
            mass = ALKYLATION_MASS[alkylation]
        if name in names and mass:
            fixed[names[name]] = mass
        out.append(f"{fmt(mass) if mass else '0.0'},{name},{enabled},{pos}")
    if "C (cysteine)" not in [e.split(",")[1] for e in entries]:
        die("template fix-mods table has no cysteine row")
    return "; ".join(out), fixed


def template_tag(template_value):
    for e in template_value.split(";"):
        mass, res, enabled, _ = e.strip().split(",")
        if res == "n^" and enabled == "true":
            return float(mass)
    return 0.0


def ptmprophet_cmd(mods, analyzer):
    by_mass = {}
    for _name, res, mass, _mx, _rep in mods:
        if res in TERMINI:
            continue
        by_mass.setdefault(mass, "")
        by_mass[mass] += res
    spec = ",".join(f"{res}:{fmt(m)}" for m, res in sorted(by_mass.items()))
    tol = "DALTONTOL=0.6" if analyzer == "ITMS" else "FRAGPPMTOL=20"
    return f"NOSTACK KEEPOLD STATIC {tol} EM=1 NIONS=b {spec} MINPROB=0.5"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--template-dir", required=True, help="FragPipe workflows/ directory")
    ap.add_argument("--mods", required=True, help="conf/search_mods.tsv")
    ap.add_argument("--search", required=True)
    ap.add_argument("--settings", required=True, help="assets/search_settings.tsv")
    ap.add_argument("--acquisition", required=True, help="step 1 dataset_acquisition.tsv")
    ap.add_argument("--accession", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--missed-cleavages", type=int, required=True)
    ap.add_argument("--max-mods", type=int, required=True)
    ap.add_argument("--max-combinations", type=int, required=True)
    ap.add_argument("--db-slices", type=int, required=True)
    ap.add_argument("--outdir", default=".")
    ap.add_argument("raw", nargs="+", help="RAW files of this dataset")
    a = ap.parse_args(argv)

    if not 0 <= a.missed_cleavages <= 5:
        die("--missed-cleavages must be 0-5 (MSFragger limit)")
    if a.max_mods < 1 or a.max_combinations < 1 or a.db_slices < 1:
        die("--max-mods, --max-combinations and --db-slices must be >= 1")

    s = one_row(read_tsv(a.settings), "accession", a.accession, a.settings)
    for col, allowed in (("label", TAG_MASS), ("alkylation", ALKYLATION_MASS),
                         ("enzyme", TEMPLATE_ENZYME)):
        if s[col] not in allowed:
            die(f"{a.accession}: {col} '{s[col]}' not one of {sorted(allowed)}")
    if not re.fullmatch(r"[A-Za-z0-9_-]+", s["template"]):
        die(f"bad template name '{s['template']}'")

    acq = one_row(read_tsv(a.acquisition), "accession", a.accession, a.acquisition)
    if acq["heterogeneous"] != "no":
        die(f"{a.accession}: acquisition is heterogeneous; split the dataset first")
    m = ANALYZER_RE.match(acq["ms2_analyzer"])
    if not m:
        die(f"{a.accession}: unsupported MS2 analyser '{acq['ms2_analyzer']}'")
    analyzer = m.group(1)
    if int(acq["n_raw"]) != len(a.raw):
        die(f"{a.accession}: {acq['n_raw']} RAW files in step 1 but {len(a.raw)} given")

    tpl = Path(a.template_dir) / f"{s['template']}.workflow"
    if not tpl.is_file():
        die(f"template not found: {tpl}")
    lines, keys = read_template(tpl)

    if raw_value(lines, keys, "msfragger.search_enzyme_name_1") != TEMPLATE_ENZYME[s["enzyme"]]:
        die(f"template {s['template']} enzyme is not {TEMPLATE_ENZYME[s['enzyme']]}")
    ttag = template_tag(raw_value(lines, keys, "msfragger.table.var-mods"))
    if abs(ttag - TAG_MASS[s["label"]]) > 0.001:
        die(f"template {s['template']} N-term tag {ttag} does not match label {s['label']}")

    fix_value, fixed = fixed_table(raw_value(lines, keys, "msfragger.table.fix-mods"),
                                   s["alkylation"])
    mods = build_mods(read_tsv(a.mods), a.search, s["label"], fixed)
    var_entries = [f"{fmt(mass)},{res},true,{mx}" for _n, res, mass, mx, _r in mods]
    var_entries += [f"0.0,site_{i:02d},false,1" for i in range(len(var_entries) + 1, VAR_SLOTS + 1)]
    frag_tol, frag_units = FRAGMENT_TOL[analyzer]

    settings = {
        "msfragger.table.fix-mods": fix_value,
        "msfragger.table.var-mods": "; ".join(var_entries),
        "msfragger.max_variable_mods_per_peptide": str(a.max_mods),
        "msfragger.max_variable_mods_combinations": str(a.max_combinations),
        "msfragger.allowed_missed_cleavage_1": str(a.missed_cleavages),
        "msfragger.fragment_mass_tolerance": frag_tol,
        "msfragger.fragment_mass_units": frag_units,
        "msfragger.misc.slice-db": str(a.db_slices),
        "ionquant.run-ionquant": "false",
        "tmtintegrator.run-tmtintegrator": "false",
        "saintexpress.run-saint-express": "false",
        "ptmprophet.run-ptmprophet": "true",
        # Without override FragPipe writes its own PTMProphet command with a
        # 10 ppm fragment tolerance, which is wrong for ion-trap MS2.
        "ptmprophet.override-defaults": "true",
        "ptmprophet.cmdline": ptmprophet_cmd(mods, analyzer),
    }
    for key, value in settings.items():
        raw_value(lines, keys, key)  # must exist in the template
        lines[keys[key]] = f"{key}={escape(value)}"
    db_line = f"database.db-path={escape(a.fasta)}"
    if "database.db-path" in keys:
        lines[keys["database.db-path"]] = db_line
    else:
        lines.append(db_line)
    lines[0] = f"# Workflow: {s['template']} adapted by make_fragpipe_workflow.py ({a.accession}, {a.search})"

    out = Path(a.outdir)
    (out / "fragpipe.workflow").write_text("\n".join(lines).rstrip("\n") + "\n")
    # Manifest columns: path, experiment, bioreplicate, data type. One combined
    # experiment per dataset (no quantification), so experiment is left blank.
    # Paths are not resolved: MSFragger writes its caches next to each RAW file,
    # which must be this task's staged link, not the download task's directory.
    names = [Path(r).name for r in a.raw]
    if len(set(names)) != len(names):
        die("duplicate RAW file names")
    (out / "fragpipe.manifest").write_text(
        "".join(f"{os.path.abspath(r)}\t\t\tDDA\n" for r in sorted(a.raw)))
    with open(out / "search_params.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["accession", "search", "template", "label", "tag_mass", "alkylation",
                    "ms2_analyzer", "fragment_tolerance", "missed_cleavages",
                    "max_mods", "name", "residues", "mass_entered", "max_per_peptide", "report"])
        for name, res, mass, mx, rep in mods:
            w.writerow([a.accession, a.search, s["template"], s["label"],
                        fmt(TAG_MASS[s["label"]]), s["alkylation"], analyzer,
                        f"{frag_tol} {'Da' if frag_units == '0' else 'ppm'}",
                        a.missed_cleavages, a.max_mods, name, res, fmt(mass), mx, rep])
    print(f"{a.accession} {a.search}: {len(mods)} variable mods, {len(a.raw)} RAW files, "
          f"fragment tolerance {frag_tol} {'Da' if frag_units == '0' else 'ppm'} ({analyzer})")


if __name__ == "__main__":
    main()
