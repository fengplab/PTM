"""Tests for step 2 scripts: make_fragpipe_workflow, check_fasta, target_report.

Synthetic data only. tests/data/fragpipe_workflows/TMT16-MS3.workflow is a
reduced stand-in for FragPipe's template with the same key and table formats.
"""
import csv
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(__file__)
ROOT = os.path.join(HERE, "..")
DATA = os.path.join(HERE, "data")
sys.path.insert(0, os.path.join(ROOT, "bin"))
import check_fasta as cf  # noqa: E402
import make_fragpipe_workflow as mfw  # noqa: E402
import target_report as tr  # noqa: E402

MODS = os.path.join(ROOT, "conf", "search_mods.tsv")
TARGETS = os.path.join(ROOT, "assets", "target_genes.tsv")
TEMPLATES = os.path.join(DATA, "fragpipe_workflows")
FASTA = os.path.join(DATA, "stub_search.fasta")
ACQ_COLS = ["accession", "n_raw", "instrument_models", "ms2_analyzer", "ms2_activation",
            "n_files_with_ms3", "n_files_sps_ms3", "heterogeneous"]
SET_COLS = ["accession", "label", "alkylation", "enzyme", "template", "source"]
TMTPRO = 304.207146


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return str(path)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def props(path):
    out = {}
    for line in open(path).read().split("\n"):
        if line and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            out[k] = v
    return out


@pytest.fixture
def ds(tmp_path):
    """Settings, acquisition and two RAW paths for one ion-trap TMTpro dataset."""
    acq = {"accession": "PXD000001", "n_raw": "2", "instrument_models": "Lumos(2)",
           "ms2_analyzer": "ITMS(2)", "ms2_activation": "CID(2)", "n_files_with_ms3": "2",
           "n_files_sps_ms3": "0", "heterogeneous": "no"}
    st = {"accession": "PXD000001", "label": "TMTpro", "alkylation": "carbamidomethyl",
          "enzyme": "trypsin", "template": "TMT16-MS3", "source": "test"}
    return {"tmp": tmp_path, "acq": acq, "set": st}


def run_mfw(ds, search="phospho", **over):
    tmp = ds["tmp"]
    acq = write_tsv(tmp / "acq.tsv", ACQ_COLS, [ds["acq"]])
    st = write_tsv(tmp / "set.tsv", SET_COLS, [ds["set"]])
    out = tmp / f"out_{search}"
    out.mkdir(exist_ok=True)
    args = ["--template-dir", over.get("templates", TEMPLATES), "--mods", over.get("mods", MODS),
            "--search", search, "--settings", st, "--acquisition", acq,
            "--accession", "PXD000001", "--fasta", "/db/x:y=z.fasta",
            "--missed-cleavages", "3", "--max-mods", "5", "--max-combinations", "5000",
            "--db-slices", "1", "--outdir", str(out), "raw/b.raw", "raw/a.raw"]
    mfw.main(args)
    return out


def var_mods(p):
    return [e.strip().split(",") for e in p["msfragger.table.var-mods"].split(";")]


# ---------------- make_fragpipe_workflow ----------------

def test_phospho_masses_and_slots(ds):
    out = run_mfw(ds, "phospho")
    p = props(out / "fragpipe.workflow")
    vm = var_mods(p)
    assert len(vm) == mfw.VAR_SLOTS
    on = {(r, float(m)) for m, r, en, _ in vm if en == "true"}
    assert ("K", round(TMTPRO, 6)) in on and ("n^", round(TMTPRO, 6)) in on
    assert ("STYHDEKR", 212.00859) in on
    # C carries fixed carbamidomethyl, so phosphoribose on C is entered relative to it
    assert ("C", round(212.00859 - 57.021464, 6)) in on
    assert ("K", round(114.042927 + TMTPRO, 6)) in on      # GG + TMTpro
    assert ("K", 114.042927) in on                          # unlabelled GG
    assert not any(r == "S" and abs(m - 541.0611) < 0.01 for r, m in on)  # no ADP-ribose


def test_fixed_mods_and_settings(ds):
    p = props(run_mfw(ds, "common") / "fragpipe.workflow")
    fixed = {e.split(",")[1]: float(e.split(",")[0]) for e in p["msfragger.table.fix-mods"].split("; ")}
    assert fixed["K (lysine)"] == 0.0           # TMT on K is variable
    assert fixed["N-Term Peptide"] == 0.0
    assert fixed["C (cysteine)"] == pytest.approx(57.021464)
    assert p["msfragger.fragment_mass_tolerance"] == "0.6"
    assert p["msfragger.fragment_mass_units"] == "0"
    assert p["msfragger.allowed_missed_cleavage_1"] == "3"
    assert p["msfragger.max_variable_mods_per_peptide"] == "5"
    assert p["ionquant.run-ionquant"] == "false"
    assert p["tmtintegrator.run-tmtintegrator"] == "false"
    assert p["saintexpress.run-saint-express"] == "false"
    assert p["ptmprophet.run-ptmprophet"] == "true"
    assert p["ptmprophet.override-defaults"] == "true"
    assert "DALTONTOL\\=0.6" in p["ptmprophet.cmdline"]
    assert p["database.db-path"] == "/db/x\\:y\\=z.fasta"  # properties escaping
    names = {r["name"] for r in read_tsv(run_mfw(ds, "common") / "search_params.tsv")}
    assert "Trimethyl" in names and "Methyl_TMT" in names
    me = [r for r in var_mods(p) if r[2] == "true" and r[1] == "R"]
    assert [float(m[0]) for m in me] == [14.01565]   # no trimethyl on R


def test_orbitrap_ms2_uses_ppm(ds):
    ds["acq"]["ms2_analyzer"] = "FTMS(2)"
    p = props(run_mfw(ds) / "fragpipe.workflow")
    assert (p["msfragger.fragment_mass_tolerance"], p["msfragger.fragment_mass_units"]) == ("20", "1")
    assert "FRAGPPMTOL\\=20" in p["ptmprophet.cmdline"]


def test_manifest_sorted_and_unresolved(ds, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    out = run_mfw(ds)
    lines = (out / "fragpipe.manifest").read_text().splitlines()
    assert [ln.split("\t")[0] for ln in lines] == [str(tmp_path / "raw/a.raw"), str(tmp_path / "raw/b.raw")]
    assert all(ln.endswith("\t\t\tDDA") for ln in lines)


@pytest.mark.parametrize("field,value,msg", [
    ("heterogeneous", "yes", "heterogeneous"),
    ("ms2_analyzer", "ITMS(1); FTMS(1)", "unsupported MS2 analyser"),
    ("n_raw", "3", "3 RAW files in step 1"),
])
def test_acquisition_errors(ds, field, value, msg):
    ds["acq"][field] = value
    with pytest.raises(SystemExit, match=msg):
        run_mfw(ds)


def test_label_must_match_template(ds):
    ds["set"]["label"] = "TMT"
    with pytest.raises(SystemExit, match="does not match label"):
        run_mfw(ds)


def test_unknown_setting_rejected(ds):
    ds["set"]["alkylation"] = "iodoacetamide"
    with pytest.raises(SystemExit, match="alkylation"):
        run_mfw(ds)


def test_template_key_must_exist(ds, tmp_path):
    tdir = tmp_path / "tpl"
    tdir.mkdir()
    text = open(os.path.join(TEMPLATES, "TMT16-MS3.workflow")).read()
    (tdir / "TMT16-MS3.workflow").write_text(
        "\n".join(ln for ln in text.splitlines() if not ln.startswith("ptmprophet.override")))
    with pytest.raises(SystemExit, match="ptmprophet.override-defaults"):
        run_mfw(ds, templates=str(tdir))


def test_unlabelled_drops_label_rows():
    rows = read_tsv(MODS)
    mods = mfw.build_mods(rows, "phospho", "none", {"C": 57.021464})
    assert not any(m[2] == round(TMTPRO, 6) for m in mods)
    gg = [m for m in mods if m[1] == "K" and abs(m[2] - 114.042927) < 1e-6]
    assert len(gg) == 1 and gg[0][0] == "GlyGly_TMT"  # becomes plain GG once, not twice


def test_too_many_mods(tmp_path, ds):
    rows = read_tsv(MODS)
    extra = [dict(rows[0], name=f"X{i}", residues="W", mass=str(1 + i)) for i in range(10)]
    mods = write_tsv(tmp_path / "m.tsv", list(rows[0]), rows + extra)
    with pytest.raises(SystemExit, match="FragPipe allows 16"):
        run_mfw(ds, "common", mods=mods)


# ---------------- check_fasta ----------------

def uniprot_row(path, release="2026_04", n="22"):
    return write_tsv(path, ["proteome", "reviewed_only", "uniprot_release", "uniprot_entries", "query"],
                     [{"proteome": "UP0", "reviewed_only": "yes", "uniprot_release": release,
                       "uniprot_entries": n, "query": "q"}])


def run_check(tmp_path, before, after, targets=TARGETS, fasta=FASTA):
    out = tmp_path / "info.tsv"
    cf.main(["check", "--fasta", fasta, "--fasta-name", "x.fasta", "--before", before,
             "--after", after, "--targets", targets, "--downloaded-utc", "t",
             "--philosopher", "v", "--out", str(out)])
    return read_tsv(out)[0]


def test_check_fasta_counts(tmp_path):
    # 23 target entries (22 genes + OTHER), 1 contaminant, 24 decoys
    b = uniprot_row(tmp_path / "b.tsv", n="23")
    info = run_check(tmp_path, b, b)
    assert (info["n_target"], info["n_contaminant"], info["n_decoy"]) == ("23", "1", "24")
    assert info["uniprot_release"] == "2026_04"


def test_check_fasta_count_mismatch(tmp_path):
    b = uniprot_row(tmp_path / "b.tsv", n="20400")
    with pytest.raises(SystemExit, match="UniProt reports 20400"):
        run_check(tmp_path, b, b)


def test_check_fasta_release_change(tmp_path):
    with pytest.raises(SystemExit, match="changed during the download"):
        run_check(tmp_path, uniprot_row(tmp_path / "b.tsv", n="23"),
                  uniprot_row(tmp_path / "a.tsv", release="2027_01", n="23"))


def test_check_fasta_missing_gene(tmp_path):
    t = write_tsv(tmp_path / "t.tsv", ["gene_symbol", "group"], [{"gene_symbol": "NOTAGENE", "group": "x"}])
    b = uniprot_row(tmp_path / "b.tsv", n="23")
    with pytest.raises(SystemExit, match="NOTAGENE"):
        run_check(tmp_path, b, b, targets=t)


# ---------------- target_report ----------------

@pytest.fixture
def report(tmp_path):
    acq = write_tsv(tmp_path / "acq.tsv", ACQ_COLS, [{
        "accession": "PXD999999", "n_raw": "2", "instrument_models": "x", "ms2_analyzer": "FTMS(2)",
        "ms2_activation": "HCD(2)", "n_files_with_ms3": "0", "n_files_sps_ms3": "0", "heterogeneous": "no"}])
    params = {}
    for s in ("common", "phospho"):
        out = tmp_path / s
        out.mkdir()
        mfw.main(["--template-dir", TEMPLATES, "--mods", MODS, "--search", s,
                  "--settings", os.path.join(DATA, "stub_search_settings.tsv"), "--acquisition", acq,
                  "--accession", "PXD999999", "--fasta", "/x.fasta", "--missed-cleavages", "3",
                  "--max-mods", "5", "--max-combinations", "5000", "--db-slices", "1",
                  "--outdir", str(out), "a.raw", "b.raw"])
        params[s] = str(out / "search_params.tsv")
    return tmp_path, params


def run_report(tmp_path, params, common=None, phospho=None):
    out = tmp_path / "rep"
    out.mkdir(exist_ok=True)
    tr.main(["--accession", "PXD999999",
             "--search", "common", common or os.path.join(DATA, "stub_psm_common.tsv"), params["common"],
             "--search", "phospho", phospho or os.path.join(DATA, "stub_psm_phospho.tsv"), params["phospho"],
             "--fasta", FASTA, "--targets", TARGETS, "--outdir", str(out)])
    return out


def test_report_sites(report):
    tmp, params = report
    out = run_report(tmp, params)
    sites = read_tsv(out / "target_sites.tsv")
    key = {(r["search"], r["gene"], r["protein_position"], r["residue"], r["modification"]) for r in sites}
    assert ("common", "HPRT1", "1", "M", "Acetyl_protein_N-term") in key
    assert ("common", "HPRT1", "6", "K", "Acetyl") in key
    assert ("phospho", "APRT", "31", "S", "Phosphoribosyl") in key
    assert ("phospho", "UMPS", "35", "C", "Phosphoribosyl") in key  # entered relative to carbamidomethyl
    assert ("phospho", "UMPS", "36", "K", "GlyGly_TMT") in key
    # labels, oxidation and fixed carbamidomethyl are not sites
    assert not any(r["modification"] in ("TMT_K", "TMT_N-term", "Oxidation") for r in sites)
    ph = next(r for r in sites if r["modification"] == "Phospho")
    assert ph["max_localization_prob"] == "0.200"
    assert "localisation below 0.75" in ph["flags"]
    assert "assigned differently" in ph["flags"]
    deam = next(r for r in sites if r["modification"] == "Deamidation")
    assert deam["shared_with_other_genes"] == "yes"
    genes = {r["gene"]: r for r in read_tsv(out / "target_gene_summary.tsv")}
    assert len(genes) == 22
    assert genes["NAMPT"]["common_psms"] == "2" and genes["QPRT"]["common_psms"] == "0"
    counts = {(r["search"], r["step"]): r["count"] for r in read_tsv(out / "target_report_counts.tsv")}
    assert counts[("common", "psms_in")] == "4" and counts[("all", "site_rows_out")] == str(len(sites))


def test_report_unknown_mass(report):
    tmp, params = report
    rows = read_tsv(os.path.join(DATA, "stub_psm_common.tsv"))
    rows[1]["Assigned Modifications"] = "4Q(3.0000)"
    bad = write_tsv(tmp / "bad.tsv", list(rows[0]), rows)
    with pytest.raises(SystemExit, match="not one of the searched"):
        run_report(tmp, params, common=bad)


def test_report_empty_psm(report):
    tmp, params = report
    rows = read_tsv(os.path.join(DATA, "stub_psm_common.tsv"))
    empty = write_tsv(tmp / "empty.tsv", list(rows[0]), [])
    with pytest.raises(SystemExit, match="no PSMs"):
        run_report(tmp, params, common=empty)


def test_report_missing_column(report):
    tmp, params = report
    rows = read_tsv(os.path.join(DATA, "stub_psm_common.tsv"))
    cols = [c for c in rows[0] if c != "Mapped Genes"]
    bad = write_tsv(tmp / "bad.tsv", cols, [{c: r[c] for c in cols} for r in rows])
    with pytest.raises(SystemExit, match="Mapped Genes"):
        run_report(tmp, params, common=bad)


def test_report_params_must_match(report):
    tmp, params = report
    shutil.copy(params["phospho"], tmp / "swap.tsv")
    with pytest.raises(SystemExit, match="is not for"):
        tr.main(["--accession", "PXD999999",
                 "--search", "common", os.path.join(DATA, "stub_psm_common.tsv"), str(tmp / "swap.tsv"),
                 "--fasta", FASTA, "--targets", TARGETS, "--outdir", str(tmp)])


def test_report_refuses_to_write_through_link(report, tmp_path):
    tmp, params = report
    out = tmp / "rep"
    out.mkdir(exist_ok=True)
    keep = tmp_path / "keep.tsv"
    keep.write_text("gene_symbol\tgroup\nNAMPT\tx\n")
    os.symlink(keep, out / "target_gene_summary.tsv")
    with pytest.raises(SystemExit, match="is a link"):
        run_report(tmp, params)
    assert keep.read_text().startswith("gene_symbol")
