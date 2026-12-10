"""HAGR GenAge / CellAge / AnAge on SYNTHETIC data (TEST_ genes and species, GenAge IDs
9000+, PubMed IDs 90000000+, ChEMBL ids CHEMBL_TEST*)."""

from __future__ import annotations

import json

import duckdb
import pandas as pd
import pytest
from conftest import FakeResponse, make_snapshot, row, zip_bytes

from longevity_lab import ageing_genes as G
from longevity_lab import cli, config
from longevity_lab.build import build
from longevity_lab.provenance import SnapshotWriter, write_jsonl
from longevity_lab.sources import alliance, hagr
from longevity_lab.sources.http import Client


def release(db: str, build_no: int, counts: str) -> bytes:
    return (f"<html><body><h1>{db} Build {build_no}: Release Notes</h1><p>Release date: "
            f"August 28, 2023</p><ul>{counts}</ul></body></html>").encode()


CSV = {
    "genage_human": "GenAge ID,symbol,name,entrez gene id,uniprot,why\r\n"
                    "9001,TESTG1,TEST gene one,99001,TESTG1_HUMAN,\"human,functional\"\r\n"
                    "9002,TESTG2,TEST gene two,99002,TESTG2_HUMAN,putative\r\n",
    "genage_models": "GenAge ID,symbol,name,organism,entrez gene id,"
                     "avg lifespan change (max obsv),lifespan effect,longevity influence\r\n"
                     "9101,test-1,TEST worm gene,Caenorhabditis elegans,99101,30,increase,"
                     "Pro-Longevity\r\n"
                     "9102,Test2,TEST mouse gene,Mus musculus,99102,,decrease,Anti-Longevity\r\n",
    "anage": "\t".join(hagr.COLUMNS["anage"]) + "\r\n"
             + "\t".join(["90001", "Animalia", "Nematoda", "Chromadorea", "Rhabditida",
                          "Rhabditidae", "Testus", "vermis", "TEST worm", "3", "3", "", "", "",
                          "", "", "", "", "", "", "0.16", "", "captivity", "large",
                          "acceptable", "", "", "", "", "", "90000001"]) + "\r\n"
             + "\t".join(["90002", "Animalia", "Chordata", "Mammalia", "Rodentia", "Muridae",
                          "Testomys", "musculus", "TEST mouse", "42", "", "", "", "", "", "",
                          "", "", "25", "", "about 4", "", "captivity", "large", "high", "",
                          "", "", "", "", "90000002"]) + "\r\n",
    "cellage": "Entrez ID\tGene symbol\tGene name\tCancer Cell\tType of senescence\t"
               "Senescence Effect\tReference\r\n"
               "99001\tTESTG1\tTEST gene one\tNo\tReplicative\tInduces\t90000003\r\n"
               "99001\tTESTG1\tTEST gene one\tYes\tStress-induced\tInduces\t90000004\r\n"
               "99003\tTESTG3\tTEST gene three\tNo\tOncogene-induced\tInhibits\t90000005\r\n",
}
MEMBER = {"genage_human": "genage_human.csv", "genage_models": "genage_models.csv",
          "anage": "anage_data.txt", "cellage": "cellage3.tsv"}
RELEASE = {
    "genage_human": release("GenAge", 21, "<li>Number of human genes: 2</li>"),
    "genage_models": release("GenAge", 21, "<li>Number of genes in model organisms: 2</li>"),
    "anage": release("AnAge", 15, "<li>Number of entries: 3</li>"),
    "cellage": release("CellAge", 3, "<li>Number of genes from expression changes: 1</li>"),
}


def zips(**override) -> dict[str, bytes]:
    out = {}
    for key, spec in hagr.DATASETS.items():
        members = {MEMBER[key]: CSV[key].encode(), "release.html": RELEASE[key],
                   "other.exe": b"MZ not extracted"}
        members.update(override.get(key, {}))
        out[spec["url"]] = zip_bytes(members)
    return out


class Session:
    def __init__(self, routes):
        self.routes, self.calls, self.headers = routes, [], {}

    def get(self, url, params=None, timeout=None):
        self.calls.append(url)
        return FakeResponse(self.routes[url], headers={"Content-Type": "application/zip"})


def fetch(root, **override):
    session = Session(zips(**override))
    snap = hagr.fetch(root, Client(session=session, delay=0, backoff=0))
    return snap, session


def make_chembl(root):
    """A ChEMBL snapshot with one human and one rat target (targets.jsonl only)."""
    body = {"targets": [
        {"target_chembl_id": "CHEMBL_TEST1", "organism": "Homo sapiens", "target_components": [
            {"accession": "PTEST1", "target_component_synonyms": [
                {"component_synonym": "TESTG1", "syn_type": "GENE_SYMBOL"},
                {"component_synonym": "TEST gene one", "syn_type": "UNIPROT"}]}]},
        {"target_chembl_id": "CHEMBL_TEST2", "organism": "Rattus norvegicus",
         "target_components": [{"accession": "PTEST2", "target_component_synonyms": [
             {"component_synonym": "TESTG2", "syn_type": "GENE_SYMBOL"}]}]}]}
    with SnapshotWriter(root) as snap:
        write_jsonl(snap.dir / "targets.jsonl", [{"status": 200, "body": json.dumps(body)}])
        return snap.finish({"source": "chembl"})


def test_parse_release():
    r = hagr.parse_release(RELEASE["genage_human"].decode())
    assert r == {"database": "GenAge", "build": 21, "release_date": "August 28, 2023",
                 "counts": {"human genes": 2}}


def test_extract_whitelist_only():
    data = zip_bytes({"genage_human.csv": b"x", "release.html": b"r", "../evil.csv": b"!"})
    assert set(hagr.extract(data, r"genage_human\.csv")) == {"genage_human.csv", "release.html"}
    with pytest.raises(hagr.FetchError):  # ambiguous member is refused, not guessed
        hagr.extract(zip_bytes({"cellage3.tsv": b"", "cellage4.tsv": b""}), r"cellage\d*\.tsv")


def test_fetch_and_read(tmp_path):
    snap, session = fetch(tmp_path)
    assert len(session.calls) == 4  # one request per official file, nothing else
    m = json.loads((snap / "manifest.json").read_text())
    assert m["license"] == hagr.LICENSE and "37933854" in m["citations"]["hagr"]
    assert m["datasets"]["cellage"]["member"] == "cellage3.tsv"
    assert m["datasets"]["anage"]["release"]["counts"] == {"entries": 3}
    assert not any(p.name.endswith("other.exe") for p in snap.iterdir())
    df = hagr.read_table(snap, m, "genage_human")
    assert list(df["source_row"]) == [2, 3] and df.loc[0, "why"] == "human,functional"
    assert hagr.read_table(snap, m, "anage").loc[0, "References"] == "90000001"


def test_clean_keeps_text_and_counts_non_numeric(tmp_path):
    snap, _ = fetch(tmp_path)
    m = json.loads((snap / "manifest.json").read_text())
    an, bad = G.clean("anage", hagr.read_table(snap, m, "anage"), "S")
    assert bad == 1  # "about 4" is not a number: NULL + reported, never guessed
    assert an["species_name"].tolist() == ["Testus vermis", "Testomys musculus"]
    assert an.loc[0, "max_longevity_yrs"] == 0.16 and pd.isna(an.loc[1, "max_longevity_yrs"])
    gm, _ = G.clean("genage_models", hagr.read_table(snap, m, "genage_models"), "S")
    assert gm["avg_lifespan_change_max_obsv_raw"].tolist()[0] == "30"  # kept as text


def test_target_genes(tmp_path):
    t = G.target_genes(make_chembl(tmp_path))
    assert set(map(tuple, t[["target_chembl_id", "gene_symbol"]].values)) == {
        ("CHEMBL_TEST1", "TESTG1"), ("CHEMBL_TEST2", "TESTG2")}
    assert G.target_genes(None).empty


def test_load_checks(lab_home):
    fetch(config.raw_dir(hagr.SOURCE))
    ch = make_chembl(config.raw_dir("chembl"))
    res = G.load([{"source": "chembl", "snapshot_id": ch.name}],
                 pd.Series(["Testus vermis", "testus Vermis", "TEST_absent species"]))
    c = {r.check_id: r for r in res.results}
    assert c["hagr.checksums"].passed and c["hagr.cellage.columns"].passed
    assert not c["hagr.anage.numeric"].passed and c["hagr.anage.numeric"].severity == "warning"
    assert "1 in GenAge human, 1 in CellAge" in c["hagr.target_genes"].message  # rat excluded
    sp = c["hagr.anage_species"]
    assert "1/2" in sp.message and "capitalisation" in sp.message
    assert c["hagr.genage_why"].passed
    assert len(res.tables["cellage"]) == 3 and res.snapshots[0]["source"] == "hagr"


def test_changed_header_is_an_error(lab_home):
    bad = CSV["genage_human"].replace("uniprot", "UniProt")
    fetch(config.raw_dir(hagr.SOURCE), genage_human={"genage_human.csv": bad.encode()})
    c = {r.check_id: r for r in G.load([]).results}
    assert not c["hagr.genage_human.columns"].passed
    assert c["hagr.genage_human.columns"].severity == "error"


def test_without_hagr_tables_are_empty(lab_home):
    res = G.load([])
    assert all(df.empty for df in res.tables.values()) and res.results[0].passed


def test_build_views_and_cli(lab_home, capsys):
    make_snapshot(lab_home, rows=[row(compound_name="TEST_Alpha", species="Testus vermis"),
                                  row(compound_name="TEST_Beta", species="TEST_absent")])
    fetch(config.raw_dir(hagr.SOURCE))
    build()
    con = duckdb.connect(str(config.db_path()), read_only=True)
    sp = con.execute("SELECT * FROM drugage_species_longevity ORDER BY species_spellings"
                     ).df().set_index("species_spellings")
    assert sp.loc["Testus vermis", "max_longevity_yrs"] == 0.16
    assert pd.isna(sp.loc["TEST_absent", "hagrid"])
    assert con.execute("SELECT count(*) FROM genage_human").fetchone()[0] == 2
    # no ChEMBL data -> the compound/gene view exists but is empty
    assert con.execute("SELECT count(*) FROM compound_ageing_genes").fetchone()[0] == 0
    con.close()
    assert cli.main(["genes"]) == 0
    assert "Testus vermis" in capsys.readouterr().out


# ---------------------------------------------------------------- Alliance orthology

ORTH_HEADER = ("#########\n#\n# Source: Alliance of Genome Resources (Alliance)\n"
               "# Orthology Filter: Stringent\n# Alliance Database Version: 9.0.0\n#\n#########\n")
ORTH_ROWS = [
    # human first (kept), the same pair reversed (dropped), human-human (dropped)
    ["HGNC:90001", "TESTG1", "NCBITaxon:9606", "Homo sapiens", "WB:TEST1", "test-1",
     "NCBITaxon:6239", "Caenorhabditis elegans", "A|B", "2", "9", "Yes_Adjusted", "Yes"],
    ["WB:TEST1", "test-1", "NCBITaxon:6239", "Caenorhabditis elegans", "HGNC:90001", "TESTG1",
     "NCBITaxon:9606", "Homo sapiens", "A|B", "2", "9", "Yes", "Yes_Adjusted"],
    ["HGNC:90001", "TESTG1", "NCBITaxon:9606", "Homo sapiens", "HGNC:90002", "TESTG2",
     "NCBITaxon:9606", "Homo sapiens", "A", "1", "9", "Yes", "Yes"],
]


def orth_gz(columns=None) -> bytes:
    import gzip

    lines = ["\t".join(columns or alliance.COLUMNS)] + ["\t".join(r) for r in ORTH_ROWS]
    return gzip.compress((ORTH_HEADER + "\n".join(lines) + "\n").encode())


def fetch_alliance(root, body=None):
    session = Session({alliance.URL: body or orth_gz()})
    return alliance.fetch(root, Client(session=session, delay=0, backoff=0))


def test_alliance_fetch_and_human_pairs(tmp_path):
    snap = fetch_alliance(tmp_path)
    m = json.loads((snap / "manifest.json").read_text())
    assert m["file_header"]["Orthology Filter"] == "Stringent"
    assert m["license"] == "CC BY 4.0" and "38552170" in m["citation"]
    d = alliance.read_human_pairs(snap)
    assert len(d) == 1 and d.loc[0, "ortholog_symbol"] == "test-1"
    assert d.loc[0, "source_row"] == 9  # 7 comment lines + header -> first data row is line 9
    assert d.loc[0, "is_best_score"] == "Yes_Adjusted"  # undocumented value kept verbatim
    assert d.loc[0, "algorithms_match"] == 2


def test_alliance_changed_header_is_an_error(lab_home):
    cols = [*alliance.COLUMNS[:-1], "IsBestReverse"]
    fetch_alliance(config.raw_dir(alliance.SOURCE), orth_gz(cols))
    c = {r.check_id: r for r in G.load([]).results}
    assert not c["alliance.columns"].passed and c["alliance.columns"].severity == "error"


def test_compound_model_ageing_genes_view(lab_home):
    """TEST_Alpha (tested in C. elegans) -> human TESTG1 -> worm test-1 (GenAge worm gene)."""
    make_snapshot(lab_home, rows=[row(compound_name="TEST_Alpha")])
    fetch(config.raw_dir(hagr.SOURCE))
    fetch_alliance(config.raw_dir(alliance.SOURCE))
    build()
    con = duckdb.connect(str(config.db_path()), read_only=True)
    assert con.execute("SELECT count(*) FROM human_orthologs").fetchone()[0] == 1
    # the view needs a ChEMBL mechanism; insert one synthetic chain into a copy in memory
    mem = duckdb.connect()
    for t in ("human_orthologs", "genage_models", "drugage"):
        mem.register("_d", con.execute(f"SELECT * FROM {t}").df())
        mem.execute(f"CREATE TABLE {t} AS SELECT * FROM _d")
        mem.unregister("_d")
    key = con.execute("SELECT compound_key FROM drugage").fetchone()[0]
    mem.execute("""CREATE TABLE compound_target_proteins AS SELECT ? AS compound_key,
                   'TEST alpha' AS pubchem_title, 'INHIBITOR' AS action_type,
                   'CHEMBL_TEST1' AS target_chembl_id, 'PTEST1' AS accession""", [key])
    mem.execute("""CREATE TABLE target_component_genes AS SELECT 'CHEMBL_TEST1' AS
                   target_chembl_id, 'PTEST1' AS accession, 'TESTG1' AS gene_symbol,
                   'Homo sapiens' AS target_organism""")
    mem.execute(f"CREATE VIEW v AS {G.VIEWS['compound_model_ageing_genes']}")
    r = mem.execute("SELECT * FROM v").df()
    assert len(r) == 1
    assert (r.loc[0, "ortholog_symbol"], r.loc[0, "longevity_influence"],
            r.loc[0, "n_drugage_records_in_species"]) == ("test-1", "Pro-Longevity", 1)
