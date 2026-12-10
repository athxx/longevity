"""ITP source, validation, build and reproduction logic on SYNTHETIC data.

The project page and the .xlsx files below are invented: compound names start with ``TEST_``,
mouse ids with ``TEST``, cohorts are C9998 / C9999 and PubMed IDs are 90000000+.
"""

from __future__ import annotations

import io

import pandas as pd
import pytest
from conftest import FakeResponse

from longevity_lab import config, lifespan, reproduce
from longevity_lab.provenance import list_snapshots, read_manifest
from longevity_lab.sources import itp
from longevity_lab.sources.http import Client
from longevity_lab.validate import has_errors, validate_itp

PAGE = """<html><body>
<a href="/getcurationfile?id=11&mode=download">
    &bull; Download ITP1 supplementary file, ITP_C9998_Lifespan.xlsx
</a>
&nbsp; &nbsp; <span class="gray7"></span><br>
<a href="/getcurationfile?id=12&mode=download">
    &bull; Download ITP1 supplementary file, ITP_C9999_Lifespan w error.xlsx
</a>
&nbsp; &nbsp; <span class="gray7">Deprecated file</span><br>
<a href="/getcurationfile?id=13&mode=download">
    &bull; Download ITP1 supplementary file, ITP_C9999_Lifespan.xlsx
</a>
&nbsp; &nbsp; <span class="gray7"></span><br>
<a href="/getcurationfile?id=14&mode=download">
    &bull; Download ITP1 supplementary file, C9999_pheno_bw.xlsx
</a>
<table>
<tr><td>Compound name and (abbreviation)</td><td>Year cohort</td><td>Dose</td>
    <td>Age at initiation</td><td>effect</td><td>Other</td><td>Ref#</td></tr>
<tr><td>TEST_alpha <nobr>(TA)</nobr></td><td><a href="/projects/ITP9998">C9998</a></td>
    <td>14 ppm</td><td>9 mo</td>
    <td><a href="https://mpd.jax.org/survival?cohort=C9998&compound=TA">View survival
    analysis</a><br><small>females p < 0.0001<br> males p = 0.2</small></td>
    <td>&bull; body weight</td><td>[1]</td></tr>
<tr><td>TEST_beta <nobr>(TB)</nobr></td><td>C9999</td><td>10 (lo) and 100 (hi) ppm</td>
    <td>12 mo</td><td></td><td></td><td>[1] [2]</td></tr>
</table>
References (chronological)
<p><span class="text13">1.</span> &nbsp; TEST Author A. A synthetic paper. TEST J. 2001.
  <nobr><a href="http://www.ncbi.nlm.nih.gov/pubmed/90000001">PubMed 90000001</a></nobr></p>
<p><span class="text13">2.</span> &nbsp; TEST Author B. Without PubMed. TEST J. 2002. </p>
</body></html>"""


def mice_rows(cohort: str, treated: str, n: int = 6) -> list[dict]:
    rows = []
    for i in range(n):
        for grp, base in (("Control", 800), (treated, 900)):
            rows.append({"population": "UM-HET3", "cohort": cohort, "site": "TJL",
                         "sex": "f" if i % 2 else "m", "id": f"TEST{grp[:2]}{i:03d}",
                         "group": grp, "dose": "0" if grp == "Control" else "14",
                         "age_initiation": None if grp == "Control" else "9",
                         "status": "removed" if i == 0 else "dead",
                         "dead": "0" if i == 0 else "1", "age": str(base + 10 * i)})
    return rows


def xlsx(rows: list[dict], rename: dict | None = None, sheet: str = "Data") -> bytes:
    buf = io.BytesIO()
    pd.DataFrame(rows).rename(columns=rename or {}).to_excel(buf, index=False, sheet_name=sheet)
    return buf.getvalue()


C9998 = xlsx(mice_rows("C9998", "TA"))
# second cohort uses the header variant of C2018-C2020 and an unnamed extra column
_rows = mice_rows("C9999", "TB_hi")
_rows[3]["note"] = "corrected (was 1)"
C9999 = xlsx(_rows, {"dose": "Rx(ppm)", "age_initiation": "age_initiation(mo)",
                     "age": "age(days)", "note": ""}, sheet="Sheet1")


class Session:
    def __init__(self, routes):
        self.routes, self.headers, self.calls = routes, {}, []

    def get(self, url, params=None, timeout=None):
        self.calls.append(url)
        return self.routes.get(url, FakeResponse(b"not found", status=404))


def routes(c9999: bytes = C9999) -> dict:
    f = f"{itp.BASE_URL}/getcurationfile?id={{}}&mode=download"
    return {itp.PROJECT_URL: FakeResponse(PAGE.encode(), headers={"Content-Type": "text/html"}),
            f.format(11): FakeResponse(C9998, headers={"Content-Length": str(len(C9998))}),
            f.format(13): FakeResponse(c9999)}


def client(r) -> Client:
    return Client(session=Session(r), delay=0, backoff=0)


def test_file_links_whitelist_and_deprecated():
    sel, skipped = itp.select_lifespan_files(itp.parse_file_links(PAGE))
    assert [s["name"] for s in sel] == ["ITP_C9998_Lifespan.xlsx", "ITP_C9999_Lifespan.xlsx"]
    assert sel[0]["url"].endswith("getcurationfile?id=11&mode=download")
    assert [(s["name"], s["page_note"]) for s in skipped] == [
        ("ITP_C9999_Lifespan w error.xlsx", "Deprecated file")]


def test_treatment_table_and_references():
    t = itp.parse_treatments(PAGE)
    assert t["group_code"].tolist() == ["TA", "TB"]
    assert t["compound_name"].tolist() == ["TEST_alpha", "TEST_beta"]
    assert t.loc[0, "mpd_lifespan_note"] == "females p < 0.0001 males p = 0.2"  # bare "<" kept
    assert t.loc[1, "dose_text"] == "10 (lo) and 100 (hi) ppm"
    assert t.loc[1, "ref_numbers"] == "1,2"
    r = itp.parse_references(PAGE)
    assert r["pubmed_id"].tolist()[0] == 90000001 and pd.isna(r["pubmed_id"].tolist()[1])
    assert r.loc[0, "citation"].startswith("TEST Author A.")


def test_fetch_writes_snapshot_with_manifest(tmp_path):
    snap = itp.fetch(tmp_path, client=client(routes()))
    m = read_manifest(snap)
    assert {f["name"] for f in m["files"]} == {itp.PAGE_NAME, "ITP_C9998_Lifespan.xlsx",
                                               "ITP_C9999_Lifespan.xlsx"}
    assert m["lifespan_files"][0]["mpd_file_id"] == 11
    assert m["lifespan_files"][0]["http"]["Content-Length"] == str(len(C9998))
    assert m["skipped_files"][0]["reason"] == "name not in whitelist; page note: Deprecated file"
    assert m["license_url"] == itp.LICENSE_URL and "mpd" in m["citations"]


def test_fetch_is_all_or_nothing(tmp_path):
    with pytest.raises(itp.FetchError, match="not an xlsx"):
        itp.fetch(tmp_path, client=client(routes(c9999=b"<html>error</html>")))
    assert list(tmp_path.iterdir()) == []  # partial snapshot removed


def test_load_raw_aliases_and_notes(tmp_path):
    snap = itp.fetch(tmp_path, client=client(routes()))
    raw, info = itp.load_raw(snap, read_manifest(snap))
    assert len(raw) == 24
    alt = info[info["source_file"] == "ITP_C9999_Lifespan.xlsx"].iloc[0]
    assert "age(days)" in alt["original_columns"] and alt["missing_columns"] == ""
    mice = itp.clean_mice(raw, snap.name)
    assert mice["age_days"].notna().all()
    noted = mice[mice["file_note"].notna()]
    assert noted["file_note"].tolist() == ["corrected (was 1)"]
    assert noted["source_row"].tolist() == [5]  # spreadsheet row (header = row 1)
    assert mice.loc[mice["status"] == "removed", "event"].eq(0).all()
    assert mice.loc[mice["status"] == "dead", "event"].eq(1).all()


def _mice(tmp_path):
    snap = itp.fetch(tmp_path, client=client(routes()))
    m = read_manifest(snap)
    raw, info = itp.load_raw(snap, m)
    mice = itp.clean_mice(raw, snap.name)
    mice.insert(0, "record_id", range(1, len(mice) + 1))
    return mice, info, itp.parse_treatments(PAGE), m, snap


def test_validate_itp_clean_data_passes(tmp_path):
    mice, info, tr, m, snap = _mice(tmp_path)
    res = {r.check_id: r for r in validate_itp(mice, info, tr, m, snap)}
    assert not has_errors(list(res.values()))
    assert res["itp.group_codes_in_treatment_table"].passed  # TA exact, TB_hi dose suffix
    assert not res["itp.file_notes"].passed and res["itp.file_notes"].severity == "info"


@pytest.mark.parametrize("col,value,check", [
    ("status", "alive?", "itp.status_values"),
    ("sex", "x", "itp.sex_values"),
    ("age_days", None, "itp.age_present"),
    ("cohort", "C1234", "itp.cohort_matches_file"),
    ("dead", 0, "itp.dead_matches_status"),
])
def test_validate_itp_detects_errors(tmp_path, col, value, check):
    mice, info, tr, m, snap = _mice(tmp_path)
    i = mice.index[mice["status"] == "dead"][0]
    mice[col] = mice[col].astype(object)
    mice.loc[i, col] = value
    res = {r.check_id: r for r in validate_itp(mice, info, tr, m, snap)}
    assert not res[check].passed and res[check].severity == "error"
    assert res[check].example_record_ids == [int(mice.loc[i, "record_id"])]


def test_validate_itp_tampered_file(tmp_path):
    mice, info, tr, m, snap = _mice(tmp_path)
    (snap / "ITP_C9998_Lifespan.xlsx").write_bytes(b"PK tampered")
    res = {r.check_id: r for r in validate_itp(mice, info, tr, m, snap)}
    assert not res["itp.checksums"].passed


def test_lifespan_load_empty_without_fetch(lab_home):
    life = lifespan.load()
    assert all(df.empty for df in life.tables.values())
    assert life.results[0].check_id == "itp.data"


def test_lifespan_load_and_build(lab_home):
    from conftest import make_snapshot

    from longevity_lab import queries
    from longevity_lab.build import build

    itp.fetch(config.raw_dir(itp.SOURCE), client=client(routes()))
    make_snapshot(lab_home)
    res = build()
    con = queries.connect(res.db_path)
    assert queries.itp_available(con)
    assert queries.itp_cohorts(con)["cohort"].tolist() == ["C9998", "C9999"]
    g = queries.itp_groups(con, "C9999").set_index("group_code")
    assert g.loc["TB_hi", "treatment_match"] == "dose_suffix"
    assert g.loc["TB_hi", "compound_name"] == "TEST_beta"
    m = queries.itp_mice(con, "C9998", ["Control", "TA"], sex="m")
    assert len(m) == 6 and set(m["sex"]) == {"m"}
    assert len(queries.itp_references(con, [1, 2])) == 2
    snaps = {s["source"] for s in queries.snapshots(con)}
    assert "itp" in snaps and len(list_snapshots(config.raw_dir(itp.SOURCE))) == 1
    # the real Miller 2011 reference finds no C2006 data here -> nothing matches, no crash
    rep = queries.itp_reproduction(con, reproduce.MILLER_2011.key)
    assert len(rep) == len(reproduce.MILLER_2011.values) and not rep["matches"].any()


def test_reproduce_compare_with_synthetic_reference(tmp_path):
    mice, *_ = _mice(tmp_path)
    m = mice[(mice["cohort"] == "C9998")]
    m = pd.concat([m.assign(site=s) for s in reproduce.SITES], ignore_index=True)
    # dead males: Control 810..850 (median 830), TA 910..950 (median 930)
    vals = {}
    for site in reproduce.SITES:
        vals[("m", site, "control_median")] = 830
        vals[("m", site, "treated_median")] = 931  # off by 1 day -> outside rounding
        vals[("m", site, "median_pct_change")] = 12  # 930/830 - 1 = 12.05 %
    vals[("m", "mean", "median_pct_change")] = 12
    ref = reproduce.Reference("TEST_ref", "TEST", 90000002, "https://example.invalid",
                              "C9998", "Control", "TA", vals)
    out = reproduce.compare(m, ref).set_index(["site", "statistic"])
    assert out.loc[("TJL", "control_median"), "matches"]
    assert not out.loc[("TJL", "treated_median"), "matches"]
    assert out.loc[("TJL", "treated_median"), "difference"] == pytest.approx(-1)
    assert out.loc[("mean", "median_pct_change"), "recomputed"] == pytest.approx(100 / 830 * 100)
    assert out.loc[("mean", "median_pct_change"), "matches"]


def test_published_reference_values_are_internally_consistent():
    """Table 2 % changes must follow from its medians (guards against copying errors)."""
    v = reproduce.MILLER_2011.values
    for sex in ("m", "f"):
        pcts = []
        for site in reproduce.SITES:
            for kind in ("median", "p90"):
                c, t = v[(sex, site, f"control_{kind}")], v[(sex, site, f"treated_{kind}")]
                assert round((t - c) / c * 100) == pytest.approx(
                    v[(sex, site, f"{kind}_pct_change")], abs=1)
            pcts.append(v[(sex, site, "median_pct_change")])
        assert sum(pcts) / 3 == pytest.approx(v[(sex, "mean", "median_pct_change")], abs=0.7)


def test_app_itp_tab(lab_home):
    from conftest import make_snapshot
    from streamlit.testing.v1 import AppTest

    from longevity_lab.build import build

    itp.fetch(config.raw_dir(itp.SOURCE), client=client(routes()))
    make_snapshot(lab_home)
    build()
    from pathlib import Path

    app = str(Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py")
    at = AppTest.from_file(app, default_timeout=60).run()
    assert not at.exception
    tab = next(t for t in at.tabs if t.label == "ITP 小鼠生存分析")
    texts = [m.value for m in tab.markdown]
    assert any("Log-rank" in t for t in texts)
    assert any("TEST_alpha" in t for t in texts)
    # switching sex / site keeps the page working
    at.radio[1].set_value("TJL").run()
    assert not at.exception
