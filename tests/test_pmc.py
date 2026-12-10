"""PMC full-text source on SYNTHETIC documents (TEST_ compounds, PubMed IDs 90000000+,
PMC ids 99000000+). No network access."""

from __future__ import annotations

import json

from conftest import FakeResponse

from longevity_lab.sources import pmc
from longevity_lab.sources.http import Client

JATS = """<?xml version="1.0"?>
<pmc-articleset><article>
<front><article-meta>
  <article-id pub-id-type="pmid">90000001</article-id>
  <article-id pub-id-type="pmc">99000001</article-id>
  <title-group><article-title>TEST_alpha extends lifespan</article-title></title-group>
  <permissions><license license-type="open-access"
     xmlns:xlink="http://www.w3.org/1999/xlink" xlink:href="https://example.org/cc-by">
     <license-p>TEST licence text</license-p></license></permissions>
  <abstract><p>TEST_alpha was fed at 14&#160;ppm.</p></abstract>
</article-meta></front>
<body><sec><p>Mice were fed TEST_alpha from 9&#8211;10 months
  (&#8220;early&#8221;) at 5 mg kg<sup>-1</sup>.</p></sec>
  <table-wrap><table><tr><td>TA</td><td>887</td><td>0%</td></tr></table></table-wrap></body>
</article></pmc-articleset>"""

NO_BODY = JATS.replace("<body>", "<notbody>").replace("</body>", "</notbody>")

PUBMED = """<?xml version="1.0"?><PubmedArticleSet><PubmedArticle><MedlineCitation>
<PMID>90000002</PMID><Article><ArticleTitle>TEST_beta in mice.</ArticleTitle>
<Abstract><AbstractText>TEST_beta did not affect lifespan.</AbstractText></Abstract>
</Article></MedlineCitation></PubmedArticle></PubmedArticleSet>"""


def test_normalize_text_unifies_dashes_quotes_spaces():
    assert pmc.normalize_text("9–10  months “early” x") == \
        '9-10 months "early" x'
    assert pmc.normalize_text("5 µM") == pmc.normalize_text("5 μM")


def test_article_meta_and_text():
    m = pmc.article_meta(JATS)
    assert (m["pmcid"], m["pmid"], m["has_body"]) == ("99000001", "90000001", True)
    assert m["license_type"] == "open-access" and m["license_url"] == "https://example.org/cc-by"
    t = pmc.article_text(JATS)
    assert pmc.contains_quote(t, 'from 9-10 months ("early")')
    assert pmc.contains_quote(t, "TEST_ALPHA was fed at 14 ppm")      # case-insensitive
    assert pmc.contains_quote(t, "TA 887 0%")                         # table cells spaced
    assert pmc.contains_quote(t, "5 mg kg -1")                        # sup split by a space
    assert not pmc.contains_quote(t, "from 9 months")


def test_abstract_text():
    t = pmc.abstract_text(PUBMED)
    assert pmc.contains_quote(t, "TEST_beta in mice. TEST_beta did not affect lifespan.")


class Session:
    def __init__(self, bodies):
        self.bodies, self.headers, self.calls = bodies, {}, []

    def get(self, url, params=None, timeout=None):
        self.calls.append(dict(params))
        return FakeResponse(self.bodies[(params["db"], params["id"])].encode())


def test_fetch_records_unavailable_and_abstracts(tmp_path):
    bodies = {("pmc", "99000001"): JATS, ("pmc", "99000002"): NO_BODY,
              ("pubmed", "90000002"): PUBMED}
    client = Client(session=Session(bodies), delay=0, backoff=0)
    snap = pmc.fetch(["PMC99000002", "99000001"], tmp_path, client, abstract_pmids=[90000002])
    m = json.loads((snap / "manifest.json").read_text())
    assert [a["pmcid"] for a in m["articles"]] == ["PMC99000001"]
    assert m["articles"][0]["license_url"] == "https://example.org/cc-by"
    assert [u["pmcid"] for u in m["unavailable"]] == ["PMC99000002"]
    assert not (snap / "PMC99000002.xml").exists()
    assert [a["pmid"] for a in m["abstracts"]] == [90000002]
    texts = pmc.load_texts(snap)
    assert set(texts) == {"PMC99000001", "PMID90000002"}
    assert "email" not in json.dumps(client.session.calls)  # no personal data sent


def test_pmc_number():
    assert pmc.pmc_number("PMC123") == "123" and pmc.pmc_number(" 456 ") == "456"
