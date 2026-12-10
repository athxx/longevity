from conftest import FakeResponse

from longevity_lab.sources.http import Client


class SeqSession:
    def __init__(self, statuses):
        self.statuses = list(statuses)
        self.n = 0
        self.headers = {}

    def get(self, url, params=None, timeout=None):
        self.n += 1
        return FakeResponse(b"{}", status=self.statuses.pop(0))


def test_retries_cloudflare_5xx_then_succeeds():
    s = SeqSession([521, 503, 200])
    r = Client(session=s, delay=0, backoff=0).request("GET", "http://x")
    assert r["status"] == 200 and s.n == 3


def test_gives_up_and_records_error():
    s = SeqSession([521] * 4)
    r = Client(session=s, delay=0, backoff=0, retries=3).request("GET", "http://x")
    assert r["status"] is None and r["error"] == "HTTP 521" and s.n == 4


def test_404_is_final_not_retried():
    s = SeqSession([404])
    r = Client(session=s, delay=0, backoff=0).request("GET", "http://x")
    assert r["status"] == 404 and s.n == 1


def test_pubmed_fetch_retries_5xx(tmp_path, monkeypatch):
    import json

    from conftest import FakeResponse, esummary_doc

    from longevity_lab.sources import pubmed

    monkeypatch.setattr("longevity_lab.sources.http.time.sleep", lambda s: None)
    calls = []

    class S:
        headers = {}

        def post(self, url, data=None, timeout=None):
            calls.append(1)
            if len(calls) == 1:
                return FakeResponse(b"bad gateway", status=502)
            return FakeResponse(json.dumps(esummary_doc([1])).encode())

    snap = pubmed.fetch(["1"], tmp_path, session=S(), delay=0)
    assert len(calls) == 2 and pubmed.load_snapshot(snap)[0]["title"] == "TEST paper 1"
