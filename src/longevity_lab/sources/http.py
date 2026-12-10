"""Polite HTTP helper shared by API sources: fixed User-Agent, rate limiting and bounded retries.

Every response is returned as a plain ``dict`` record that is written verbatim (status + body
text) into the snapshot, so the parsed tables can always be regenerated from what was received.
"""

from __future__ import annotations

import time
from typing import Any

import requests

from longevity_lab import __version__
from longevity_lab.provenance import utc_now

USER_AGENT = f"longevity-lab/{__version__} (local research tool)"
RETRY_STATUSES = frozenset({429})  # plus every 5xx (incl. Cloudflare 520-526)
RECORDED_HEADERS = ("Last-Modified", "ETag", "Content-Type", "Content-Length")


def _retryable(status: int) -> bool:
    return status in RETRY_STATUSES or 500 <= status < 600


def polite_session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = USER_AGENT
    return s


class Client:
    def __init__(self, session: requests.Session | None = None, delay: float = 0.25,
                 retries: int = 3, backoff: float = 2.0, timeout: int = 60):
        self.session = session or polite_session()
        self.delay, self.retries, self.backoff, self.timeout = delay, retries, backoff, timeout
        self.n_requests = 0

    def request(self, method: str, url: str, *, params: dict | None = None,
                data: dict | None = None, binary: bool = False) -> dict[str, Any]:
        """Return {'request', 'status', 'body', 'headers', 'fetched_at_utc', 'error'}; never
        raises for HTTP errors (they are recorded), only for programming errors.
        ``binary=True`` returns the body as bytes (for files saved verbatim)."""
        last_err = None
        for attempt in range(self.retries + 1):
            if self.n_requests:
                time.sleep(self.delay)
            self.n_requests += 1
            try:
                if method == "GET":
                    r = self.session.get(url, params=params, timeout=self.timeout)
                else:
                    r = self.session.post(url, data=data, timeout=self.timeout)
            except requests.RequestException as e:
                last_err = f"{type(e).__name__}: {e}"
                r = None
            if r is not None and not _retryable(r.status_code):
                return {"request": {"method": method, "url": url, "params": params, "data": data},
                        "status": r.status_code, "body": r.content if binary else r.text,
                        "headers": {h: r.headers.get(h) for h in RECORDED_HEADERS},
                        "fetched_at_utc": utc_now().isoformat(), "error": None}
            if r is not None:
                last_err = f"HTTP {r.status_code}"
            if attempt < self.retries:
                time.sleep(self.backoff * (attempt + 1))
        return {"request": {"method": method, "url": url, "params": params, "data": data},
                "status": None, "body": None, "headers": {},
                "fetched_at_utc": utc_now().isoformat(), "error": last_err}
