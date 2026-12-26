"""Tests for PoliteHttpClient, RateLimiter, offline gating, and SQLite LocalCache."""

from __future__ import annotations

from pathlib import Path

import pytest
import requests

from grn_viz.citations.cache import LocalCache
from grn_viz.citations.models import PaperMetadata
from grn_viz.net.client import OfflineModeError, PoliteHttpClient, RateLimiter, RateLimitError


class _FakeResponse:
    def __init__(self, status_code: int, json_data=None, text: str = "", headers=None) -> None:
        self.status_code = status_code
        self._json = json_data
        self.text = text
        self.headers = headers or {}

    def json(self):
        return self._json

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}")


class _FakeSession:
    def __init__(self, responses: list[_FakeResponse]) -> None:
        self.responses = list(responses)
        self.calls: list[dict[str, object]] = []

    def get(self, url, params=None, headers=None, timeout=None):
        self.calls.append({"url": url, "params": params, "headers": headers, "timeout": timeout})
        return self.responses.pop(0)


def test_offline_mode_blocks_outbound_requests() -> None:
    session = _FakeSession([])
    client = PoliteHttpClient(offline=True, session=session)  # type: ignore[arg-type]
    with pytest.raises(OfflineModeError):
        client.get_json("https://www.ebi.ac.uk/europepmc/webservices/rest/search")
    assert session.calls == []


def test_rate_limiter_enforces_host_spacing() -> None:
    now = [100.0]
    sleeps: list[float] = []

    def clock() -> float:
        return now[0]

    def sleeper(dt: float) -> None:
        sleeps.append(dt)
        now[0] += dt

    limiter = RateLimiter({"rest.genenames.org": 0.25}, clock=clock, sleeper=sleeper)
    assert limiter.wait("rest.genenames.org") == 0.0
    slept = limiter.wait("rest.genenames.org")
    assert slept == pytest.approx(0.25)
    assert sleeps == [pytest.approx(0.25)]


def test_http_client_respects_retry_after_and_raises_on_persistent_429() -> None:
    sleeps: list[float] = []
    session = _FakeSession(
        [
            _FakeResponse(429, headers={"Retry-After": "1.5"}),
            _FakeResponse(200, json_data={"ok": True}),
        ]
    )
    client = PoliteHttpClient(
        session=session,  # type: ignore[arg-type]
        sleeper=sleeps.append,
        rate_limiter=RateLimiter(sleeper=lambda _: None),
        max_retries=2,
    )
    assert client.get_json("https://api.openalex.org/works") == {"ok": True}
    assert sleeps == [1.5]
    assert "GRN-Visualization/" in str(session.calls[0]["headers"]["User-Agent"])

    session_fail = _FakeSession([_FakeResponse(429), _FakeResponse(429)])
    client_fail = PoliteHttpClient(
        session=session_fail,  # type: ignore[arg-type]
        sleeper=lambda _: None,
        rate_limiter=RateLimiter(sleeper=lambda _: None),
        max_retries=1,
    )
    with pytest.raises(RateLimitError):
        client_fail.get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi")


def test_sqlite_cache_papers_negative_ttl_and_kv_namespace(tmp_path: Path) -> None:
    cache = LocalCache(tmp_path / "cache.sqlite")
    paper = PaperMetadata(
        pmid="11753601",
        doi="10.1038/example",
        title="Sample Title.",
        authors="Doe J, Smith A",
        journal="Nature",
        year="2002",
        source_api="europe_pmc",
    )
    cache.put_papers({"11753601": paper, "99999999": None}, now=1000.0)

    hits, missing = cache.get_papers(["11753601", "99999999", "123456"], negative_ttl=60.0, now=1010.0)
    assert hits["11753601"] == paper
    assert hits["99999999"] is None
    assert missing == ["123456"]

    # After negative TTL expires, missing PMID becomes eligible again.
    hits2, missing2 = cache.get_papers(["99999999"], negative_ttl=60.0, now=1100.0)
    assert hits2 == {}
    assert missing2 == ["99999999"]

    cache.put_json("omnipath_interactions", "k1", [{"a": 1}], now=100.0)
    assert cache.get_json("omnipath_interactions", "k1", ttl=50.0, now=120.0) == (True, [{"a": 1}])
    assert cache.get_json("omnipath_interactions", "k1", ttl=50.0, now=200.0) == (False, None)
    assert cache.get_json("omnipath_interactions", "k1", ignore_ttl=True, now=200.0) == (True, [{"a": 1}])

    stats = cache.stats()
    assert stats["papers_cached"] == 1
    assert stats["papers_negative_cached"] == 1
    assert stats["ns:omnipath_interactions"] == 1
    cache.close()
