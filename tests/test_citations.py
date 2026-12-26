"""Tests for tiered PMID -> DOI resolution, caching, BibTeX/RIS, and privacy."""

from __future__ import annotations

from pathlib import Path

from grn_viz.citations.cache import LocalCache
from grn_viz.citations.models import papers_to_bibtex, papers_to_ris
from grn_viz.citations.resolver import (
    EUROPE_PMC_SEARCH_URL,
    NCBI_ESUMMARY_URL,
    OPENALEX_WORKS_URL,
    CitationResolver,
)
from grn_viz.net.client import PoliteHttpClient, RateLimiter


class _RoutingHttpClient(PoliteHttpClient):
    def __init__(self, handlers: dict[str, object], *, offline: bool = False) -> None:
        super().__init__(offline=offline, rate_limiter=RateLimiter(sleeper=lambda _: None))
        self.handlers = handlers
        self.recorded_calls: list[tuple[str, dict[str, object]]] = []

    def get_json(self, url, *, params=None, headers=None, timeout=None):
        if self.offline:
            from grn_viz.net.client import OfflineModeError

            raise OfflineModeError("offline")
        self.recorded_calls.append((url, dict(params or {})))
        handler = self.handlers[url]
        if isinstance(handler, Exception):
            raise handler
        return handler(params or {})


def test_resolver_tiers_europe_pmc_openalex_ncbi_and_caches(tmp_path: Path) -> None:
    cache = LocalCache(tmp_path / "c.sqlite")

    def epmc_handler(params):
        assert "SRC:MED" in params["query"]
        assert params["resultType"] == "lite"
        assert "email" not in params
        return {
            "resultList": {
                "result": [
                    {
                        "pmid": "111",
                        "doi": "10.1000/epmc",
                        "title": "EPMC paper.",
                        "authorString": "Alice A, Bob B",
                        "journalTitle": "Cell",
                        "pubYear": "2024",
                    }
                ]
            }
        }

    def openalex_handler(params):
        assert "mailto" not in params
        assert "api_key" not in params
        assert "filter" in params
        return {
            "results": [
                {
                    "ids": {"pmid": "https://pubmed.ncbi.nlm.nih.gov/222"},
                    "doi": "https://doi.org/10.1000/oa",
                    "title": "OpenAlex paper",
                    "publication_year": 2023,
                    "authorships": [{"author": {"display_name": "Carol C"}}],
                    "primary_location": {"source": {"display_name": "Nature"}},
                }
            ]
        }

    def ncbi_handler(params):
        assert params["retmode"] == "json"
        assert "email" not in params
        return {
            "result": {
                "333": {
                    "title": "NCBI paper.",
                    "source": "Science",
                    "pubdate": "2022 Jan",
                    "authors": [{"name": "Dan D"}],
                    "articleids": [
                        {"idtype": "doi", "value": "10.1000/ncbi"},
                        {"idtype": "pmc", "value": "PMC12345"},
                    ],
                },
                "444": {"error": "cannot get document summary"},
            }
        }

    http = _RoutingHttpClient(
        {
            EUROPE_PMC_SEARCH_URL: epmc_handler,
            OPENALEX_WORKS_URL: openalex_handler,
            NCBI_ESUMMARY_URL: ncbi_handler,
        }
    )
    resolver = CitationResolver(
        http=http,
        cache=cache,
        ncbi_email="",
        ncbi_api_key="",
        openalex_mailto="",
        openalex_api_key="",
    )
    report = resolver.resolve_pmids(["111", "222", "333", "444", "not_a_pmid"])
    assert report.cache_hits == 0
    assert report.resolved_europe_pmc == 1
    assert report.resolved_openalex == 1
    assert report.resolved_ncbi == 1
    assert report.unresolved == ["444"]
    assert report.papers["111"].doi == "10.1000/epmc"  # type: ignore[union-attr]
    assert report.papers["222"].doi == "10.1000/oa"  # type: ignore[union-attr]
    assert report.papers["333"].pmcid == "PMC12345"  # type: ignore[union-attr]
    assert len(http.recorded_calls) == 3

    # Second run is 100% served from SQLite cache (even in offline mode!)
    report2 = resolver.resolve_pmids(["111", "222", "333", "444"], offline=True)
    assert report2.cache_hits == 4
    assert len(http.recorded_calls) == 3

    found_papers = [report2.papers[k] for k in ("111", "222", "333") if report2.papers[k]]
    bib = papers_to_bibtex(found_papers)
    assert "@article{" in bib and "10.1000/epmc" in bib and "10.1000/ncbi" in bib
    ris = papers_to_ris(found_papers)
    assert "TY  - JOUR" in ris and "DO  - 10.1000/oa" in ris
    cache.close()


def test_resolver_does_not_negative_cache_when_api_errors(tmp_path: Path) -> None:
    cache = LocalCache(tmp_path / "err.sqlite")
    http = _RoutingHttpClient(
        {
            EUROPE_PMC_SEARCH_URL: RuntimeError("timeout"),
            OPENALEX_WORKS_URL: lambda _: {"results": []},
            NCBI_ESUMMARY_URL: lambda _: {"result": {}},
        }
    )
    resolver = CitationResolver(http=http, cache=cache)
    report = resolver.resolve_pmids(["555"])
    assert report.unresolved == ["555"]
    assert len(report.errors) == 1
    assert cache.stats()["papers_negative_cached"] == 0
    cache.close()
