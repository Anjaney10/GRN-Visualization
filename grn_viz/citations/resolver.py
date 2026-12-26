"""Batch PMID -> DOI & metadata resolver (cache -> Europe PMC -> OpenAlex -> NCBI)."""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any

from grn_viz.citations.cache import LocalCache
from grn_viz.citations.models import PaperMetadata
from grn_viz.net.client import OfflineModeError, PoliteHttpClient, get_optional_env

EUROPE_PMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
OPENALEX_WORKS_URL = "https://api.openalex.org/works"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

_DOI_PREFIX_RE = re.compile(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", re.IGNORECASE)
_OPENALEX_PMID_RE = re.compile(r"(\d+)$")


def _clean_doi(raw: Any) -> str:
    if not raw:
        return ""
    return _DOI_PREFIX_RE.sub("", str(raw).strip())


def _chunk(items: list[str], size: int) -> list[list[str]]:
    return [items[i : i + size] for i in range(0, len(items), size)]


@dataclass
class ResolutionReport:
    """Resolved papers plus provenance/rate-limit diagnostics."""

    papers: dict[str, PaperMetadata | None] = field(default_factory=dict)
    cache_hits: int = 0
    resolved_europe_pmc: int = 0
    resolved_openalex: int = 0
    resolved_ncbi: int = 0
    unresolved: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)


class CitationResolver:
    """Resolve PubMed IDs to DOIs & bibliographic metadata politely and offline-first.

    Privacy policy:
    - Sends only numeric PMIDs (plus optional user-configured ``mailto`` or
      ``api_key`` from explicit parameters/environment variables; never hardcoded).
    - Persists both hits and negative lookups in ``LocalCache`` so repeated
      queries never hammer upstream APIs.
    """

    def __init__(
        self,
        *,
        http: PoliteHttpClient | None = None,
        cache: LocalCache | None = None,
        europe_pmc_batch: int = 25,
        openalex_batch: int = 50,
        ncbi_batch: int = 50,
        use_openalex_fallback: bool = True,
        use_ncbi_fallback: bool = True,
        ncbi_api_key: str | None = None,
        ncbi_email: str | None = None,
        openalex_api_key: str | None = None,
        openalex_mailto: str | None = None,
    ) -> None:
        self.http = http or PoliteHttpClient()
        self.cache = cache or LocalCache()
        self.europe_pmc_batch = max(1, europe_pmc_batch)
        self.openalex_batch = max(1, openalex_batch)
        self.ncbi_batch = max(1, ncbi_batch)
        self.use_openalex_fallback = use_openalex_fallback
        self.use_ncbi_fallback = use_ncbi_fallback
        self.ncbi_api_key = ncbi_api_key if ncbi_api_key is not None else get_optional_env("NCBI_API_KEY")
        self.ncbi_email = ncbi_email if ncbi_email is not None else get_optional_env("NCBI_EMAIL")
        self.openalex_api_key = (
            openalex_api_key if openalex_api_key is not None else get_optional_env("OPENALEX_API_KEY")
        )
        self.openalex_mailto = (
            openalex_mailto if openalex_mailto is not None else get_optional_env("OPENALEX_MAILTO")
        )

    def resolve_pmids(
        self,
        pmids: Iterable[str],
        *,
        offline: bool | None = None,
    ) -> ResolutionReport:
        """Resolve a collection of PMIDs using local cache + tiered public APIs."""
        clean = list(dict.fromkeys(str(p).strip() for p in pmids if str(p).strip().isdigit()))
        report = ResolutionReport()
        if not clean:
            return report

        cached, missing = self.cache.get_papers(clean)
        report.papers.update(cached)
        report.cache_hits = len(cached)

        is_offline = self.http.offline if offline is None else offline
        if not missing:
            report.unresolved = [p for p, v in report.papers.items() if v is None]
            return report

        if is_offline:
            for pmid in missing:
                report.papers[pmid] = None
            report.unresolved = list(missing)
            return report

        # Track whether all live sources succeeded cleanly; only negative-cache
        # PMIDs when no transport error interrupted resolution.
        had_error = False
        remaining = list(missing)

        # Tier 1: Europe PMC (no key required, clean JSON, lightweight lite mode)
        try:
            epmc_hits = self._fetch_europe_pmc(remaining)
            for pmid, paper in epmc_hits.items():
                report.papers[pmid] = paper
                report.resolved_europe_pmc += 1
            if epmc_hits:
                self.cache.put_papers(epmc_hits)
            remaining = [p for p in remaining if p not in epmc_hits]
        except OfflineModeError:
            for pmid in remaining:
                report.papers[pmid] = None
            report.unresolved = list(remaining)
            return report
        except Exception as exc:
            had_error = True
            report.errors.append(f"Europe PMC error: {exc}")

        # Tier 2: OpenAlex fallback for unresolved PMIDs
        if remaining and self.use_openalex_fallback:
            try:
                oa_hits = self._fetch_openalex(remaining)
                for pmid, paper in oa_hits.items():
                    report.papers[pmid] = paper
                    report.resolved_openalex += 1
                if oa_hits:
                    self.cache.put_papers(oa_hits)
                remaining = [p for p in remaining if p not in oa_hits]
            except Exception as exc:
                had_error = True
                report.errors.append(f"OpenAlex error: {exc}")

        # Tier 3: NCBI E-utilities esummary fallback
        if remaining and self.use_ncbi_fallback:
            try:
                ncbi_hits = self._fetch_ncbi(remaining)
                for pmid, paper in ncbi_hits.items():
                    report.papers[pmid] = paper
                    report.resolved_ncbi += 1
                if ncbi_hits:
                    self.cache.put_papers(ncbi_hits)
                remaining = [p for p in remaining if p not in ncbi_hits]
            except Exception as exc:
                had_error = True
                report.errors.append(f"NCBI E-utilities error: {exc}")

        # Mark remaining PMIDs unresolved (negative-cache only if no API errored)
        if remaining:
            for pmid in remaining:
                report.papers[pmid] = None
            if not had_error:
                self.cache.put_papers({pmid: None for pmid in remaining})

        report.unresolved = [p for p in clean if report.papers.get(p) is None]
        return report

    def _fetch_europe_pmc(self, pmids: list[str]) -> dict[str, PaperMetadata]:
        found: dict[str, PaperMetadata] = {}
        for batch in _chunk(pmids, self.europe_pmc_batch):
            id_clause = " OR ".join(f"EXT_ID:{p}" for p in batch)
            params = {
                "query": f"({id_clause}) AND SRC:MED",
                "resultType": "lite",
                "pageSize": min(100, max(25, len(batch))),
                "format": "json",
            }
            payload = self.http.get_json(EUROPE_PMC_SEARCH_URL, params=params)
            results = payload.get("resultList", {}).get("result", [])
            for item in results:
                pmid = str(item.get("pmid") or item.get("id") or "").strip()
                if not pmid or pmid not in batch:
                    continue
                found[pmid] = PaperMetadata(
                    pmid=pmid,
                    doi=_clean_doi(item.get("doi")),
                    title=str(item.get("title", "")).strip(),
                    authors=str(item.get("authorString", "")).strip(),
                    journal=str(item.get("journalTitle", "")).strip(),
                    year=str(item.get("pubYear", "")).strip(),
                    pmcid=str(item.get("pmcid", "")).strip(),
                    source_api="europe_pmc",
                )
        return found

    def _fetch_openalex(self, pmids: list[str]) -> dict[str, PaperMetadata]:
        found: dict[str, PaperMetadata] = {}
        for batch in _chunk(pmids, self.openalex_batch):
            params: dict[str, Any] = {
                "filter": "pmid:" + "|".join(batch),
                "select": "id,doi,ids,title,publication_year,authorships,primary_location",
                "per-page": len(batch),
            }
            if self.openalex_mailto:
                params["mailto"] = self.openalex_mailto
            if self.openalex_api_key:
                params["api_key"] = self.openalex_api_key

            payload = self.http.get_json(OPENALEX_WORKS_URL, params=params)
            for item in payload.get("results", []):
                raw_pmid = (item.get("ids") or {}).get("pmid", "")
                match = _OPENALEX_PMID_RE.search(str(raw_pmid))
                if not match:
                    continue
                pmid = match.group(1)
                if pmid not in batch:
                    continue

                authorships = item.get("authorships") or []
                names = [
                    str((a.get("author") or {}).get("display_name", "")).strip()
                    for a in authorships[:8]
                ]
                authors_str = ", ".join(n for n in names if n)
                if len(authorships) > 8 and authors_str:
                    authors_str += ", et al."

                primary_src = ((item.get("primary_location") or {}).get("source") or {})
                journal = str(primary_src.get("display_name", "")).strip()
                pub_year = item.get("publication_year")
                found[pmid] = PaperMetadata(
                    pmid=pmid,
                    doi=_clean_doi(item.get("doi")),
                    title=str(item.get("title", "")).strip(),
                    authors=authors_str,
                    journal=journal,
                    year=str(pub_year) if pub_year else "",
                    source_api="openalex",
                )
        return found

    def _fetch_ncbi(self, pmids: list[str]) -> dict[str, PaperMetadata]:
        found: dict[str, PaperMetadata] = {}
        for batch in _chunk(pmids, self.ncbi_batch):
            params: dict[str, Any] = {
                "db": "pubmed",
                "id": ",".join(batch),
                "retmode": "json",
                "tool": "grn_visualization",
            }
            if self.ncbi_email:
                params["email"] = self.ncbi_email
            if self.ncbi_api_key:
                params["api_key"] = self.ncbi_api_key

            payload = self.http.get_json(NCBI_ESUMMARY_URL, params=params)
            result = payload.get("result") or {}
            for pmid in batch:
                entry = result.get(pmid)
                if not isinstance(entry, dict) or "error" in entry:
                    continue
                doi = ""
                pmcid = ""
                for aid in entry.get("articleids") or []:
                    idtype = str(aid.get("idtype", "")).lower()
                    val = str(aid.get("value", "")).strip()
                    if idtype == "doi" and val:
                        doi = _clean_doi(val)
                    elif idtype == "pmc" and val:
                        pmcid = val
                authors = ", ".join(
                    str(a.get("name", "")).strip()
                    for a in (entry.get("authors") or [])[:8]
                    if a.get("name")
                )
                pubdate = str(entry.get("pubdate", "")).strip()
                year = pubdate[:4] if pubdate[:4].isdigit() else ""
                found[pmid] = PaperMetadata(
                    pmid=pmid,
                    doi=doi,
                    title=str(entry.get("title", "")).strip(),
                    authors=authors,
                    journal=str(entry.get("source", "")).strip(),
                    year=year,
                    pmcid=pmcid,
                    source_api="ncbi_esummary",
                )
        return found
