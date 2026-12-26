"""HGNC REST API human gene symbol & alias normalizer (cached, <= 4 req/s)."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any
from urllib.parse import quote

from grn_viz.citations.cache import DEFAULT_QUERY_TTL, LocalCache
from grn_viz.net.client import OfflineModeError, PoliteHttpClient

HGNC_BASE_URL = "https://rest.genenames.org/fetch"
_CACHE_NAMESPACE = "hgnc_symbol"


@dataclass(frozen=True)
class GeneSymbolMatch:
    """Resolved HGNC approved symbol and cross-reference IDs."""

    query: str
    symbol: str
    hgnc_id: str = ""
    entrez_id: str = ""
    ensembl_gene_id: str = ""
    locus_group: str = ""
    matched_field: str = ""  # "symbol" | "alias_symbol" | "prev_symbol"
    alias_symbols: tuple[str, ...] = ()
    prev_symbols: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "query": self.query,
            "symbol": self.symbol,
            "hgnc_id": self.hgnc_id,
            "entrez_id": self.entrez_id,
            "ensembl_gene_id": self.ensembl_gene_id,
            "locus_group": self.locus_group,
            "matched_field": self.matched_field,
            "alias_symbols": list(self.alias_symbols),
            "prev_symbols": list(self.prev_symbols),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> GeneSymbolMatch:
        return cls(
            query=str(data.get("query", "")),
            symbol=str(data.get("symbol", "")),
            hgnc_id=str(data.get("hgnc_id", "")),
            entrez_id=str(data.get("entrez_id", "")),
            ensembl_gene_id=str(data.get("ensembl_gene_id", "")),
            locus_group=str(data.get("locus_group", "")),
            matched_field=str(data.get("matched_field", "")),
            alias_symbols=tuple(str(x) for x in data.get("alias_symbols", ())),
            prev_symbols=tuple(str(x) for x in data.get("prev_symbols", ())),
        )


def _doc_to_match(query: str, doc: dict[str, Any], matched_field: str) -> GeneSymbolMatch:
    return GeneSymbolMatch(
        query=query,
        symbol=str(doc.get("symbol", "")).strip(),
        hgnc_id=str(doc.get("hgnc_id", "")).strip(),
        entrez_id=str(doc.get("entrez_id", "")).strip(),
        ensembl_gene_id=str(doc.get("ensembl_gene_id", "")).strip(),
        locus_group=str(doc.get("locus_group", "")).strip(),
        matched_field=matched_field,
        alias_symbols=tuple(str(x) for x in (doc.get("alias_symbol") or ())),
        prev_symbols=tuple(str(x) for x in (doc.get("prev_symbol") or ())),
    )


class HGNCSymbolResolver:
    """Resolve human gene symbols, aliases, and legacy symbols via HGNC REST API.

    Stays conservatively below HGNC's 10 req/s limit (4 req/s via ``RateLimiter``)
    and sends only the bare symbol token. Non-human symbols (e.g. mouse) should
    not be passed to HGNC.
    """

    def __init__(
        self,
        *,
        http: PoliteHttpClient | None = None,
        cache: LocalCache | None = None,
        cache_ttl: float = DEFAULT_QUERY_TTL,
    ) -> None:
        self.http = http or PoliteHttpClient()
        self.cache = cache or LocalCache()
        self.cache_ttl = cache_ttl

    def resolve_symbol(
        self,
        query: str,
        *,
        offline: bool | None = None,
    ) -> GeneSymbolMatch | None:
        clean = query.strip()
        if not clean:
            return None

        cache_key = clean.upper()
        hit, cached_val = self.cache.get_json(
            _CACHE_NAMESPACE,
            cache_key,
            ttl=self.cache_ttl,
            ignore_ttl=(self.http.offline if offline is None else offline),
        )
        if hit:
            return GeneSymbolMatch.from_dict(cached_val) if cached_val is not None else None

        is_offline = self.http.offline if offline is None else offline
        if is_offline:
            return None

        # Lookup order follows official HGNC nomenclature precedence:
        # 1) approved symbol, 2) previous symbol, 3) alias symbol.
        for field in ("symbol", "prev_symbol", "alias_symbol"):
            url = f"{HGNC_BASE_URL}/{field}/{quote(clean, safe='')}"
            try:
                payload = self.http.get_json(url)
            except OfflineModeError:
                return None
            docs = (payload.get("response") or {}).get("docs") or []
            if docs:
                match = _doc_to_match(clean, docs[0], matched_field=field)
                self.cache.put_json(_CACHE_NAMESPACE, cache_key, match.to_dict())
                # Also index the approved symbol to avoid redundant future lookups.
                if match.symbol.upper() != cache_key:
                    self.cache.put_json(_CACHE_NAMESPACE, match.symbol.upper(), match.to_dict())
                return match

        self.cache.put_json(_CACHE_NAMESPACE, cache_key, None)
        return None

    def resolve_many(
        self,
        symbols: Iterable[str],
        *,
        offline: bool | None = None,
    ) -> dict[str, GeneSymbolMatch | None]:
        results: dict[str, GeneSymbolMatch | None] = {}
        for raw in symbols:
            clean = raw.strip()
            if not clean or clean in results:
                continue
            results[clean] = self.resolve_symbol(clean, offline=offline)
        return results
