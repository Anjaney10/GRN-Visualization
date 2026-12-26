"""Tests for OmniPath (human/mouse/ncRNA/conflicts) and HGNC symbol resolver."""

from __future__ import annotations

from pathlib import Path

import pytest

from grn_viz.citations.cache import LocalCache
from grn_viz.core.schema import ConsensusSign, InteractionSign, MoleculeType, Species
from grn_viz.core.network import GRNNetwork
from grn_viz.data.hgnc import HGNCSymbolResolver
from grn_viz.data.omnipath import (
    OMNIPATH_INTERACTIONS_URL,
    fetch_omnipath_interactions,
    parse_omnipath_records,
)
from grn_viz.net.client import OfflineModeError, PoliteHttpClient, RateLimiter


class _MockHttp(PoliteHttpClient):
    def __init__(self, handler, *, offline: bool = False) -> None:
        super().__init__(offline=offline, rate_limiter=RateLimiter(sleeper=lambda _: None))
        self.handler = handler
        self.calls: list[tuple[str, dict[str, object]]] = []

    def get_json(self, url, *, params=None, headers=None, timeout=None):
        if self.offline:
            raise OfflineModeError("offline")
        self.calls.append((url, dict(params or {})))
        return self.handler(url, params or {})


def test_parse_omnipath_preserves_conflicts_dorothea_and_ncrna() -> None:
    rows = [
        {
            "source_genesymbol": "TP53",
            "target_genesymbol": "CDKN1A",
            "is_stimulation": True,
            "is_inhibition": True,
            "sources": ["TRRUST", "SIGNOR"],
            "references": "TRRUST:11753601;SIGNOR:9916993",
            "dorothea_level": "A",
        },
        {
            "source_genesymbol": "hsa-miR-21-5p",
            "target_genesymbol": "PTEN",
            "is_stimulation": 0,
            "is_inhibition": 1,
            "sources": "miRTarBase",
            "references": "12345678",
        },
    ]
    recs = parse_omnipath_records(rows, dataset="dorothea", species=Species.HUMAN)
    assert len(recs) == 3  # conflict pair emitted as +1 and -1, plus miRNA row

    net = GRNNetwork(recs)
    agg = {(e.source, e.target): e for e in net.aggregated_edges()}
    tp53 = agg[("TP53", "CDKN1A")]
    assert tp53.consensus_sign == ConsensusSign.CONFLICT
    assert tp53.pmids == ("11753601", "9916993")
    assert tp53.max_confidence == 1.0

    mir = agg[("hsa-miR-21-5p", "PTEN")]
    assert mir.consensus_sign == ConsensusSign.INHIBITION
    nodes = {n.symbol: n for n in net.nodes()}
    assert nodes["hsa-miR-21-5p"].molecule_type == MoleculeType.MIRNA


def test_fetch_omnipath_caches_and_works_offline(tmp_path: Path) -> None:
    cache = LocalCache(tmp_path / "op.sqlite")

    def handler(url, params):
        assert url == OMNIPATH_INTERACTIONS_URL
        assert params["organisms"] == 10090
        assert params["datasets"] == "collectri"
        assert params["partners"] == "Myc,Tp53"
        return [
            {
                "source_genesymbol": "Tp53",
                "target_genesymbol": "Cdkn1a",
                "is_stimulation": 1,
                "is_inhibition": 0,
                "sources": "TRRUST",
                "references": "TRRUST:11122233",
            }
        ]

    http = _MockHttp(handler)
    res, from_cache = fetch_omnipath_interactions(
        "collectri",
        species=Species.MOUSE,
        partners=["Tp53", "Myc"],
        http=http,
        cache=cache,
    )
    assert from_cache is False
    assert res.row_count == 1
    assert res.records[0].effect == InteractionSign.ACTIVATION
    assert len(http.calls) == 1

    # Second call in offline mode hits local SQLite cache cleanly.
    res2, from_cache2 = fetch_omnipath_interactions(
        "collectri",
        species=Species.MOUSE,
        partners=["Myc", "Tp53"],
        http=http,
        cache=cache,
        offline=True,
    )
    assert from_cache2 is True
    assert res2.row_count == 1
    assert len(http.calls) == 1

    # Uncached query in offline mode raises OfflineModeError.
    with pytest.raises(OfflineModeError):
        fetch_omnipath_interactions(
            "lncrna_mrna",
            species=Species.HUMAN,
            http=http,
            cache=cache,
            offline=True,
        )
    cache.close()


def test_hgnc_symbol_precedence_and_cache(tmp_path: Path) -> None:
    cache = LocalCache(tmp_path / "hgnc.sqlite")

    def handler(url, params):
        if url.endswith("/alias_symbol/p53"):
            return {
                "response": {
                    "docs": [
                        {
                            "symbol": "TP53",
                            "hgnc_id": "HGNC:11998",
                            "entrez_id": "7157",
                            "ensembl_gene_id": "ENSG00000141510",
                            "locus_group": "protein-coding gene",
                            "alias_symbol": ["p53", "LFS1"],
                            "prev_symbol": [],
                        }
                    ]
                }
            }
        return {"response": {"docs": []}}

    http = _MockHttp(handler)
    resolver = HGNCSymbolResolver(http=http, cache=cache)
    match = resolver.resolve_symbol("p53")
    assert match is not None
    assert match.symbol == "TP53"
    assert match.matched_field == "alias_symbol"
    assert match.hgnc_id == "HGNC:11998"
    assert len(http.calls) == 3  # symbol -> prev_symbol -> alias_symbol

    # Approved symbol & alias are both cached now (0 new HTTP calls).
    assert resolver.resolve_symbol("p53", offline=True) == match
    assert resolver.resolve_symbol("TP53", offline=True) == match
    assert len(http.calls) == 3
    cache.close()
