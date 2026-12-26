"""Tests for TRRUST v2 downloader/cache and RegNetwork 2025/2026 ncRNA parser."""

from __future__ import annotations

from pathlib import Path

import pytest

from grn_viz.core.schema import InteractionSign, MoleculeType, Species
from grn_viz.data.remote_datasets import fetch_trrust_v2, load_regnetwork_2025_text
from grn_viz.net.client import OfflineModeError, PoliteHttpClient, RateLimiter


class _FakeTextHttp(PoliteHttpClient):
    def __init__(self, text: str, *, offline: bool = False) -> None:
        super().__init__(offline=offline, rate_limiter=RateLimiter(sleeper=lambda _: None))
        self.text = text
        self.calls: list[str] = []

    def get_text(self, url, *, params=None, headers=None, timeout=None):
        if self.offline:
            raise OfflineModeError("offline")
        self.calls.append(url)
        return self.text


def test_fetch_trrust_v2_mouse_downloads_once_and_caches(tmp_path: Path) -> None:
    sample = "Tp53\tCdkn1a\t1\t12345678\nMyc\tBax\t2\t87654321\n"
    http = _FakeTextHttp(sample)

    res, cached = fetch_trrust_v2(Species.MOUSE, cache_dir=tmp_path, http=http)
    assert cached is False
    assert res.row_count == 2
    assert res.records[0].species == Species.MOUSE
    assert len(http.calls) == 1

    # Second call uses disk cache even in offline mode.
    res2, cached2 = fetch_trrust_v2(Species.MOUSE, cache_dir=tmp_path, http=http, offline=True)
    assert cached2 is True
    assert res2.row_count == 2
    assert len(http.calls) == 1

    # Human is not cached yet -> OfflineModeError.
    with pytest.raises(OfflineModeError):
        fetch_trrust_v2(Species.HUMAN, cache_dir=tmp_path, http=http, offline=True)


def test_load_regnetwork_2025_ncrna_and_confidence_filter() -> None:
    tsv = (
        "Regulator_Symbol\tRegulator_ID\tTarget_Symbol\tTarget_ID\tRegulator_Type\tTarget_Type\tConfidence_Score\tSource_Database\tPMID\n"
        "MALAT1\tENSG1\tVEGFA\tENSG2\tlncRNA\tgene\t0.92\tLncRNA2Target\t30001234\n"
        "hsa_circ_0001\tcirc1\thsa-miR-21-5p\tmir1\tcircRNA\tmiRNA\t0.45\tCircInteractome\t30005678\n"
        "TP53\t7157\tCDKN1A\t1026\tTF\tgene\t0.98\tTRRUST\t11753601\n"
    )
    res_all = load_regnetwork_2025_text(tsv, species=Species.HUMAN)
    assert res_all.row_count == 3
    assert res_all.records[0].source_type == MoleculeType.LNCRNA
    assert res_all.records[1].source_type == MoleculeType.CIRCRNA
    assert res_all.records[1].target_type == MoleculeType.MIRNA
    assert res_all.records[2].confidence_score == 0.98
    assert res_all.records[2].effect == InteractionSign.UNKNOWN

    res_hi = load_regnetwork_2025_text(tsv, species=Species.HUMAN, min_confidence=0.8)
    assert res_hi.row_count == 2
