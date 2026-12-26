"""Tests for TSV/JSON export and legacy in-memory PyVis rendering."""

from __future__ import annotations

from pathlib import Path

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import EvidenceRecord, InteractionSign
from grn_viz.core.state import network_from_json
from grn_viz.io.export import (
    export_aggregated_tsv,
    export_evidence_tsv,
    export_snapshot_json,
)
from grn_viz.viz.legacy_pyvis import render_pyvis_html


def test_tsv_and_json_snapshot_roundtrip() -> None:
    net = GRNNetwork(
        [
            EvidenceRecord(
                source="TP53",
                target="BAX",
                effect=InteractionSign.ACTIVATION,
                database="TRRUST Human",
                pmids=("11753601",),
            ),
            EvidenceRecord(
                source="TP53",
                target="BAX",
                effect=InteractionSign.INHIBITION,
                database="User Manual",
                dois=("10.1000/test",),
            ),
        ]
    )
    ev_tsv = export_evidence_tsv(net)
    assert "Source\tTarget\tType\tCitation" in ev_tsv
    assert "11753601" in ev_tsv
    assert "10.1000/test" in ev_tsv

    agg_tsv = export_aggregated_tsv(net)
    assert "conflict\tTrue\t1\t1\t0" in agg_tsv

    snap = export_snapshot_json(net, metadata={"note": "phase0"})
    restored, meta = network_from_json(snap)
    assert meta == {"note": "phase0"}
    assert restored.record_count == 2
    assert restored.unique_edge_count == 1
    assert restored.summary()["conflict_edges"] == 1


def test_pyvis_renders_in_memory_without_writing_disk_file(tmp_path: Path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    net = GRNNetwork(
        [
            EvidenceRecord(
                source="TP53",
                target="CDKN1A",
                effect=InteractionSign.ACTIVATION,
                other_refs=("<script>alert(1)</script>",),
            ),
            EvidenceRecord(
                source="AATF",
                target="TP53",
                effect=InteractionSign.UNKNOWN,
            ),
            EvidenceRecord(
                source="TP53",
                target="CDKN1A",
                effect=InteractionSign.INHIBITION,
            ),
        ]
    )

    html_out, truncated = render_pyvis_html(net, palette="colorblind_safe", max_edges=10)
    assert truncated is False
    assert "<html" in html_out.lower()
    assert "TP53" in html_out
    assert "AATF" in html_out
    assert "<script>alert(1)</script>" not in html_out
    assert ("&lt;script&gt;" in html_out) or ("\\u0026lt;script\\u0026gt;" in html_out)
    assert list(tmp_path.iterdir()) == []
