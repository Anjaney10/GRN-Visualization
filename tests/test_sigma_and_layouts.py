"""Tests for deterministic layouts, Sigma.js payload builder, and built frontend bundle."""

from __future__ import annotations

import json
import math

import networkx as nx

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import EvidenceRecord, InteractionSign, MoleculeType
from grn_viz.viz.layouts import AVAILABLE_LAYOUTS, compute_layout
from grn_viz.viz.sigma_component import FRONTEND_DIST_DIR
from grn_viz.viz.sigma_payload import build_sigma_payload


def _sample_net() -> GRNNetwork:
    return GRNNetwork(
        [
            EvidenceRecord(
                source="TP53",
                target="CDKN1A",
                effect=InteractionSign.ACTIVATION,
                source_type=MoleculeType.TF,
                target_type=MoleculeType.GENE,
                pmids=("11753601",),
            ),
            EvidenceRecord(
                source="TP53",
                target="CDKN1A",
                effect=InteractionSign.INHIBITION,
                source_type=MoleculeType.TF,
                target_type=MoleculeType.GENE,
                pmids=("16281084",),
            ),
            EvidenceRecord(
                source="TP53",
                target="BCL2",
                effect=InteractionSign.INHIBITION,
                source_type=MoleculeType.TF,
                target_type=MoleculeType.GENE,
            ),
            EvidenceRecord(
                source="TP53",
                target="TP53",
                effect=InteractionSign.ACTIVATION,
                source_type=MoleculeType.TF,
                target_type=MoleculeType.TF,
            ),
            EvidenceRecord(
                source="hsa-miR-21-5p",
                target="BCL2",
                effect=InteractionSign.UNKNOWN,
                source_type=MoleculeType.MIRNA,
                target_type=MoleculeType.GENE,
            ),
        ]
    )


def test_all_layouts_produce_finite_coordinates_without_numpy() -> None:
    g = nx.DiGraph([("TP53", "CDKN1A"), ("TP53", "BCL2"), ("CDKN1A", "CDK2")])
    mol_types = {"TP53": MoleculeType.TF, "CDKN1A": MoleculeType.GENE, "BCL2": MoleculeType.GENE, "CDK2": MoleculeType.GENE}
    for layout in AVAILABLE_LAYOUTS:
        coords = compute_layout(g, layout=layout, molecule_types=mol_types)
        assert set(coords.keys()) == set(g.nodes())
        for x, y in coords.values():
            assert math.isfinite(x) and math.isfinite(y)


def test_sigma_payload_splits_conflicts_handles_self_loops_and_is_json_safe() -> None:
    net = _sample_net()
    payload = build_sigma_payload(
        net,
        layout="layered",
        palette="colorblind_safe",
        selected_pair=("TP53", "CDKN1A"),
    )
    # Roundtrip JSON serializability
    encoded = json.dumps(payload)
    assert encoded

    assert payload["truncated"] is False
    assert payload["visible_nodes"] == 4
    assert payload["visible_edges"] == 4  # 4 unique pairs
    # Conflict pair emits 2 split curved edges, so 5 rendered edges total.
    assert len(payload["edges"]) == 5

    conflict_edges = [
        e for e in payload["edges"] if e["pair_source"] == "TP53" and e["pair_target"] == "CDKN1A"
    ]
    assert len(conflict_edges) == 2
    assert {e["type"] for e in conflict_edges} == {"curved_arrow", "curved_bar"}
    assert conflict_edges[0]["curvature"] == -conflict_edges[1]["curvature"]
    assert all(e["is_selected"] for e in conflict_edges)

    self_loop = next(e for e in payload["edges"] if e["source"] == "TP53" and e["target"] == "TP53")
    assert self_loop["type"] == "curved_arrow"

    inh_edge = next(e for e in payload["edges"] if e["source"] == "TP53" and e["target"] == "BCL2")
    assert inh_edge["type"] == "bar"

    unk_edge = next(
        e for e in payload["edges"] if e["source"] == "hsa-miR-21-5p" and e["target"] == "BCL2"
    )
    assert unk_edge["type"] == "unknown"


def test_sigma_payload_truncation_flag() -> None:
    net = _sample_net()
    payload = build_sigma_payload(net, max_edges=2)
    assert payload["truncated"] is True
    assert payload["total_edges"] == 4
    assert payload["visible_edges"] == 2


def test_sigma_frontend_dist_bundle_exists() -> None:
    index_html = FRONTEND_DIST_DIR / "index.html"
    assert index_html.exists(), "Run `npm run build` inside grn_viz/viz/sigma_component/frontend"
    html_text = index_html.read_text(encoding="utf-8")
    assert "script" in html_text.lower()
    assert "./assets/" in html_text
