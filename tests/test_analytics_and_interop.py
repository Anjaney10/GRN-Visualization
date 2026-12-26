"""Tests for Phase 4 analytics (topology, TF activity, diff) and interop exports."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET

from grn_viz.analytics import (
    compare_databases,
    compute_centrality_table,
    detect_communities,
    score_regulon_activity,
)
from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import EvidenceRecord, InteractionSign, MoleculeType
from grn_viz.io import (
    export_cx2,
    export_gml,
    export_graphml,
    export_sif,
    export_svg,
)
from grn_viz.viz.sigma_payload import build_sigma_payload


def test_centrality_pagerank_roles_and_communities() -> None:
    net = GRNNetwork(
        [
            # Community 0: TF_A hub regulating T1, T2, T3
            EvidenceRecord("TF_A", "T1", InteractionSign.ACTIVATION, source_type=MoleculeType.TF),
            EvidenceRecord("TF_A", "T2", InteractionSign.ACTIVATION, source_type=MoleculeType.TF),
            EvidenceRecord("TF_A", "T3", InteractionSign.INHIBITION, source_type=MoleculeType.TF),
            EvidenceRecord("T1", "T2", InteractionSign.ACTIVATION),
            # Separate component / Community 1: TF_B <-> TF_C cycle -> T4
            EvidenceRecord("TF_B", "TF_C", InteractionSign.ACTIVATION),
            EvidenceRecord("TF_C", "TF_B", InteractionSign.INHIBITION),
            EvidenceRecord("TF_C", "T4", InteractionSign.ACTIVATION),
        ]
    )
    rows = compute_centrality_table(net)
    by_sym = {r.symbol: r for r in rows}
    assert by_sym["TF_A"].role == "master_regulator"
    assert by_sym["T1"].role == "relay_hub"
    assert by_sym["T3"].role == "target"
    assert by_sym["TF_B"].scc_size == 2
    assert by_sym["TF_C"].scc_size == 2
    assert abs(sum(r.pagerank for r in rows) - 1.0) < 0.01

    assign, comms = detect_communities(net)
    assert len(comms) >= 2
    assert assign["TF_A"] != assign["TF_B"]


def test_regulon_activity_scoring_and_sigma_overlay() -> None:
    net = GRNNetwork(
        [
            EvidenceRecord("ACT_TF", "G1", InteractionSign.ACTIVATION),
            EvidenceRecord("ACT_TF", "G2", InteractionSign.ACTIVATION),
            EvidenceRecord("ACT_TF", "G3", InteractionSign.INHIBITION),
            EvidenceRecord("REP_TF", "G4", InteractionSign.ACTIVATION),
            EvidenceRecord("REP_TF", "G5", InteractionSign.ACTIVATION),
            EvidenceRecord("REP_TF", "G6", InteractionSign.INHIBITION),
        ]
    )
    de = {
        "G1": (2.5, 0.001),
        "G2": (2.3, 0.001),
        "G3": (-2.4, 0.001),
        "G4": (-2.1, 0.001),
        "G5": (-2.3, 0.001),
        "G6": (2.0, 0.001),
    }
    scored = score_regulon_activity(net, de, min_targets=3, fdr_threshold=0.05)
    by_reg = {r.regulator: r for r in scored}
    assert by_reg["ACT_TF"].inferred_state == "active"
    assert by_reg["ACT_TF"].weighted_mean_score > 2.0
    assert by_reg["REP_TF"].inferred_state == "repressed"
    assert by_reg["REP_TF"].weighted_mean_score < -2.0

    payload = build_sigma_payload(
        net,
        activity_scores={r.regulator: r.weighted_mean_score for r in scored},
    )
    node_colors = {n["key"]: n["color"] for n in payload["nodes"]}
    assert node_colors["ACT_TF"] != node_colors["REP_TF"]
    assert node_colors["G1"] == "#CBD5E1"


def test_database_diff_detects_agree_conflict_and_uniques() -> None:
    net = GRNNetwork(
        [
            EvidenceRecord("A", "B", InteractionSign.ACTIVATION, database="DB_A"),
            EvidenceRecord("A", "B", InteractionSign.ACTIVATION, database="DB_B"),
            EvidenceRecord("A", "C", InteractionSign.ACTIVATION, database="DB_A"),
            EvidenceRecord("A", "C", InteractionSign.INHIBITION, database="DB_B"),
            EvidenceRecord("A", "D", InteractionSign.ACTIVATION, database="DB_A"),
            EvidenceRecord("B", "E", InteractionSign.INHIBITION, database="DB_B"),
        ]
    )
    diff = compare_databases(net, "DB_A", "DB_B")
    assert diff.shared_agree == 1
    assert diff.shared_conflict == 1
    assert diff.only_a == 1
    assert diff.only_b == 1
    assert diff.jaccard_similarity == 0.5
    assert diff.sign_agreement_rate == 0.5


def test_interop_exports_graphml_gml_sif_cx2_and_svg() -> None:
    net = GRNNetwork(
        [
            EvidenceRecord("TP53", "CDKN1A", InteractionSign.ACTIVATION, pmids=("11753601",)),
            EvidenceRecord("TP53", "CDKN1A", InteractionSign.INHIBITION, dois=("10.1000/x",)),
            EvidenceRecord("TP53", "BCL2", InteractionSign.INHIBITION),
            EvidenceRecord("TP53", "TP53", InteractionSign.ACTIVATION),
            EvidenceRecord("MYC", "TP53", InteractionSign.UNKNOWN),
        ]
    )
    # GraphML valid XML
    gml_xml = export_graphml(net)
    root = ET.fromstring(gml_xml)
    assert root.tag.endswith("graphml")
    assert "CDKN1A" in gml_xml

    # GML
    gml_txt = export_gml(net)
    assert "graph [" in gml_txt and 'consensus_sign "conflict"' in gml_txt

    # SIF
    sif = export_sif(net)
    assert "TP53\tconflict\tCDKN1A" in sif
    assert "TP53\tinhibition\tBCL2" in sif

    # CX2 valid JSON structure
    cx2 = json.loads(export_cx2(net, network_name="Test GRN"))
    assert cx2[0]["CXVersion"] == "2.0"
    nodes_aspect = next(item["nodes"] for item in cx2 if "nodes" in item)
    edges_aspect = next(item["edges"] for item in cx2 if "edges" in item)
    assert len(nodes_aspect) == 4
    assert len(edges_aspect) == 4

    # SVG valid XML with T-bar markers, arrowheads, and escaped labels
    svg = export_svg(net, layout="layered", palette="colorblind_safe")
    svg_root = ET.fromstring(svg)
    assert svg_root.tag.endswith("svg")
    assert "TP53" in svg and "marker-end=" in svg and "<rect x=\"2.2\"" in svg
