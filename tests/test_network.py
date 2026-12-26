"""Tests for GRNNetwork MultiDiGraph behavior, search, filtering, and editing."""

from __future__ import annotations

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign, EvidenceRecord, InteractionSign, MoleculeType


def _sample_records() -> list[EvidenceRecord]:
    return [
        EvidenceRecord(
            source="TP53",
            target="CDKN1A",
            effect=InteractionSign.ACTIVATION,
            database="TRRUST Human",
            source_type=MoleculeType.TF,
            target_type=MoleculeType.GENE,
            pmids=("11753601",),
        ),
        EvidenceRecord(
            source="TP53",
            target="CDKN1A",
            effect=InteractionSign.INHIBITION,
            database="CollecTRI",
            pmids=("99999999",),
        ),
        EvidenceRecord(
            source="CDKN1A",
            target="CDK2",
            effect=InteractionSign.INHIBITION,
            database="TRRUST Human",
            pmids=("22222222",),
        ),
        EvidenceRecord(
            source="TP53",
            target="TP53",
            effect=InteractionSign.ACTIVATION,
            database="TRRUST Human",
        ),
        EvidenceRecord(
            source="MYC",
            target="TP53",
            effect=InteractionSign.UNKNOWN,
            database="RegNetwork Human",
        ),
    ]


def test_multidigraph_preserves_conflicts_and_deduplicates_exact_records() -> None:
    net = GRNNetwork(_sample_records())
    assert net.record_count == 5
    assert net.unique_edge_count == 4

    added, dupes = net.add_records(_sample_records()[:2])
    assert (added, dupes) == (0, 2)

    edges = {(e.source, e.target): e for e in net.aggregated_edges()}
    pair = edges[("TP53", "CDKN1A")]
    assert pair.consensus_sign == ConsensusSign.CONFLICT
    assert pair.has_conflict is True
    assert pair.activation_count == 1
    assert pair.inhibition_count == 1
    assert pair.databases == ("TRRUST Human", "CollecTRI")
    assert pair.pmids == ("11753601", "99999999")


def test_case_insensitive_one_sided_and_pair_search() -> None:
    net = GRNNetwork(_sample_records())
    src_only = net.search_records(source="tp53")
    assert len(src_only) == 3

    tgt_only = net.search_records(target="cdkn1a")
    assert len(tgt_only) == 2

    both = net.search_records(source="myc", target="TP53")
    assert len(both) == 1
    assert both[0].effect == InteractionSign.UNKNOWN

    assert net.search_records() == []


def test_filters_and_k_hop_subgraph() -> None:
    net = GRNNetwork(_sample_records())
    conflicts = net.filter_network(conflicts_only=True)
    assert conflicts.unique_edge_count == 1

    no_unk = net.filter_network(include_unknown=False)
    assert all(r.effect != InteractionSign.UNKNOWN for r in no_unk.records())

    downstream = net.k_hop_subgraph(["TP53"], hops=1, direction="downstream")
    assert set(downstream.node_symbols()) == {"TP53", "CDKN1A"}

    upstream = net.k_hop_subgraph(["tp53"], hops=1, direction="upstream")
    assert set(upstream.node_symbols()) == {"TP53", "MYC"}


def test_editing_original_edges_and_undo_redo() -> None:
    net = GRNNetwork(_sample_records())
    assert net.node_count == 4
    assert net.remove_edge_pair("TP53", "CDKN1A") == 2
    assert net.record_count == 3
    assert net.can_undo is True

    assert net.undo() is True
    assert net.record_count == 5
    assert net.can_redo is True

    assert net.redo() is True
    assert net.record_count == 3

    assert net.add_node("hsa-miR-21", molecule_type=MoleculeType.MIRNA) is True
    assert net.remove_node("hsa-miR-21") is True
    assert net.undo() is True
    assert "hsa-miR-21" in net.node_symbols()
