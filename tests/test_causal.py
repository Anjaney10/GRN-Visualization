"""Tests for Phase 3 causal evidence tiers, signed paths/motifs, inference, and perturbation."""

from __future__ import annotations

import math

from grn_viz.causal import (
    assess_network_evidence,
    benjamini_hochberg,
    detect_regulatory_motifs,
    find_signed_paths,
    infer_network_from_expression,
    inferred_links_to_records,
    parse_de_table,
    parse_expression_matrix,
    promote_validated_records,
    simulate_perturbation,
    summarize_cascade_coherence,
    summarize_conflicts,
    validate_with_perturbation_data,
)
from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign, EvidenceRecord, EvidenceTier, InteractionSign


def test_evidence_tier_ranking_and_conflict_penalty() -> None:
    net = GRNNetwork(
        [
            EvidenceRecord(
                source="TF1",
                target="G_INT",
                effect=InteractionSign.ACTIVATION,
                database="KnockTF",
                evidence_tier=EvidenceTier.INTERVENTIONAL,
                pmids=("1",),
            ),
            EvidenceRecord(
                source="TF1",
                target="G_CUR",
                effect=InteractionSign.ACTIVATION,
                database="TRRUST",
                evidence_tier=EvidenceTier.CURATED_LITERATURE,
                pmids=("2",),
            ),
            EvidenceRecord(
                source="TF1",
                target="G_CONF",
                effect=InteractionSign.ACTIVATION,
                database="TRRUST",
                evidence_tier=EvidenceTier.CURATED_LITERATURE,
            ),
            EvidenceRecord(
                source="TF1",
                target="G_CONF",
                effect=InteractionSign.INHIBITION,
                database="CollecTRI",
                evidence_tier=EvidenceTier.CURATED_LITERATURE,
            ),
            EvidenceRecord(
                source="TF1",
                target="G_INF",
                effect=InteractionSign.ACTIVATION,
                database="Inferred",
                evidence_tier=EvidenceTier.STATISTICAL_INFERRED,
            ),
        ]
    )
    ranked = assess_network_evidence(net)
    score_map = {r.target: r for r in ranked}
    assert score_map["G_INT"].strength_score > score_map["G_CUR"].strength_score
    assert score_map["G_CUR"].strength_score > score_map["G_CONF"].strength_score
    assert score_map["G_CUR"].strength_score > score_map["G_INF"].strength_score
    assert score_map["G_CONF"].has_conflict is True
    assert len(summarize_conflicts(net)) == 1


def test_signed_paths_coherence_and_conflict_ambiguity() -> None:
    net = GRNNetwork(
        [
            # Coherent C1-FFL: A -> B -> C (+), A -> C (+)
            EvidenceRecord("A", "B", InteractionSign.ACTIVATION),
            EvidenceRecord("B", "C", InteractionSign.ACTIVATION),
            EvidenceRecord("A", "C", InteractionSign.ACTIVATION),
            # Incoherent branch: A -> D (-) -> C (+) => (-)
            EvidenceRecord("A", "D", InteractionSign.INHIBITION),
            EvidenceRecord("D", "C", InteractionSign.ACTIVATION),
            # Ambiguous conflict path: A -> E (+/-) -> C (+)
            EvidenceRecord("A", "E", InteractionSign.ACTIVATION, database="DB1"),
            EvidenceRecord("A", "E", InteractionSign.INHIBITION, database="DB2"),
            EvidenceRecord("E", "C", InteractionSign.ACTIVATION),
        ]
    )
    paths = find_signed_paths(net, "A", "C", max_depth=3)
    by_nodes = {p.nodes: p for p in paths}
    assert by_nodes[("A", "C")].net_sign == "activation"
    assert by_nodes[("A", "B", "C")].net_sign == "activation"
    assert by_nodes[("A", "D", "C")].net_sign == "inhibition"
    assert by_nodes[("A", "E", "C")].net_sign == "ambiguous_conflict"

    summary = summarize_cascade_coherence("A", "C", paths)
    assert summary.coherence == "incoherent"
    assert summary.activation_paths == 2
    assert summary.inhibition_paths == 1
    assert summary.ambiguous_paths == 1


def test_motif_detection_autoreg_toggle_switch_and_ffls() -> None:
    net = GRNNetwork(
        [
            # Positive autoregulation
            EvidenceRecord("A", "A", InteractionSign.ACTIVATION),
            # Double-negative toggle switch: X -| Y and Y -| X
            EvidenceRecord("X", "Y", InteractionSign.INHIBITION),
            EvidenceRecord("Y", "X", InteractionSign.INHIBITION),
            # I1-FFL: A -> B, B -| C, A -> C
            EvidenceRecord("A", "B", InteractionSign.ACTIVATION),
            EvidenceRecord("B", "C", InteractionSign.INHIBITION),
            EvidenceRecord("A", "C", InteractionSign.ACTIVATION),
        ]
    )
    motifs = detect_regulatory_motifs(net)
    assert len(motifs.autoregulation) == 1
    assert motifs.autoregulation[0]["Motif"] == "Positive autoregulation"
    assert len(motifs.feedback_loops_2) == 1
    assert "toggle switch" in motifs.feedback_loops_2[0]["Motif"].lower()
    assert len(motifs.feed_forward_loops) == 1
    assert motifs.feed_forward_loops[0]["Motif"] == "I1-FFL (incoherent)"


def test_expression_inference_partial_filters_indirect_link_and_lag1() -> None:
    # Construct chain X -> M -> Y where Y = M + small noise and X = M + noise,
    # so direct X-Y correlation vanishes when conditioned on M!
    xs = [float(i) for i in range(1, 13)]
    ms = [x + (0.05 if i % 2 else -0.05) for i, x in enumerate(xs)]
    ys = [m + (0.04 if i % 3 == 0 else -0.04) for i, m in enumerate(ms)]
    neg = [-x for x in xs]

    tsv = "\n".join(
        [
            "Gene\t" + "\t".join(f"S{i}" for i in range(12)),
            "X\t" + "\t".join(f"{v:.4f}" for v in xs),
            "M\t" + "\t".join(f"{v:.4f}" for v in ms),
            "Y\t" + "\t".join(f"{v:.4f}" for v in ys),
            "NEG\t" + "\t".join(f"{v:.4f}" for v in neg),
        ]
    )
    matrix = parse_expression_matrix(tsv, genes_as_rows=True)
    assert matrix.gene_count == 4 and matrix.sample_count == 12

    links_pearson = infer_network_from_expression(
        matrix,
        method="pearson",
        regulators=["X", "M"],
        min_abs_corr=0.8,
        max_fdr=0.05,
    )
    pairs_pearson = {(l.source, l.target) for l in links_pearson}
    assert ("X", "Y") in pairs_pearson
    assert ("X", "NEG") in pairs_pearson

    # Partial correlation conditioned on M drops X -> Y below threshold!
    links_partial = infer_network_from_expression(
        matrix,
        method="partial_pearson",
        regulators=["X", "M"],
        min_abs_corr=0.5,
        max_fdr=0.05,
    )
    pairs_partial = {(l.source, l.target) for l in links_partial}
    assert ("X", "Y") not in pairs_partial

    records = inferred_links_to_records(links_pearson, has_prior_regulators=True)
    assert all(r.evidence_tier == EvidenceTier.STATISTICAL_INFERRED for r in records)
    neg_rec = next(r for r in records if r.source == "X" and r.target == "NEG")
    assert neg_rec.effect == InteractionSign.INHIBITION

    # BH FDR monotonicity check
    qs = benjamini_hochberg([0.001, 0.02, 0.04, 0.8])
    assert qs[0] <= qs[1] <= qs[2] <= qs[3]
    assert all(0.0 <= q <= 1.0 for q in qs)

    # Time-series lag-1: lead(t) == lag(t+1)
    lead = [math.sin(i * 0.7) for i in range(14)]
    lag = [0.0] + lead[:-1]
    lag_tsv = "\n".join(
        [
            "Gene\t" + "\t".join(f"T{i}" for i in range(14)),
            "LEAD\t" + "\t".join(f"{v:.5f}" for v in lead),
            "LAG\t" + "\t".join(f"{v:.5f}" for v in lag),
        ]
    )
    lag_links = infer_network_from_expression(
        parse_expression_matrix(lag_tsv),
        method="lag1_pearson",
        min_abs_corr=0.9,
        max_fdr=0.05,
    )
    assert any(l.source == "LEAD" and l.target == "LAG" for l in lag_links)


def test_perturbation_simulation_and_de_validation() -> None:
    net = GRNNetwork(
        [
            EvidenceRecord("TP53", "CDKN1A", InteractionSign.ACTIVATION),
            EvidenceRecord("TP53", "BCL2", InteractionSign.INHIBITION),
            EvidenceRecord("CDKN1A", "CDK2", InteractionSign.INHIBITION),
            EvidenceRecord("TP53", "MIX", InteractionSign.ACTIVATION, database="DB1"),
            EvidenceRecord("TP53", "MIX", InteractionSign.INHIBITION, database="DB2"),
        ]
    )

    sim = simulate_perturbation(net, {"tp53": -1.0}, steps=3, damping=0.7, conflict_mode="exclude")
    by_gene = {r.gene: r for r in sim.results}
    # KO of TP53 -> CDKN1A down, BCL2 up, CDK2 up (double inhibition sign flip!)
    assert by_gene["CDKN1A"].direction == "down"
    assert by_gene["BCL2"].direction == "up"
    assert by_gene["CDK2"].direction == "up"
    assert "MIX" not in by_gene  # excluded in strict conflict mode

    de_tsv = (
        "gene\tlog2fc\tpadj\n"
        "CDKN1A\t-2.1\t0.0001\n"   # concordant (activated by TP53, down on KO)
        "BCL2\t-1.4\t0.002\n"      # discordant (inhibited by TP53, expected up on KO)
        "MIX\t1.5\t0.001\n"        # untested_sign (conflict edge)
    )
    de_map = parse_de_table(de_tsv)
    val = validate_with_perturbation_data(net, "TP53", de_map, perturbation_kind="knockout")
    assert val.concordant == 1
    assert val.discordant == 1
    assert val.untested_sign == 1
    assert val.sign_concordance == 0.5

    promoted = promote_validated_records(val)
    assert len(promoted) == 1
    assert promoted[0].target == "CDKN1A"
    assert promoted[0].evidence_tier == EvidenceTier.INTERVENTIONAL
    assert promoted[0].effect == InteractionSign.ACTIVATION
