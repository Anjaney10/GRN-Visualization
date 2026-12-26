"""Tests for canonical schema helpers and bundled dataset loaders."""

from __future__ import annotations

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import (
    ConsensusSign,
    InteractionSign,
    MoleculeType,
    infer_molecule_type,
    normalize_effect,
    parse_citations,
)
from grn_viz.data.loaders import load_dataset_by_name, load_delimited_text


def test_normalize_effect_variants() -> None:
    assert normalize_effect("1") == (InteractionSign.ACTIVATION, True)
    assert normalize_effect("activation") == (InteractionSign.ACTIVATION, True)
    assert normalize_effect("+1") == (InteractionSign.ACTIVATION, True)
    assert normalize_effect("2") == (InteractionSign.INHIBITION, True)
    assert normalize_effect("-1") == (InteractionSign.INHIBITION, True)
    assert normalize_effect("repression") == (InteractionSign.INHIBITION, True)
    assert normalize_effect("0") == (InteractionSign.UNKNOWN, True)
    assert normalize_effect("") == (InteractionSign.UNKNOWN, True)
    assert normalize_effect(float("nan")) == (InteractionSign.UNKNOWN, True)
    assert normalize_effect("1.0") == (InteractionSign.ACTIVATION, True)
    assert normalize_effect("#NAME?") == (InteractionSign.UNKNOWN, False)


def test_parse_citations_separates_pmids_dois_and_notes() -> None:
    pmids, dois, other = parse_citations(
        "11753601; 9916993, PMID:11753601 https://doi.org/10.1038/srep11432 custom_ref"
    )
    assert pmids == ("11753601", "9916993")
    assert dois == ("10.1038/srep11432",)
    assert other == ("custom_ref",)


def test_infer_molecule_type_conservative() -> None:
    assert infer_molecule_type("hsa-miR-21-5p") == MoleculeType.MIRNA
    assert infer_molecule_type("mmu-let-7a") == MoleculeType.MIRNA
    assert infer_molecule_type("hsa_circ_0001234") == MoleculeType.CIRCRNA
    assert infer_molecule_type("TP53", default=MoleculeType.TF) == MoleculeType.TF


def test_load_trrust_preserves_unknown_and_conflicts() -> None:
    result = load_dataset_by_name("TRRUST Human")
    assert result.row_count == 9396
    assert result.skipped_rows == 0
    assert result.issues == []

    unknown_count = sum(1 for r in result.records if r.effect == InteractionSign.UNKNOWN)
    act_count = sum(1 for r in result.records if r.effect == InteractionSign.ACTIVATION)
    inh_count = sum(1 for r in result.records if r.effect == InteractionSign.INHIBITION)
    assert (unknown_count, act_count, inh_count) == (4325, 3149, 1922)

    net = GRNNetwork(result.records)
    summary = net.summary()
    assert summary["nodes"] == 2862
    assert summary["unique_edges"] == 8427
    assert summary["unknown_edges"] > 3000
    assert summary["conflict_edges"] > 0

    # Verify ABL1 -> JUN conflicting records are both retained
    abl1_jun = net.get_pair_evidence("ABL1", "JUN")
    effects = {r.effect for r in abl1_jun}
    assert InteractionSign.ACTIVATION in effects
    assert InteractionSign.INHIBITION in effects

    # Verify AHR -> CYP1A1 carries Activation, Inhibition, and Unknown PMIDs
    ahr_cyp = {
        (e.source, e.target): e for e in net.aggregated_edges()
    }[("AHR", "CYP1A1")]
    assert ahr_cyp.consensus_sign == ConsensusSign.CONFLICT
    assert ahr_cyp.activation_count >= 1
    assert ahr_cyp.inhibition_count >= 1
    assert ahr_cyp.unknown_count >= 1
    assert len(ahr_cyp.pmids) >= 3


def test_load_regnetwork_flags_corrupted_excel_token() -> None:
    result = load_dataset_by_name("RegNetwork Human")
    assert result.row_count == 3954
    assert result.skipped_rows == 0
    assert len(result.issues) == 1
    issue = result.issues[0]
    assert issue.line_number == 2575
    assert issue.raw_value == "#NAME?"
    assert "PGAM5" in issue.message and "DNM1L" in issue.message

    net = GRNNetwork(result.records)
    pgam = net.get_pair_evidence("PGAM5", "DNM1L")
    assert len(pgam) == 1
    assert pgam[0].effect == InteractionSign.UNKNOWN


def test_load_delimited_text_csv_and_header_aliases() -> None:
    csv_text = (
        "Regulator,Gene,Regulation,PMID,Species\n"
        "Tp53,Cdkn1a,activates,12345;67890,mouse\n"
        "mmu-miR-21a-5p,Pten,repression,10.1000/xyz123,mmu\n"
    )
    result = load_delimited_text(csv_text, dataset_name="Custom CSV")
    assert result.row_count == 2
    assert result.issues == []
    assert result.records[0].species.value == "mouse"
    assert result.records[0].effect == InteractionSign.ACTIVATION
    assert result.records[0].pmids == ("12345", "67890")
    assert result.records[1].source_type == MoleculeType.MIRNA
    assert result.records[1].dois == ("10.1000/xyz123",)
