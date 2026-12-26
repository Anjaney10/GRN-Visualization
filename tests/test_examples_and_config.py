"""Tests verifying Phase 5 demo datasets, Streamlit config, and CI presence."""

from __future__ import annotations

import tomllib
from pathlib import Path

from grn_viz.analytics import score_regulon_activity
from grn_viz.causal import (
    infer_network_from_expression,
    parse_de_table,
    parse_expression_matrix,
    validate_with_perturbation_data,
)
from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import MoleculeType
from grn_viz.data.loaders import load_dataset_by_name
from grn_viz.data.remote_datasets import load_regnetwork_2025_file

REPO_ROOT = Path(__file__).resolve().parents[1]


def test_demo_expression_matrix_runs_partial_inference() -> None:
    text = (REPO_ROOT / "examples" / "demo_expression_matrix.tsv").read_text(encoding="utf-8")
    matrix = parse_expression_matrix(text, genes_as_rows=True)
    assert matrix.gene_count == 10 and matrix.sample_count == 12

    links_spearman = infer_network_from_expression(
        matrix,
        method="spearman",
        regulators=["TP53", "MYC", "STAT3"],
        min_abs_corr=0.7,
        max_fdr=0.05,
    )
    pairs = {(l.source, l.target) for l in links_spearman}
    assert ("TP53", "CDKN1A") in pairs
    assert ("TP53", "BCL2") in pairs
    assert ("MYC", "CDK2") in pairs
    assert ("STAT3", "SOCS3") in pairs
    assert not any(tgt.startswith("NOISE") for _, tgt in pairs)

    # First-order partial correlation retains the independent MYC -> CDK2 axis!
    links_partial = infer_network_from_expression(
        matrix,
        method="partial_pearson",
        regulators=["MYC", "TP53", "STAT3"],
        min_abs_corr=0.8,
        max_fdr=0.05,
    )
    assert any(l.source == "MYC" and l.target == "CDK2" for l in links_partial)


def test_demo_ko_de_validates_against_real_trrust_tp53() -> None:
    tr = load_dataset_by_name("TRRUST Human")
    net = GRNNetwork(tr.records)
    de_text = (REPO_ROOT / "examples" / "demo_tp53_ko_de.tsv").read_text(encoding="utf-8")
    de_map = parse_de_table(de_text)

    val = validate_with_perturbation_data(net, "TP53", de_map, perturbation_kind="knockout")
    assert val.concordant >= 5
    assert val.sign_concordance is not None and val.sign_concordance > 0.6

    act = score_regulon_activity(net, de_map, min_targets=3, fdr_threshold=0.05)
    assert any(r.regulator == "TP53" and r.inferred_state == "repressed" for r in act)


def test_demo_regnetwork_2025_ncrna_file_parses_cleanly() -> None:
    res = load_regnetwork_2025_file(REPO_ROOT / "examples" / "demo_regnetwork_2025_ncrna.tsv")
    assert res.row_count == 8
    assert res.issues == []
    types = {r.source_type for r in res.records} | {r.target_type for r in res.records}
    assert {MoleculeType.TF, MoleculeType.MIRNA, MoleculeType.LNCRNA, MoleculeType.CIRCRNA}.issubset(types)


def test_streamlit_config_and_ci_files_valid() -> None:
    cfg_path = REPO_ROOT / ".streamlit" / "config.toml"
    cfg = tomllib.loads(cfg_path.read_text(encoding="utf-8"))
    assert cfg["browser"]["gatherUsageStats"] is False
    assert cfg["server"]["headless"] is True
    assert (REPO_ROOT / ".github" / "workflows" / "ci.yml").exists()
