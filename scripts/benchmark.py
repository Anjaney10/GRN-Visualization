"""Reproducible stress benchmark for GRN-Visualization core, layouts, and exports.

Run with:
    python scripts/benchmark.py
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grn_viz.analytics import compute_centrality_table, detect_communities
from grn_viz.causal import detect_regulatory_motifs, simulate_perturbation
from grn_viz.core import EvidenceRecord, GRNNetwork, InteractionSign
from grn_viz.data import load_dataset_by_name
from grn_viz.io import export_cx2, export_svg
from grn_viz.viz.sigma_payload import build_sigma_payload


def _synthetic_network(n_nodes: int, n_edges: int, seed: int = 42) -> GRNNetwork:
    rng = random.Random(seed)
    nodes = [f"G{i:04d}" for i in range(n_nodes)]
    # Preferential hub bias to mirror real TF-target degree skew.
    hub_pool = nodes[: max(10, n_nodes // 10)]
    records: list[EvidenceRecord] = []
    seen: set[tuple[str, str, int]] = set()
    while len(records) < n_edges:
        src = rng.choice(hub_pool) if rng.random() < 0.75 else rng.choice(nodes)
        tgt = rng.choice(nodes)
        sign_val = rng.choice((1, 2, 0))
        key = (src, tgt, sign_val)
        if key in seen:
            continue
        seen.add(key)
        records.append(
            EvidenceRecord(
                source=src,
                target=tgt,
                effect=InteractionSign(sign_val),
                database="Synthetic",
                pmids=(str(10000000 + rng.randint(0, 999999)),),
            )
        )
    return GRNNetwork(records)


def _timed(label: str, fn):
    t0 = time.perf_counter()
    res = fn()
    dt = (time.perf_counter() - t0) * 1000.0
    print(f"  {label:<32} {dt:8.1f} ms")
    return res


def _bench_one(name: str, net: GRNNetwork, *, max_viz_edges: int = 3000) -> None:
    s = net.summary()
    print(
        f"\n[{name}] nodes={s['nodes']} unique_edges={s['unique_edges']} "
        f"records={s['evidence_records']} conflicts={s['conflict_edges']}"
    )
    payload = _timed(
        f"build_sigma_payload(cap={max_viz_edges})",
        lambda: build_sigma_payload(net, layout="layered", max_edges=max_viz_edges),
    )
    raw_json = _timed("json.dumps(payload)", lambda: json.dumps(payload))
    print(f"  {'payload JSON size':<32} {len(raw_json) / 1024:8.1f} KiB")
    _timed("detect_regulatory_motifs(500)", lambda: detect_regulatory_motifs(net, max_ffls=500))
    first_node = net.node_symbols()[0]
    _timed("simulate_perturbation(3 steps)", lambda: simulate_perturbation(net, {first_node: -1.0}, steps=3))
    _timed("compute_centrality_table", lambda: compute_centrality_table(net))
    _timed("detect_communities", lambda: detect_communities(net))
    _timed("export_cx2", lambda: export_cx2(net))
    _timed("export_svg(cap=400)", lambda: export_svg(net, max_edges=400))


def main() -> None:
    t0 = time.perf_counter()
    tr = load_dataset_by_name("TRRUST Human")
    rn = load_dataset_by_name("RegNetwork Human")
    real_net = GRNNetwork(tr.records + rn.records)
    print(f"Loaded bundled TRRUST + RegNetwork in {(time.perf_counter() - t0) * 1000:.1f} ms")
    _bench_one("Real TRRUST + RegNetwork", real_net, max_viz_edges=3000)

    for n_nodes, n_edges in ((600, 5000), (1200, 10000), (2000, 20000)):
        net = _synthetic_network(n_nodes, n_edges)
        _bench_one(f"Synthetic {n_edges // 1000}k", net, max_viz_edges=3000)


if __name__ == "__main__":
    main()
