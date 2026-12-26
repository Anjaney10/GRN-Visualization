"""Deterministic pure-Python graph layouts for GRN visualization.

Avoids requiring ``numpy`` for default layouts so core tests and lightweight
deployments work cleanly everywhere. Uses ``nx.spring_layout`` when ``numpy``
is available and the user selects ``"spring"``.
"""

from __future__ import annotations

import math

import networkx as nx

from grn_viz.core.schema import MoleculeType

AVAILABLE_LAYOUTS = ("layered", "radial", "circular", "spring")
_REGULATOR_TYPES = {MoleculeType.TF, MoleculeType.MIRNA, MoleculeType.LNCRNA, MoleculeType.CIRCRNA}


def _circular_layout(nodes: list[str], radius: float = 10.0) -> dict[str, tuple[float, float]]:
    n = len(nodes)
    if n == 0:
        return {}
    if n == 1:
        return {nodes[0]: (0.0, 0.0)}
    return {
        node: (
            radius * math.cos(2.0 * math.pi * idx / n - math.pi / 2.0),
            radius * math.sin(2.0 * math.pi * idx / n - math.pi / 2.0),
        )
        for idx, node in enumerate(sorted(nodes))
    }


def _radial_layout(graph: nx.DiGraph, nodes: list[str]) -> dict[str, tuple[float, float]]:
    if len(nodes) <= 1:
        return _circular_layout(nodes, radius=0.0)

    in_deg = dict(graph.in_degree())
    out_deg = dict(graph.out_degree())

    hubs: list[str] = []
    middle: list[str] = []
    leaves: list[str] = []

    for node in sorted(nodes):
        if out_deg.get(node, 0) > 0 and in_deg.get(node, 0) == 0:
            hubs.append(node)
        elif out_deg.get(node, 0) > 0:
            middle.append(node)
        else:
            leaves.append(node)

    # Sort each tier by descending out-degree for clean grouping.
    hubs.sort(key=lambda n: (-out_deg.get(n, 0), n))
    middle.sort(key=lambda n: (-out_deg.get(n, 0), -in_deg.get(n, 0), n))
    leaves.sort(key=lambda n: (-in_deg.get(n, 0), n))

    rings = [r for r in (hubs, middle, leaves) if r]
    pos: dict[str, tuple[float, float]] = {}
    for ring_idx, ring_nodes in enumerate(rings):
        count = len(ring_nodes)
        if ring_idx == 0 and count == 1 and len(rings) > 1:
            pos[ring_nodes[0]] = (0.0, 0.0)
            continue
        base_radius = (ring_idx + 1) * max(4.0, len(ring_nodes) * 0.28)
        for idx, node in enumerate(ring_nodes):
            # Split very large leaf rings into two concentric circles for readability.
            if ring_idx == len(rings) - 1 and count > 60:
                sub_radius = base_radius + (2.2 if idx % 2 else 0.0)
            else:
                sub_radius = base_radius
            angle = 2.0 * math.pi * idx / count - math.pi / 2.0 + (ring_idx * 0.17)
            pos[node] = (sub_radius * math.cos(angle), sub_radius * math.sin(angle))
    return pos


def _layered_layout(
    graph: nx.DiGraph,
    nodes: list[str],
    molecule_types: dict[str, MoleculeType],
) -> dict[str, tuple[float, float]]:
    if len(nodes) <= 1:
        return _circular_layout(nodes, radius=0.0)

    in_deg = dict(graph.in_degree())
    out_deg = dict(graph.out_degree())

    top: list[str] = []
    mid: list[str] = []
    bottom: list[str] = []

    for node in sorted(nodes):
        od = out_deg.get(node, 0)
        ind = in_deg.get(node, 0)
        mtype = molecule_types.get(node, MoleculeType.UNKNOWN)
        if (od > 0 and ind == 0) or (od > ind and mtype in _REGULATOR_TYPES and ind <= 1):
            top.append(node)
        elif od > 0:
            mid.append(node)
        else:
            bottom.append(node)

    # Ensure non-empty layers collapse gracefully without blank vertical bands.
    layers = [layer for layer in (top, mid, bottom) if layer]
    if len(layers) == 1:
        return _radial_layout(graph, nodes)

    pos: dict[str, tuple[float, float]] = {}
    max_width = max(len(layer) for layer in layers)
    x_span = max(12.0, min(60.0, max_width * 1.4))
    y_step = max(7.0, x_span * 0.28)

    for layer_idx, layer in enumerate(layers):
        layer.sort(key=lambda n: (-(out_deg.get(n, 0) + in_deg.get(n, 0)), n))
        # Wrap wide layers into staggered rows so labels stay separated.
        per_row = max(12, int(math.sqrt(len(layer)) * 2.2)) if len(layer) > 28 else len(layer)
        rows = [layer[i : i + per_row] for i in range(0, len(layer), per_row)]
        base_y = (len(layers) - 1 - layer_idx) * y_step
        for r_idx, row in enumerate(rows):
            count = len(row)
            row_span = x_span * (min(1.0, max(0.35, count / max(1, max_width))))
            y_val = base_y - r_idx * 3.0
            for c_idx, node in enumerate(row):
                if count == 1:
                    x_val = 0.0
                else:
                    x_val = -row_span / 2.0 + (c_idx / (count - 1)) * row_span
                # Subtle sinusoidal vertical offset breaks collinear edge overlap.
                y_jitter = 0.65 * math.sin(c_idx * 1.3) if count > 4 else 0.0
                pos[node] = (x_val, y_val + y_jitter)
    return pos


def compute_layout(
    graph: nx.DiGraph,
    *,
    layout: str = "layered",
    molecule_types: dict[str, MoleculeType] | None = None,
) -> dict[str, tuple[float, float]]:
    """Compute deterministic ``(x, y)`` coordinates for every node in ``graph``."""
    nodes = sorted(graph.nodes())
    if not nodes:
        return {}
    mol_map = molecule_types or {}

    chosen = layout.lower().strip()
    if chosen == "circular":
        return _circular_layout(nodes)
    if chosen == "radial":
        return _radial_layout(graph, nodes)
    if chosen == "spring":
        try:
            raw = nx.spring_layout(graph, seed=42, k=1.4 / max(1.0, math.sqrt(len(nodes)) / 3.0))
            return {node: (float(xy[0]) * 18.0, float(xy[1]) * 18.0) for node, xy in raw.items()}
        except ModuleNotFoundError:
            return _radial_layout(graph, nodes)
    return _layered_layout(graph, nodes, mol_map)
