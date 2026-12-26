"""In-memory PyVis fallback renderer (temporary until Phase 2 Sigma.js WebGL).

Fixes the legacy bugs:
- ``notebook=False`` (no Jupyter runtime injection)
- Returns HTML directly via ``generate_html()`` (no shared ``network.html`` file)
- Renders Unknown (0) edges as dashed gray instead of dropping them
- Renders conflicting Activation + Inhibition pairs distinctly in purple
- HTML-escapes all labels and tooltips
- Disables expensive node/edge shadows and computes deterministic coordinates
"""

from __future__ import annotations

import html
import json
import math

import networkx as nx
from pyvis.network import Network

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import ConsensusSign, MoleculeType

PALETTES: dict[str, dict[str, str]] = {
    "classic": {
        "activation": "#D62728",
        "inhibition": "#1F77B4",
        "unknown": "#7F7F7F",
        "conflict": "#8E44AD",
    },
    "colorblind_safe": {
        "activation": "#009E73",
        "inhibition": "#D55E00",
        "unknown": "#7F7F7F",
        "conflict": "#CC79A7",
    },
}

_NODE_COLORS: dict[MoleculeType, tuple[str, str]] = {
    MoleculeType.TF: ("#2B7CE9", "#D2E5FF"),
    MoleculeType.GENE: ("#4A5568", "#EDF2F7"),
    MoleculeType.MIRNA: ("#B7791F", "#FEFCBF"),
    MoleculeType.LNCRNA: ("#2F855A", "#C6F6D5"),
    MoleculeType.CIRCRNA: ("#9B2C2C", "#FED7D7"),
    MoleculeType.UNKNOWN: ("#2B7CE9", "#D2E5FF"),
}


def render_pyvis_html(
    network: GRNNetwork,
    *,
    height: str = "680px",
    palette: str = "classic",
    max_edges: int = 1000,
    cdn_resources: str = "remote",
) -> tuple[str, bool]:
    """Render ``network`` to a standalone HTML string without writing to disk.

    Returns ``(html_content, was_truncated)``.
    """
    colors = PALETTES.get(palette, PALETTES["classic"])
    edges = network.aggregated_edges()
    was_truncated = len(edges) > max_edges
    visible_edges = edges[:max_edges] if was_truncated else edges

    visible_nodes: set[str] = set()
    for edge in visible_edges:
        visible_nodes.add(edge.source)
        visible_nodes.add(edge.target)
    if not visible_nodes:
        visible_nodes.update(network.node_symbols())

    layout_graph = nx.DiGraph()
    for sym in sorted(visible_nodes):
        layout_graph.add_node(sym)
    for edge in visible_edges:
        layout_graph.add_edge(edge.source, edge.target)

    # Deterministic layout coordinates so physics can stay disabled cleanly.
    # Falls back to a pure-Python circular layout if numpy is not installed.
    pos: dict[str, tuple[float, float]] = {}
    nodes_sorted = sorted(visible_nodes)
    if nodes_sorted:
        try:
            raw_pos = nx.spring_layout(layout_graph, seed=42, k=1.2)
            pos = {node: (float(coords[0]), float(coords[1])) for node, coords in raw_pos.items()}
        except ModuleNotFoundError:
            n = len(nodes_sorted)
            pos = {
                node: (
                    math.cos(2.0 * math.pi * idx / n),
                    math.sin(2.0 * math.pi * idx / n),
                )
                for idx, node in enumerate(nodes_sorted)
            }
    scale = max(250, min(900, int(len(visible_nodes) ** 0.5 * 140)))

    net = Network(
        notebook=False,
        height=height,
        width="100%",
        directed=True,
        cdn_resources=cdn_resources,
    )

    node_lookup = {info.symbol: info for info in network.nodes()}
    for sym in sorted(visible_nodes):
        info = node_lookup.get(sym)
        mol_type = info.molecule_type if info else MoleculeType.UNKNOWN
        border, bg = _NODE_COLORS.get(mol_type, _NODE_COLORS[MoleculeType.UNKNOWN])
        x_val, y_val = pos.get(sym, (0.0, 0.0))
        title = (
            f"{html.escape(sym)}\n"
            f"Type: {html.escape(mol_type.value)}\n"
            f"In: {layout_graph.in_degree(sym)} | Out: {layout_graph.out_degree(sym)}"
        )
        net.add_node(
            sym,
            label=sym,
            title=title,
            x=float(x_val * scale),
            y=float(y_val * scale),
            shape="box" if mol_type == MoleculeType.TF else "ellipse",
            color={"border": border, "background": bg},
            font={"size": 12, "face": "arial", "color": "#111827"},
        )

    for edge in visible_edges:
        color = colors[edge.consensus_sign.value]
        db_text = ", ".join(edge.databases)
        refs_text = "; ".join([*edge.pmids, *edge.dois, *edge.other_refs]) or "None recorded"
        tooltip_lines = [
            f"{html.escape(edge.source)} -> {html.escape(edge.target)}",
            f"Consensus: {html.escape(edge.consensus_sign.value)}",
            f"Counts (+/-/0): {edge.activation_count}/{edge.inhibition_count}/{edge.unknown_count}",
            f"Databases: {html.escape(db_text)}",
            f"Refs: {html.escape(refs_text[:300])}",
        ]
        edge_kwargs: dict[str, object] = {
            "color": color,
            "title": "\n".join(tooltip_lines),
            "width": 2.5 if edge.has_conflict else 1.8,
        }
        if edge.consensus_sign == ConsensusSign.ACTIVATION:
            edge_kwargs["arrows"] = {"to": {"enabled": True, "type": "arrow"}}
        elif edge.consensus_sign == ConsensusSign.INHIBITION:
            edge_kwargs["arrows"] = {"to": {"enabled": True, "type": "bar"}}
        elif edge.consensus_sign == ConsensusSign.UNKNOWN:
            edge_kwargs["arrows"] = {"to": {"enabled": True, "type": "arrow", "scaleFactor": 0.6}}
            edge_kwargs["dashes"] = True
        else:  # CONFLICT
            edge_kwargs["arrows"] = {
                "to": {"enabled": True, "type": "arrow"},
            }
            edge_kwargs["dashes"] = [6, 3]

        net.add_edge(edge.source, edge.target, **edge_kwargs)

    options = {
        "physics": {"enabled": False},
        "nodes": {"borderWidth": 2, "shadow": False},
        "edges": {
            "shadow": False,
            "smooth": {"enabled": True, "type": "curvedCW", "roundness": 0.12},
        },
        "interaction": {
            "dragNodes": True,
            "dragView": True,
            "zoomView": True,
            "hover": True,
            "navigationButtons": True,
        },
    }
    net.set_options(json.dumps(options))
    html_output = net.generate_html(name="grn_network.html", notebook=False)
    return html_output, was_truncated
