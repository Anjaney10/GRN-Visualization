"""Visualization backends: Sigma.js WebGL (primary) and legacy PyVis fallback."""

from grn_viz.viz.layouts import AVAILABLE_LAYOUTS, compute_layout
from grn_viz.viz.legacy_pyvis import PALETTES, render_pyvis_html
from grn_viz.viz.sigma_component import FRONTEND_DIST_DIR, sigma_grn_graph
from grn_viz.viz.sigma_payload import (
    NODE_TYPE_COLORS,
    SIGMA_PALETTES,
    build_sigma_payload,
)

__all__ = [
    "AVAILABLE_LAYOUTS",
    "FRONTEND_DIST_DIR",
    "NODE_TYPE_COLORS",
    "PALETTES",
    "SIGMA_PALETTES",
    "build_sigma_payload",
    "compute_layout",
    "render_pyvis_html",
    "sigma_grn_graph",
]
