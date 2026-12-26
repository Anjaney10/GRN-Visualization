"""Bidirectional Streamlit Component wrapper for the Sigma.js WebGL graph."""

from __future__ import annotations

from pathlib import Path
from typing import Any

FRONTEND_DIST_DIR = Path(__file__).resolve().parent / "frontend" / "dist"

_COMPONENT_FUNC = None


def _get_component():
    global _COMPONENT_FUNC
    if _COMPONENT_FUNC is None:
        import streamlit.components.v1 as components

        if not (FRONTEND_DIST_DIR / "index.html").exists():
            raise FileNotFoundError(
                f"Sigma.js frontend bundle not found at {FRONTEND_DIST_DIR}. "
                "Run `npm run build` inside grn_viz/viz/sigma_component/frontend."
            )
        _COMPONENT_FUNC = components.declare_component(
            "grn_sigma_graph",
            path=str(FRONTEND_DIST_DIR),
        )
    return _COMPONENT_FUNC


def sigma_grn_graph(
    payload: dict[str, Any],
    *,
    height: int = 640,
    key: str | None = "grn_sigma",
) -> dict[str, Any] | None:
    """Render a GRN WebGL payload with Sigma.js and return click events.

    Returned dict shapes:
    - ``{"event": "edge_click", "source": str, "target": str, "seq": int}``
    - ``{"event": "node_click", "node": str, "seq": int}``
    - ``{"event": "clear", "seq": int}``
    - ``None`` when no interaction has occurred yet.
    """
    component = _get_component()
    result = component(payload=payload, height=height, default=None, key=key)
    return result if isinstance(result, dict) else None
