"""JSON snapshot serialization for reproducible GRN sessions."""

from __future__ import annotations

import json
from typing import Any

from grn_viz.core.network import GRNNetwork


def network_to_json(network: GRNNetwork, *, metadata: dict[str, Any] | None = None) -> str:
    """Serialize a ``GRNNetwork`` and optional metadata to formatted JSON."""
    payload = network.to_dict()
    if metadata:
        payload["metadata"] = metadata
    return json.dumps(payload, indent=2, ensure_ascii=False)


def network_from_json(raw_json: str) -> tuple[GRNNetwork, dict[str, Any]]:
    """Deserialize a ``GRNNetwork`` snapshot JSON string."""
    payload = json.loads(raw_json)
    if not isinstance(payload, dict) or "records" not in payload:
        raise ValueError("Invalid GRN snapshot JSON: missing 'records' key.")
    metadata = payload.get("metadata", {})
    if not isinstance(metadata, dict):
        metadata = {}
    return GRNNetwork.from_dict(payload), metadata
