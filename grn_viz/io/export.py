"""Pandas-free TSV and JSON snapshot exporters."""

from __future__ import annotations

import csv
import io
from typing import Any

from grn_viz.core.network import GRNNetwork
from grn_viz.core.state import network_to_json

EVIDENCE_COLUMNS = [
    "Source",
    "Target",
    "Type",
    "Citation",
    "Database",
    "Species",
    "SourceType",
    "TargetType",
    "EvidenceTier",
    "Confidence",
    "Context",
]

AGGREGATED_COLUMNS = [
    "Source",
    "Target",
    "ConsensusSign",
    "Conflict",
    "ActivationCount",
    "InhibitionCount",
    "UnknownCount",
    "Databases",
    "EvidenceTiers",
    "PMIDs",
    "DOIs",
    "TotalRefs",
]


def _rows_to_tsv(rows: list[dict[str, Any]], columns: list[str]) -> str:
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return buf.getvalue()


def export_evidence_tsv(network: GRNNetwork) -> str:
    """Export every evidence assertion (preserving conflicts and citations) as TSV."""
    return _rows_to_tsv(network.to_evidence_rows(), EVIDENCE_COLUMNS)


def export_aggregated_tsv(network: GRNNetwork) -> str:
    """Export one summary row per directed ``(Source, Target)`` pair as TSV."""
    return _rows_to_tsv(network.to_aggregated_rows(), AGGREGATED_COLUMNS)


def export_snapshot_json(
    network: GRNNetwork,
    *,
    metadata: dict[str, Any] | None = None,
) -> str:
    """Export a reproducible JSON session snapshot."""
    return network_to_json(network, metadata=metadata)
