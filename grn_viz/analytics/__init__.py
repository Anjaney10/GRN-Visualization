"""Community-level GRN analytics: topology, TF regulon activity, and diffs."""

from grn_viz.analytics.activity import RegulonActivityRow, score_regulon_activity
from grn_viz.analytics.diff import (
    DiffEdgeRow,
    NetworkDiffReport,
    compare_databases,
    compare_networks,
)
from grn_viz.analytics.topology import (
    CommunitySummary,
    NodeCentralityRow,
    compute_centrality_table,
    detect_communities,
)

__all__ = [
    "CommunitySummary",
    "DiffEdgeRow",
    "NetworkDiffReport",
    "NodeCentralityRow",
    "RegulonActivityRow",
    "compare_databases",
    "compare_networks",
    "compute_centrality_table",
    "detect_communities",
    "score_regulon_activity",
]
