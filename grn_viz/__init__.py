"""GRN-Visualization core package.

Provides a pandas-optional, modular foundation for loading, normalizing,
analyzing, editing, exporting, and visualizing gene regulatory networks (GRNs).
"""

from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import (
    AggregatedEdge,
    ConsensusSign,
    DataQualityIssue,
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    LoadResult,
    MoleculeType,
    NodeInfo,
    Species,
)

__version__ = "0.2.0"

__all__ = [
    "AggregatedEdge",
    "ConsensusSign",
    "DataQualityIssue",
    "EvidenceRecord",
    "EvidenceTier",
    "GRNNetwork",
    "InteractionSign",
    "LoadResult",
    "MoleculeType",
    "NodeInfo",
    "Species",
    "__version__",
]
