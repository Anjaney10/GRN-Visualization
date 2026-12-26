"""Registry of bundled GRN datasets with paths resolved relative to repo root."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from grn_viz.core.schema import EvidenceTier, Species

REPO_ROOT = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class DatasetSpec:
    """Metadata describing a local or bundled GRN dataset."""

    name: str
    relative_path: str
    species: Species
    format_kind: str  # "trrust" | "regnetwork"
    has_citations: bool
    evidence_tier: EvidenceTier
    reference_doi: str
    notes: str

    @property
    def path(self) -> Path:
        return REPO_ROOT / self.relative_path


BUNDLED_DATASETS: dict[str, DatasetSpec] = {
    "TRRUST Human": DatasetSpec(
        name="TRRUST Human",
        relative_path="trrust_rawdata.human.tsv",
        species=Species.HUMAN,
        format_kind="trrust",
        has_citations=True,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.1038/srep11432",
        notes=(
            "Curated human TF-target interactions with semicolon-separated PubMed IDs "
            "(PMIDs). Includes Unknown (0) and conflicting activation/repression records."
        ),
    ),
    "RegNetwork Human": DatasetSpec(
        name="RegNetwork Human",
        relative_path="RegNetwork.txt",
        species=Species.HUMAN,
        format_kind="regnetwork",
        has_citations=False,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.1093/database/bav095",
        notes=(
            "Legacy 3-column human subset without per-edge citations. "
            "Known upstream Excel token '#NAME?' on line 2575 is normalized to Unknown (0) and flagged. "
            "Phase 1 adds updated RegNetwork 2025/2026 (human + mouse + ncRNA)."
        ),
    ),
}


def list_bundled_datasets() -> list[str]:
    """Return display names of available bundled datasets."""
    return list(BUNDLED_DATASETS.keys())
