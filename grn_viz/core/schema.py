"""Canonical data models for evidence-backed gene regulatory networks."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from enum import Enum, IntEnum
from typing import Any

_MIRNA_RE = re.compile(r"^(?:hsa-|mmu-)?(?:mir|let)-\d", re.IGNORECASE)
_CIRCRNA_RE = re.compile(r"^(?:hsa|mmu)_circ_\d+", re.IGNORECASE)
_DOI_PREFIX_RE = re.compile(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", re.IGNORECASE)
_DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")
_PMID_PREFIX_RE = re.compile(r"^pmid:\s*", re.IGNORECASE)
_EMPTY_TOKENS = {"", "na", "n/a", "nan", "none", "null", "-", "."}


class Species(str, Enum):
    """Supported organism namespaces."""

    HUMAN = "human"
    MOUSE = "mouse"
    UNKNOWN = "unknown"


class MoleculeType(str, Enum):
    """Regulatory molecule biotypes."""

    TF = "TF"
    GENE = "gene"
    MIRNA = "miRNA"
    LNCRNA = "lncRNA"
    CIRCRNA = "circRNA"
    UNKNOWN = "unknown"


class InteractionSign(IntEnum):
    """Interaction sign preserving legacy TSV codes (0, 1, 2)."""

    UNKNOWN = 0
    ACTIVATION = 1
    INHIBITION = 2

    @property
    def label(self) -> str:
        return {
            InteractionSign.UNKNOWN: "unknown",
            InteractionSign.ACTIVATION: "activation",
            InteractionSign.INHIBITION: "inhibition",
        }[self]

    @property
    def signed_value(self) -> int:
        return {
            InteractionSign.UNKNOWN: 0,
            InteractionSign.ACTIVATION: 1,
            InteractionSign.INHIBITION: -1,
        }[self]


class ConsensusSign(str, Enum):
    """Aggregated sign across all evidence records for a directed pair."""

    ACTIVATION = "activation"
    INHIBITION = "inhibition"
    UNKNOWN = "unknown"
    CONFLICT = "conflict"


class EvidenceTier(str, Enum):
    """Epistemic tier distinguishing evidence strength and causality."""

    INTERVENTIONAL = "interventional"
    CURATED_LITERATURE = "curated_literature"
    BINDING_PRIOR = "binding_prior"
    STATISTICAL_INFERRED = "statistical_inferred"
    USER_MANUAL = "user_manual"


_TEXT_EFFECT_MAP: dict[str, InteractionSign] = {
    "0": InteractionSign.UNKNOWN,
    "unknown": InteractionSign.UNKNOWN,
    "unannotated": InteractionSign.UNKNOWN,
    "unspecified": InteractionSign.UNKNOWN,
    "binding": InteractionSign.UNKNOWN,
    "1": InteractionSign.ACTIVATION,
    "+1": InteractionSign.ACTIVATION,
    "+": InteractionSign.ACTIVATION,
    "activation": InteractionSign.ACTIVATION,
    "activate": InteractionSign.ACTIVATION,
    "activates": InteractionSign.ACTIVATION,
    "stimulation": InteractionSign.ACTIVATION,
    "positive": InteractionSign.ACTIVATION,
    "2": InteractionSign.INHIBITION,
    "-1": InteractionSign.INHIBITION,
    "-": InteractionSign.INHIBITION,
    "inhibition": InteractionSign.INHIBITION,
    "inhibit": InteractionSign.INHIBITION,
    "inhibits": InteractionSign.INHIBITION,
    "repression": InteractionSign.INHIBITION,
    "repress": InteractionSign.INHIBITION,
    "represses": InteractionSign.INHIBITION,
    "negative": InteractionSign.INHIBITION,
}


def normalize_effect(raw_value: Any) -> tuple[InteractionSign, bool]:
    """Normalize an effect/type token to ``InteractionSign``.

    Returns ``(sign, is_valid)``. Unrecognized values map to
    ``InteractionSign.UNKNOWN`` with ``is_valid=False`` so callers can record
    a data-quality warning instead of failing silently.
    """
    if raw_value is None:
        return InteractionSign.UNKNOWN, True
    if isinstance(raw_value, InteractionSign):
        return raw_value, True
    if isinstance(raw_value, bool):
        return InteractionSign.UNKNOWN, False
    if isinstance(raw_value, int):
        if raw_value in (0, 1, 2):
            return InteractionSign(raw_value), True
        if raw_value == -1:
            return InteractionSign.INHIBITION, True
        return InteractionSign.UNKNOWN, False
    if isinstance(raw_value, float):
        if raw_value != raw_value:  # NaN
            return InteractionSign.UNKNOWN, True
        if raw_value.is_integer():
            return normalize_effect(int(raw_value))
        return InteractionSign.UNKNOWN, False

    token = str(raw_value).strip()
    if token.lower() in _EMPTY_TOKENS:
        return InteractionSign.UNKNOWN, True

    mapped = _TEXT_EFFECT_MAP.get(token.lower())
    if mapped is not None:
        return mapped, True

    # Handle numeric strings like "1.0"
    try:
        num = float(token)
        if num.is_integer():
            return normalize_effect(int(num))
    except ValueError:
        pass

    return InteractionSign.UNKNOWN, False


def parse_citations(raw_value: Any) -> tuple[tuple[str, ...], tuple[str, ...], tuple[str, ...]]:
    """Split raw citation text into deduplicated ``(pmids, dois, other_refs)``."""
    if raw_value is None:
        return (), (), ()
    if isinstance(raw_value, float) and raw_value != raw_value:
        return (), (), ()

    text = str(raw_value).strip()
    if text.lower() in _EMPTY_TOKENS:
        return (), (), ()

    pmids: list[str] = []
    dois: list[str] = []
    other: list[str] = []

    for part in re.split(r"[;,|\s]+", text):
        token = part.strip()
        if not token or token.lower() in _EMPTY_TOKENS:
            continue

        pmid_candidate = _PMID_PREFIX_RE.sub("", token)
        if pmid_candidate.isdigit():
            if pmid_candidate not in pmids:
                pmids.append(pmid_candidate)
            continue

        doi_candidate = _DOI_PREFIX_RE.sub("", token)
        if _DOI_RE.match(doi_candidate):
            if doi_candidate not in dois:
                dois.append(doi_candidate)
            continue

        if token not in other:
            other.append(token)

    return tuple(pmids), tuple(dois), tuple(other)


def infer_molecule_type(symbol: str, default: MoleculeType = MoleculeType.GENE) -> MoleculeType:
    """Conservatively infer ncRNA types from explicit symbol prefixes."""
    clean = symbol.strip()
    if _MIRNA_RE.match(clean):
        return MoleculeType.MIRNA
    if _CIRCRNA_RE.match(clean):
        return MoleculeType.CIRCRNA
    return default


@dataclass(frozen=True)
class DataQualityIssue:
    """Captures malformed or normalized input values without dropping provenance."""

    dataset: str
    line_number: int | None
    field: str
    raw_value: str
    message: str


@dataclass(frozen=True)
class NodeInfo:
    """Canonical metadata for a regulatory node (gene or ncRNA)."""

    symbol: str
    molecule_type: MoleculeType = MoleculeType.UNKNOWN
    species: Species = Species.UNKNOWN
    aliases: tuple[str, ...] = ()
    external_ids: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "symbol": self.symbol,
            "molecule_type": self.molecule_type.value,
            "species": self.species.value,
            "aliases": list(self.aliases),
            "external_ids": dict(self.external_ids),
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> NodeInfo:
        return cls(
            symbol=str(data["symbol"]).strip(),
            molecule_type=MoleculeType(data.get("molecule_type", MoleculeType.UNKNOWN.value)),
            species=Species(data.get("species", Species.UNKNOWN.value)),
            aliases=tuple(str(a) for a in data.get("aliases", ())),
            external_ids={str(k): str(v) for k, v in data.get("external_ids", {}).items()},
        )


@dataclass(frozen=True)
class EvidenceRecord:
    """Single regulatory assertion from one database, paper, or user edit."""

    source: str
    target: str
    effect: InteractionSign = InteractionSign.UNKNOWN
    database: str = "User Input"
    species: Species = Species.HUMAN
    source_type: MoleculeType = MoleculeType.UNKNOWN
    target_type: MoleculeType = MoleculeType.UNKNOWN
    pmids: tuple[str, ...] = ()
    dois: tuple[str, ...] = ()
    other_refs: tuple[str, ...] = ()
    evidence_tier: EvidenceTier = EvidenceTier.CURATED_LITERATURE
    confidence_score: float | None = None
    context: str = ""
    raw_citation: str = ""

    def __post_init__(self) -> None:
        clean_source = self.source.strip()
        clean_target = self.target.strip()
        if not clean_source or not clean_target:
            raise ValueError("EvidenceRecord source and target must be non-empty.")
        object.__setattr__(self, "source", clean_source)
        object.__setattr__(self, "target", clean_target)
        object.__setattr__(self, "pmids", tuple(dict.fromkeys(str(p).strip() for p in self.pmids if str(p).strip())))
        object.__setattr__(self, "dois", tuple(dict.fromkeys(str(d).strip() for d in self.dois if str(d).strip())))
        object.__setattr__(
            self,
            "other_refs",
            tuple(dict.fromkeys(str(r).strip() for r in self.other_refs if str(r).strip())),
        )
        object.__setattr__(self, "database", self.database.strip() or "User Input")
        object.__setattr__(self, "context", self.context.strip())

    def dedup_key(self) -> tuple[Any, ...]:
        """Case-insensitive canonical identity used to prevent duplicate assertions."""
        return (
            self.source.upper(),
            self.target.upper(),
            int(self.effect),
            self.database.lower(),
            self.species.value,
            tuple(sorted(self.pmids)),
            tuple(sorted(self.dois)),
            tuple(sorted(self.other_refs)),
            self.context.lower(),
        )

    @property
    def citation_display(self) -> str:
        parts: list[str] = []
        if self.pmids:
            parts.extend(f"PMID:{p}" for p in self.pmids)
        if self.dois:
            parts.extend(f"DOI:{d}" for d in self.dois)
        if self.other_refs:
            parts.extend(self.other_refs)
        return "; ".join(parts) if parts else self.raw_citation

    def to_tsv_row(self) -> dict[str, Any]:
        """Export-friendly row compatible with legacy 4-column TSV plus metadata."""
        return {
            "Source": self.source,
            "Target": self.target,
            "Type": int(self.effect),
            "Citation": ";".join(
                [*self.pmids, *self.dois, *self.other_refs]
            )
            or self.raw_citation,
            "Database": self.database,
            "Species": self.species.value,
            "SourceType": self.source_type.value,
            "TargetType": self.target_type.value,
            "EvidenceTier": self.evidence_tier.value,
            "Confidence": "" if self.confidence_score is None else self.confidence_score,
            "Context": self.context,
        }

    def to_dict(self) -> dict[str, Any]:
        return {
            "source": self.source,
            "target": self.target,
            "effect": int(self.effect),
            "database": self.database,
            "species": self.species.value,
            "source_type": self.source_type.value,
            "target_type": self.target_type.value,
            "pmids": list(self.pmids),
            "dois": list(self.dois),
            "other_refs": list(self.other_refs),
            "evidence_tier": self.evidence_tier.value,
            "confidence_score": self.confidence_score,
            "context": self.context,
            "raw_citation": self.raw_citation,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> EvidenceRecord:
        effect, _ = normalize_effect(data.get("effect", 0))
        return cls(
            source=str(data["source"]),
            target=str(data["target"]),
            effect=effect,
            database=str(data.get("database", "User Input")),
            species=Species(data.get("species", Species.HUMAN.value)),
            source_type=MoleculeType(data.get("source_type", MoleculeType.UNKNOWN.value)),
            target_type=MoleculeType(data.get("target_type", MoleculeType.UNKNOWN.value)),
            pmids=tuple(str(p) for p in data.get("pmids", ())),
            dois=tuple(str(d) for d in data.get("dois", ())),
            other_refs=tuple(str(r) for r in data.get("other_refs", ())),
            evidence_tier=EvidenceTier(
                data.get("evidence_tier", EvidenceTier.CURATED_LITERATURE.value)
            ),
            confidence_score=data.get("confidence_score"),
            context=str(data.get("context", "")),
            raw_citation=str(data.get("raw_citation", "")),
        )


@dataclass(frozen=True)
class AggregatedEdge:
    """Summary of all evidence records sharing a directed ``(source, target)`` pair."""

    source: str
    target: str
    consensus_sign: ConsensusSign
    activation_count: int
    inhibition_count: int
    unknown_count: int
    databases: tuple[str, ...]
    evidence_tiers: tuple[EvidenceTier, ...]
    pmids: tuple[str, ...]
    dois: tuple[str, ...]
    other_refs: tuple[str, ...]
    activation_pmids: tuple[str, ...]
    inhibition_pmids: tuple[str, ...]
    unknown_pmids: tuple[str, ...]
    record_count: int
    has_conflict: bool
    has_mixed_annotations: bool
    max_confidence: float | None

    @property
    def total_references(self) -> int:
        return len(self.pmids) + len(self.dois) + len(self.other_refs)


@dataclass
class LoadResult:
    """Result returned by dataset and file loaders, including quality warnings."""

    dataset_name: str
    records: list[EvidenceRecord]
    issues: list[DataQualityIssue] = field(default_factory=list)
    skipped_rows: int = 0

    @property
    def row_count(self) -> int:
        return len(self.records)
