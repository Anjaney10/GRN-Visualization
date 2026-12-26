"""OmniPath REST API client and parser for modern GRN & ncRNA databases.

Covers CollecTRI, DoRothEA (A-E), TF-target, TF-miRNA, miRNA-target,
lncRNA-mRNA, and core OmniPath/SignaLink signaling for Human (9606) and
Mouse (10090), preserving conflicts and PubMed references.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

from grn_viz.citations.cache import DEFAULT_QUERY_TTL, LocalCache
from grn_viz.core.schema import (
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    LoadResult,
    MoleculeType,
    Species,
    infer_molecule_type,
)
from grn_viz.net.client import OfflineModeError, PoliteHttpClient

OMNIPATH_INTERACTIONS_URL = "https://omnipathdb.org/interactions"
_CACHE_NAMESPACE = "omnipath_interactions"
_SPECIES_TO_TAXID: dict[Species, int] = {
    Species.HUMAN: 9606,
    Species.MOUSE: 10090,
}
_DOROTHEA_CONFIDENCE: dict[str, float] = {
    "A": 1.0,
    "B": 0.8,
    "C": 0.6,
    "D": 0.4,
    "E": 0.2,
}
_RESOURCE_PMID_RE = re.compile(r"^(?:[A-Za-z0-9_.-]+:)?(\d+)$")


@dataclass(frozen=True)
class OmniPathDatasetSpec:
    """Metadata describing an OmniPath interaction dataset."""

    key: str
    label: str
    default_source_type: MoleculeType
    default_target_type: MoleculeType
    evidence_tier: EvidenceTier
    reference_doi: str
    description: str


OMNIPATH_DATASETS: dict[str, OmniPathDatasetSpec] = {
    "collectri": OmniPathDatasetSpec(
        key="collectri",
        label="CollecTRI (TF -> Target)",
        default_source_type=MoleculeType.TF,
        default_target_type=MoleculeType.GENE,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.1093/nar/gkad841",
        description="Signed TF-target meta-resource aggregating 12 curated databases (successor to DoRothEA).",
    ),
    "dorothea": OmniPathDatasetSpec(
        key="dorothea",
        label="DoRothEA (TF -> Target, A-E)",
        default_source_type=MoleculeType.TF,
        default_target_type=MoleculeType.GENE,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.1101/gr.240663.118",
        description="TF regulons annotated with confidence levels A (highest) through E.",
    ),
    "tf_target": OmniPathDatasetSpec(
        key="tf_target",
        label="OmniPath TF-Target",
        default_source_type=MoleculeType.TF,
        default_target_type=MoleculeType.GENE,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.15252/msb.20209923",
        description="Additional literature-curated transcriptional regulatory interactions.",
    ),
    "tf_mirna": OmniPathDatasetSpec(
        key="tf_mirna",
        label="TF -> miRNA",
        default_source_type=MoleculeType.TF,
        default_target_type=MoleculeType.MIRNA,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.15252/msb.20209923",
        description="Transcriptional regulation of microRNAs by transcription factors.",
    ),
    "mirnatarget": OmniPathDatasetSpec(
        key="mirnatarget",
        label="miRNA -> mRNA Target",
        default_source_type=MoleculeType.MIRNA,
        default_target_type=MoleculeType.GENE,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.15252/msb.20209923",
        description="Post-transcriptional microRNA-target regulatory interactions.",
    ),
    "lncrna_mrna": OmniPathDatasetSpec(
        key="lncrna_mrna",
        label="lncRNA -> mRNA",
        default_source_type=MoleculeType.LNCRNA,
        default_target_type=MoleculeType.GENE,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.15252/msb.20209923",
        description="Literature-curated long non-coding RNA to mRNA regulatory links.",
    ),
    "omnipath": OmniPathDatasetSpec(
        key="omnipath",
        label="OmniPath Core Signaling (incl. SignaLink)",
        default_source_type=MoleculeType.GENE,
        default_target_type=MoleculeType.GENE,
        evidence_tier=EvidenceTier.CURATED_LITERATURE,
        reference_doi="10.15252/msb.20209923",
        description="Literature-curated causal signaling interactions including SignaLink3.",
    ),
}


def _to_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    if value is None:
        return False
    return str(value).strip().lower() in ("1", "true", "yes", "y", "t")


def _parse_sources(raw: Any) -> list[str]:
    if not raw:
        return []
    if isinstance(raw, list):
        return [str(s).strip() for s in raw if str(s).strip()]
    return [s.strip() for s in re.split(r"[;,]+", str(raw)) if s.strip()]


def _parse_omnipath_references(raw: Any) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Extract numeric PMIDs (including ``RESOURCE:12345`` forms) and other refs."""
    if not raw:
        return (), ()
    tokens = raw if isinstance(raw, list) else re.split(r"[;,|\s]+", str(raw))
    pmids: list[str] = []
    other: list[str] = []
    for item in tokens:
        token = str(item).strip()
        if not token:
            continue
        match = _RESOURCE_PMID_RE.match(token)
        if match:
            pmid = match.group(1)
            if pmid not in pmids:
                pmids.append(pmid)
        elif token not in other:
            other.append(token)
    return tuple(pmids), tuple(other)


def parse_omnipath_records(
    rows: Iterable[dict[str, Any]],
    *,
    dataset: str,
    species: Species = Species.HUMAN,
) -> list[EvidenceRecord]:
    """Convert OmniPath JSON rows into canonical ``EvidenceRecord`` entries.

    If a single row flags both stimulation and inhibition, emits *both* an
    activation and an inhibition record so the conflict stays visible.
    """
    spec = OMNIPATH_DATASETS.get(dataset)
    default_src = spec.default_source_type if spec else MoleculeType.UNKNOWN
    default_tgt = spec.default_target_type if spec else MoleculeType.UNKNOWN
    tier = spec.evidence_tier if spec else EvidenceTier.CURATED_LITERATURE
    records: list[EvidenceRecord] = []

    for row in rows:
        src = str(row.get("source_genesymbol") or row.get("source") or "").strip()
        tgt = str(row.get("target_genesymbol") or row.get("target") or "").strip()
        if not src or not tgt:
            continue

        is_stim = _to_bool(row.get("is_stimulation")) or _to_bool(row.get("consensus_stimulation"))
        is_inh = _to_bool(row.get("is_inhibition")) or _to_bool(row.get("consensus_inhibition"))
        sources = _parse_sources(row.get("sources"))
        pmids, other_refs = _parse_omnipath_references(row.get("references"))
        dlevel = str(row.get("dorothea_level") or "").strip().upper()
        # Handle multi-level strings like "A;B" by taking highest confidence letter.
        confidence: float | None = None
        if dlevel:
            letters = [ch for ch in re.split(r"[;,\s]+", dlevel) if ch in _DOROTHEA_CONFIDENCE]
            if letters:
                confidence = max(_DOROTHEA_CONFIDENCE[ch] for ch in letters)
                dlevel = ",".join(dict.fromkeys(letters))

        db_label = f"OmniPath:{dataset}"
        if sources:
            db_label = f"{db_label} ({', '.join(sources[:3])}{'...' if len(sources) > 3 else ''})"

        context_parts: list[str] = []
        if dlevel:
            context_parts.append(f"DoRothEA:{dlevel}")
        if is_stim and is_inh:
            context_parts.append("OmniPath row flagged both stimulation and inhibition")
        if sources and len(sources) > 3:
            context_parts.append(f"Sources: {', '.join(sources)}")
        context = " | ".join(context_parts)

        effects: list[InteractionSign]
        if is_stim and is_inh:
            effects = [InteractionSign.ACTIVATION, InteractionSign.INHIBITION]
        elif is_stim:
            effects = [InteractionSign.ACTIVATION]
        elif is_inh:
            effects = [InteractionSign.INHIBITION]
        else:
            effects = [InteractionSign.UNKNOWN]

        src_type = infer_molecule_type(src, default=default_src)
        tgt_type = infer_molecule_type(tgt, default=default_tgt)

        for eff in effects:
            records.append(
                EvidenceRecord(
                    source=src,
                    target=tgt,
                    effect=eff,
                    database=db_label,
                    species=species,
                    source_type=src_type,
                    target_type=tgt_type,
                    pmids=pmids,
                    other_refs=other_refs,
                    evidence_tier=tier,
                    confidence_score=confidence,
                    context=context,
                    raw_citation=";".join(pmids) if pmids else "",
                )
            )

    return records


def _build_cache_key(params: dict[str, Any]) -> str:
    canonical = json.dumps(params, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:24]


def fetch_omnipath_interactions(
    dataset: str = "collectri",
    *,
    species: Species = Species.HUMAN,
    partners: Iterable[str] | None = None,
    dorothea_levels: Iterable[str] | None = None,
    http: PoliteHttpClient | None = None,
    cache: LocalCache | None = None,
    cache_ttl: float = DEFAULT_QUERY_TTL,
    offline: bool | None = None,
) -> tuple[LoadResult, bool]:
    """Query OmniPath ``/interactions`` with caching and offline gating.

    Returns ``(LoadResult, served_from_cache)``. Strongly prefers passing
    ``partners`` for interactive gene queries so we request only the minimal
    subgraph needed from the academic server.
    """
    if dataset not in OMNIPATH_DATASETS:
        raise KeyError(
            f"Unsupported OmniPath dataset '{dataset}'. Choose from: {sorted(OMNIPATH_DATASETS)}"
        )
    taxid = _SPECIES_TO_TAXID.get(species)
    if taxid is None:
        raise ValueError(f"OmniPath supports Human and Mouse; got species='{species.value}'.")

    fields = ["sources", "references", "curation_effort"]
    if dataset == "dorothea":
        fields.append("dorothea_level")

    params: dict[str, Any] = {
        "datasets": dataset,
        "organisms": taxid,
        "genesymbols": 1,
        "fields": ",".join(fields),
        "format": "json",
    }
    clean_partners = sorted({p.strip() for p in (partners or ()) if p.strip()})
    if clean_partners:
        params["partners"] = ",".join(clean_partners)
    if dataset == "dorothea" and dorothea_levels:
        levels = sorted({lv.strip().upper() for lv in dorothea_levels if lv.strip().upper() in _DOROTHEA_CONFIDENCE})
        if levels:
            params["dorothea_levels"] = ",".join(levels)

    store = cache or LocalCache()
    client = http or PoliteHttpClient()
    is_offline = client.offline if offline is None else offline
    cache_key = _build_cache_key(params)

    hit, cached_rows = store.get_json(
        _CACHE_NAMESPACE,
        cache_key,
        ttl=cache_ttl,
        ignore_ttl=is_offline,
    )
    if hit and isinstance(cached_rows, list):
        records = parse_omnipath_records(cached_rows, dataset=dataset, species=species)
        return (
            LoadResult(dataset_name=f"OmniPath:{dataset} ({species.value})", records=records),
            True,
        )

    if is_offline:
        raise OfflineModeError(
            f"No cached OmniPath data for '{dataset}' ({species.value}) while offline mode is enabled."
        )

    payload = client.get_json(OMNIPATH_INTERACTIONS_URL, params=params)
    if not isinstance(payload, list):
        raise ValueError(f"Unexpected OmniPath response format (expected list, got {type(payload).__name__}).")

    store.put_json(_CACHE_NAMESPACE, cache_key, payload)
    records = parse_omnipath_records(payload, dataset=dataset, species=species)
    return (
        LoadResult(dataset_name=f"OmniPath:{dataset} ({species.value})", records=records),
        False,
    )
