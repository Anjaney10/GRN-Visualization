"""Conflict-preserving GRN graph model built on ``networkx.MultiDiGraph``."""

from __future__ import annotations

from collections import deque
from collections.abc import Iterable, Sequence
from typing import Any

import networkx as nx

from grn_viz.core.schema import (
    AggregatedEdge,
    ConsensusSign,
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    MoleculeType,
    NodeInfo,
    Species,
)

_TIER_PRIORITY: dict[EvidenceTier, int] = {
    EvidenceTier.INTERVENTIONAL: 0,
    EvidenceTier.CURATED_LITERATURE: 1,
    EvidenceTier.USER_MANUAL: 2,
    EvidenceTier.BINDING_PRIOR: 3,
    EvidenceTier.STATISTICAL_INFERRED: 4,
}


def _promote_molecule_type(current: MoleculeType, incoming: MoleculeType) -> MoleculeType:
    """Keep the most informative molecule type when merging node metadata."""
    if incoming == MoleculeType.UNKNOWN:
        return current
    if current == MoleculeType.UNKNOWN:
        return incoming
    if current == MoleculeType.GENE and incoming != MoleculeType.GENE:
        return incoming
    return current


def aggregate_records(records: Sequence[EvidenceRecord]) -> AggregatedEdge:
    """Collapse evidence records for a single directed pair without hiding conflicts."""
    if not records:
        raise ValueError("Cannot aggregate an empty list of EvidenceRecord objects.")

    source = records[0].source
    target = records[0].target
    act_count = inh_count = unk_count = 0
    databases: list[str] = []
    tiers: list[EvidenceTier] = []
    pmids: list[str] = []
    dois: list[str] = []
    other_refs: list[str] = []
    act_pmids: list[str] = []
    inh_pmids: list[str] = []
    unk_pmids: list[str] = []
    confidences: list[float] = []

    for rec in records:
        if rec.database not in databases:
            databases.append(rec.database)
        if rec.evidence_tier not in tiers:
            tiers.append(rec.evidence_tier)
        for p in rec.pmids:
            if p not in pmids:
                pmids.append(p)
        for d in rec.dois:
            if d not in dois:
                dois.append(d)
        for r in rec.other_refs:
            if r not in other_refs:
                other_refs.append(r)
        if rec.confidence_score is not None:
            confidences.append(rec.confidence_score)

        if rec.effect == InteractionSign.ACTIVATION:
            act_count += 1
            for p in rec.pmids:
                if p not in act_pmids:
                    act_pmids.append(p)
        elif rec.effect == InteractionSign.INHIBITION:
            inh_count += 1
            for p in rec.pmids:
                if p not in inh_pmids:
                    inh_pmids.append(p)
        else:
            unk_count += 1
            for p in rec.pmids:
                if p not in unk_pmids:
                    unk_pmids.append(p)

    has_conflict = act_count > 0 and inh_count > 0
    distinct_effects = sum(c > 0 for c in (act_count, inh_count, unk_count))
    has_mixed = distinct_effects > 1

    if has_conflict:
        consensus = ConsensusSign.CONFLICT
    elif act_count > 0:
        consensus = ConsensusSign.ACTIVATION
    elif inh_count > 0:
        consensus = ConsensusSign.INHIBITION
    else:
        consensus = ConsensusSign.UNKNOWN

    tiers.sort(key=lambda t: _TIER_PRIORITY.get(t, 99))

    return AggregatedEdge(
        source=source,
        target=target,
        consensus_sign=consensus,
        activation_count=act_count,
        inhibition_count=inh_count,
        unknown_count=unk_count,
        databases=tuple(databases),
        evidence_tiers=tuple(tiers),
        pmids=tuple(pmids),
        dois=tuple(dois),
        other_refs=tuple(other_refs),
        activation_pmids=tuple(act_pmids),
        inhibition_pmids=tuple(inh_pmids),
        unknown_pmids=tuple(unk_pmids),
        record_count=len(records),
        has_conflict=has_conflict,
        has_mixed_annotations=has_mixed,
        max_confidence=max(confidences) if confidences else None,
    )


class GRNNetwork:
    """Editable, evidence-preserving GRN backed by ``nx.MultiDiGraph``.

    Each assertion is stored as a separate parallel edge keyed by its
    canonical deduplication key, guaranteeing that multi-database annotations
    and conflicting activation/inhibition papers are never silently overwritten.
    """

    def __init__(
        self,
        records: Iterable[EvidenceRecord] = (),
        *,
        max_history: int = 30,
    ) -> None:
        self._graph: nx.MultiDiGraph = nx.MultiDiGraph()
        self._record_keys: set[tuple[Any, ...]] = set()
        self._canonical_symbols: dict[str, str] = {}
        self._max_history = max_history
        self._undo_stack: list[dict[str, Any]] = []
        self._redo_stack: list[dict[str, Any]] = []

        if records:
            self.add_records(records, record_history=False)

    # ------------------------------------------------------------------
    # History helpers
    # ------------------------------------------------------------------
    def _push_history(self) -> None:
        self._undo_stack.append(self.to_dict())
        if len(self._undo_stack) > self._max_history:
            self._undo_stack.pop(0)
        self._redo_stack.clear()

    @property
    def can_undo(self) -> bool:
        return bool(self._undo_stack)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo_stack)

    def undo(self) -> bool:
        if not self._undo_stack:
            return False
        self._redo_stack.append(self.to_dict())
        self._restore_dict(self._undo_stack.pop())
        return True

    def redo(self) -> bool:
        if not self._redo_stack:
            return False
        self._undo_stack.append(self.to_dict())
        self._restore_dict(self._redo_stack.pop())
        return True

    # ------------------------------------------------------------------
    # Properties & summary stats
    # ------------------------------------------------------------------
    @property
    def graph(self) -> nx.MultiDiGraph:
        return self._graph

    @property
    def node_count(self) -> int:
        return self._graph.number_of_nodes()

    @property
    def record_count(self) -> int:
        return self._graph.number_of_edges()

    @property
    def unique_edge_count(self) -> int:
        return len(self._grouped_edges())

    def nodes(self) -> list[NodeInfo]:
        return [data["info"] for _, data in sorted(self._graph.nodes(data=True))]

    def node_symbols(self) -> list[str]:
        return sorted(self._graph.nodes())

    def records(self) -> list[EvidenceRecord]:
        return [data["record"] for _, _, data in self._graph.edges(data=True)]

    def databases(self) -> list[str]:
        return sorted({rec.database for rec in self.records()})

    def summary(self) -> dict[str, int]:
        edges = self.aggregated_edges()
        return {
            "nodes": self.node_count,
            "unique_edges": len(edges),
            "evidence_records": self.record_count,
            "activation_edges": sum(1 for e in edges if e.consensus_sign == ConsensusSign.ACTIVATION),
            "inhibition_edges": sum(1 for e in edges if e.consensus_sign == ConsensusSign.INHIBITION),
            "unknown_edges": sum(1 for e in edges if e.consensus_sign == ConsensusSign.UNKNOWN),
            "conflict_edges": sum(1 for e in edges if e.has_conflict),
            "self_loops": sum(1 for e in edges if e.source == e.target),
        }

    # ------------------------------------------------------------------
    # Node & edge resolution helpers
    # ------------------------------------------------------------------
    def resolve_symbol(self, symbol: str) -> str | None:
        return self._canonical_symbols.get(symbol.strip().upper())

    def _ensure_node(
        self,
        symbol: str,
        molecule_type: MoleculeType = MoleculeType.UNKNOWN,
        species: Species = Species.UNKNOWN,
    ) -> str:
        clean = symbol.strip()
        if not clean:
            raise ValueError("Node symbol must be non-empty.")
        key = clean.upper()
        existing = self._canonical_symbols.get(key)
        if existing is None:
            self._canonical_symbols[key] = clean
            self._graph.add_node(
                clean,
                info=NodeInfo(symbol=clean, molecule_type=molecule_type, species=species),
            )
            return clean

        old_info: NodeInfo = self._graph.nodes[existing]["info"]
        new_mol = _promote_molecule_type(old_info.molecule_type, molecule_type)
        new_species = old_info.species if old_info.species != Species.UNKNOWN else species
        if new_mol != old_info.molecule_type or new_species != old_info.species:
            self._graph.nodes[existing]["info"] = NodeInfo(
                symbol=existing,
                molecule_type=new_mol,
                species=new_species,
                aliases=old_info.aliases,
                external_ids=old_info.external_ids,
            )
        return existing

    # ------------------------------------------------------------------
    # Mutations (all undo-aware)
    # ------------------------------------------------------------------
    def add_node(
        self,
        symbol: str,
        *,
        molecule_type: MoleculeType = MoleculeType.UNKNOWN,
        species: Species = Species.UNKNOWN,
        record_history: bool = True,
    ) -> bool:
        clean = symbol.strip()
        if not clean:
            raise ValueError("Node symbol must be non-empty.")
        existed = clean.upper() in self._canonical_symbols
        if record_history and not existed:
            self._push_history()
        self._ensure_node(clean, molecule_type=molecule_type, species=species)
        return not existed

    def remove_node(self, symbol: str, *, record_history: bool = True) -> bool:
        canonical = self.resolve_symbol(symbol)
        if canonical is None:
            return False
        if record_history:
            self._push_history()
        for _, _, key, data in list(self._graph.edges(keys=True, data=True)):
            rec: EvidenceRecord = data["record"]
            if rec.source == canonical or rec.target == canonical:
                self._record_keys.discard(key)
        self._graph.remove_node(canonical)
        self._canonical_symbols.pop(canonical.upper(), None)
        return True

    def add_record(self, record: EvidenceRecord, *, record_history: bool = True) -> bool:
        key = record.dedup_key()
        if key in self._record_keys:
            return False
        if record_history:
            self._push_history()
        src = self._ensure_node(record.source, record.source_type, record.species)
        tgt = self._ensure_node(record.target, record.target_type, record.species)
        canonical_record = (
            record
            if (src == record.source and tgt == record.target)
            else EvidenceRecord(
                source=src,
                target=tgt,
                effect=record.effect,
                database=record.database,
                species=record.species,
                source_type=record.source_type,
                target_type=record.target_type,
                pmids=record.pmids,
                dois=record.dois,
                other_refs=record.other_refs,
                evidence_tier=record.evidence_tier,
                confidence_score=record.confidence_score,
                context=record.context,
                raw_citation=record.raw_citation,
            )
        )
        self._graph.add_edge(src, tgt, key=key, record=canonical_record)
        self._record_keys.add(key)
        return True

    def add_records(
        self,
        records: Iterable[EvidenceRecord],
        *,
        record_history: bool = True,
    ) -> tuple[int, int]:
        """Bulk-insert records. Returns ``(added_count, duplicate_count)``."""
        incoming = list(records)
        pending: list[EvidenceRecord] = []
        seen_batch: set[tuple[Any, ...]] = set()
        duplicates = 0

        for rec in incoming:
            key = rec.dedup_key()
            if key in self._record_keys or key in seen_batch:
                duplicates += 1
                continue
            seen_batch.add(key)
            pending.append(rec)

        if not pending:
            return 0, duplicates

        if record_history:
            self._push_history()
        for rec in pending:
            self.add_record(rec, record_history=False)
        return len(pending), duplicates

    def remove_edge_pair(
        self,
        source: str,
        target: str,
        *,
        database: str | None = None,
        record_history: bool = True,
    ) -> int:
        """Remove all records (or those from ``database``) for ``(source, target)``."""
        src = self.resolve_symbol(source)
        tgt = self.resolve_symbol(target)
        if src is None or tgt is None or not self._graph.has_edge(src, tgt):
            return 0

        edge_dict = self._graph.get_edge_data(src, tgt) or {}
        to_remove = [
            key
            for key, data in edge_dict.items()
            if database is None or data["record"].database.lower() == database.lower()
        ]
        if not to_remove:
            return 0
        if record_history:
            self._push_history()
        for key in to_remove:
            self._graph.remove_edge(src, tgt, key=key)
            self._record_keys.discard(key)
        return len(to_remove)

    def clear(self, *, record_history: bool = True) -> None:
        if record_history and (self.node_count > 0 or self.record_count > 0):
            self._push_history()
        self._graph.clear()
        self._record_keys.clear()
        self._canonical_symbols.clear()

    # ------------------------------------------------------------------
    # Aggregation, search, and filtering
    # ------------------------------------------------------------------
    def _grouped_edges(self) -> dict[tuple[str, str], list[EvidenceRecord]]:
        grouped: dict[tuple[str, str], list[EvidenceRecord]] = {}
        for src, tgt, data in self._graph.edges(data=True):
            grouped.setdefault((src, tgt), []).append(data["record"])
        return grouped

    def aggregated_edges(self) -> list[AggregatedEdge]:
        grouped = self._grouped_edges()
        return [
            aggregate_records(grouped[pair])
            for pair in sorted(grouped.keys())
        ]

    def get_pair_evidence(self, source: str, target: str) -> list[EvidenceRecord]:
        src = self.resolve_symbol(source)
        tgt = self.resolve_symbol(target)
        if src is None or tgt is None or not self._graph.has_edge(src, tgt):
            return []
        edge_dict = self._graph.get_edge_data(src, tgt) or {}
        return [data["record"] for data in edge_dict.values()]

    def search_records(
        self,
        *,
        source: str = "",
        target: str = "",
    ) -> list[EvidenceRecord]:
        """Case-insensitive query supporting source-only, target-only, or pair search."""
        src_q = source.strip().upper()
        tgt_q = target.strip().upper()
        if not src_q and not tgt_q:
            return []

        matches: list[EvidenceRecord] = []
        for rec in self.records():
            if src_q and rec.source.upper() != src_q:
                continue
            if tgt_q and rec.target.upper() != tgt_q:
                continue
            matches.append(rec)
        return matches

    def filter_network(
        self,
        *,
        databases: Iterable[str] | None = None,
        signs: Iterable[InteractionSign] | None = None,
        include_unknown: bool = True,
        conflicts_only: bool = False,
        min_references: int = 0,
        include_isolated_nodes: bool = False,
    ) -> GRNNetwork:
        """Return a new filtered ``GRNNetwork`` without mutating the original."""
        db_set = {d.lower() for d in databases} if databases is not None else None
        sign_set = set(signs) if signs is not None else None

        filtered_records = [
            rec
            for rec in self.records()
            if (db_set is None or rec.database.lower() in db_set)
            and (sign_set is None or rec.effect in sign_set)
            and (include_unknown or rec.effect != InteractionSign.UNKNOWN)
        ]

        sub = GRNNetwork(filtered_records, max_history=self._max_history)
        if conflicts_only or min_references > 0:
            keep_pairs = {
                (edge.source, edge.target)
                for edge in sub.aggregated_edges()
                if (not conflicts_only or edge.has_conflict)
                and edge.total_references >= min_references
            }
            kept = [
                rec
                for rec in sub.records()
                if (rec.source, rec.target) in keep_pairs
            ]
            sub = GRNNetwork(kept, max_history=self._max_history)

        if include_isolated_nodes:
            for node in self.nodes():
                sub.add_node(
                    node.symbol,
                    molecule_type=node.molecule_type,
                    species=node.species,
                    record_history=False,
                )
        return sub

    def k_hop_subgraph(
        self,
        seeds: Iterable[str],
        *,
        hops: int = 1,
        direction: str = "both",
    ) -> GRNNetwork:
        """Extract a k-hop neighborhood around seed symbols (case-insensitive)."""
        if hops < 0:
            raise ValueError("hops must be >= 0")
        if direction not in ("both", "upstream", "downstream"):
            raise ValueError("direction must be 'both', 'upstream', or 'downstream'")

        resolved = [
            sym
            for raw in seeds
            if (sym := self.resolve_symbol(raw)) is not None
        ]
        if not resolved:
            return GRNNetwork(max_history=self._max_history)

        visited: set[str] = set(resolved)
        queue: deque[tuple[str, int]] = deque((s, 0) for s in resolved)
        while queue:
            node, depth = queue.popleft()
            if depth >= hops:
                continue
            neighbors: set[str] = set()
            if direction in ("both", "downstream"):
                neighbors.update(self._graph.successors(node))
            if direction in ("both", "upstream"):
                neighbors.update(self._graph.predecessors(node))
            for nb in neighbors:
                if nb not in visited:
                    visited.add(nb)
                    queue.append((nb, depth + 1))

        kept_records = [
            rec
            for rec in self.records()
            if rec.source in visited and rec.target in visited
        ]
        sub = GRNNetwork(kept_records, max_history=self._max_history)
        for sym in visited:
            info: NodeInfo = self._graph.nodes[sym]["info"]
            sub.add_node(
                info.symbol,
                molecule_type=info.molecule_type,
                species=info.species,
                record_history=False,
            )
        return sub

    # ------------------------------------------------------------------
    # Serialization & optional pandas conversion
    # ------------------------------------------------------------------
    def to_dict(self) -> dict[str, Any]:
        return {
            "version": 1,
            "nodes": [node.to_dict() for node in self.nodes()],
            "records": [rec.to_dict() for rec in self.records()],
        }

    def _restore_dict(self, payload: dict[str, Any]) -> None:
        self._graph.clear()
        self._record_keys.clear()
        self._canonical_symbols.clear()
        for node_data in payload.get("nodes", []):
            info = NodeInfo.from_dict(node_data)
            self._canonical_symbols[info.symbol.upper()] = info.symbol
            self._graph.add_node(info.symbol, info=info)
        for rec_data in payload.get("records", []):
            self.add_record(EvidenceRecord.from_dict(rec_data), record_history=False)

    @classmethod
    def from_dict(cls, payload: dict[str, Any], *, max_history: int = 30) -> GRNNetwork:
        net = cls(max_history=max_history)
        net._restore_dict(payload)
        return net

    def to_evidence_rows(self) -> list[dict[str, Any]]:
        return [rec.to_tsv_row() for rec in self.records()]

    def to_aggregated_rows(self) -> list[dict[str, Any]]:
        return [
            {
                "Source": e.source,
                "Target": e.target,
                "ConsensusSign": e.consensus_sign.value,
                "Conflict": e.has_conflict,
                "ActivationCount": e.activation_count,
                "InhibitionCount": e.inhibition_count,
                "UnknownCount": e.unknown_count,
                "Databases": ";".join(e.databases),
                "EvidenceTiers": ";".join(t.value for t in e.evidence_tiers),
                "PMIDs": ";".join(e.pmids),
                "DOIs": ";".join(e.dois),
                "TotalRefs": e.total_references,
            }
            for e in self.aggregated_edges()
        ]

    def to_dataframe(self, *, aggregated: bool = False):
        """Convert to ``pandas.DataFrame`` lazily (keeps core pandas-free)."""
        import pandas as pd

        rows = self.to_aggregated_rows() if aggregated else self.to_evidence_rows()
        return pd.DataFrame(rows)
