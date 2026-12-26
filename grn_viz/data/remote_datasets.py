"""Remote TRRUST v2 downloader (human/mouse) and RegNetwork 2025/2026 loader."""

from __future__ import annotations

import csv
import io
from pathlib import Path

from grn_viz.core.schema import (
    DataQualityIssue,
    EvidenceRecord,
    EvidenceTier,
    LoadResult,
    MoleculeType,
    Species,
    infer_molecule_type,
    normalize_effect,
    parse_citations,
)
from grn_viz.data.loaders import load_trrust_tsv
from grn_viz.data.registry import REPO_ROOT
from grn_viz.net.client import OfflineModeError, PoliteHttpClient

DEFAULT_DATASET_CACHE_DIR = REPO_ROOT / ".grn_cache" / "datasets"

TRRUST_V2_URLS: dict[Species, str] = {
    Species.HUMAN: "https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv",
    Species.MOUSE: "https://www.grnpedia.org/trrust/data/trrust_rawdata.mouse.tsv",
}

REGNETWORK_2025_PORTAL_URL = "https://www.zpliulab.cn/RegNetwork/"

_REG_SRC_COLS = {"regulator_symbol", "regulator", "source", "source_symbol", "from", "tf"}
_REG_TGT_COLS = {"target_symbol", "target", "gene", "to", "target_gene"}
_REG_SRC_TYPE_COLS = {"regulator_type", "source_type", "from_type", "regulator_class"}
_REG_TGT_TYPE_COLS = {"target_type", "to_type", "target_class"}
_REG_EFF_COLS = {"type", "effect", "sign", "mode", "regulation", "action"}
_REG_CONF_COLS = {"confidence", "confidence_score", "reliability", "reliability_score", "score", "tier"}
_REG_SRC_DB_COLS = {"source_database", "database", "databases", "evidence", "source_db", "sources"}
_REG_CIT_COLS = {"citation", "citations", "pmid", "pmids", "reference", "references", "doi", "dois"}


def _col_index(headers: list[str], candidates: set[str]) -> int | None:
    for idx, col in enumerate(headers):
        if col.strip().lower() in candidates:
            return idx
    return None


def _map_regnetwork_moltype(raw: str, symbol: str, default: MoleculeType) -> MoleculeType:
    token = raw.strip().lower()
    if "mir" in token:
        return MoleculeType.MIRNA
    if "lnc" in token:
        return MoleculeType.LNCRNA
    if "circ" in token:
        return MoleculeType.CIRCRNA
    if token in ("tf", "transcription factor", "transcription_factor"):
        return MoleculeType.TF
    if token in ("gene", "mrna", "protein-coding", "pcg"):
        return MoleculeType.GENE
    return infer_molecule_type(symbol, default=default)


def fetch_trrust_v2(
    species: Species = Species.MOUSE,
    *,
    cache_dir: str | Path = DEFAULT_DATASET_CACHE_DIR,
    http: PoliteHttpClient | None = None,
    force_refresh: bool = False,
    offline: bool | None = None,
) -> tuple[LoadResult, bool]:
    """Fetch TRRUST v2 TSV for human or mouse once and cache on disk.

    Returns ``(LoadResult, served_from_cache)``.
    """
    url = TRRUST_V2_URLS.get(species)
    if url is None:
        raise ValueError(f"TRRUST v2 supports Human and Mouse; got species='{species.value}'.")

    target_dir = Path(cache_dir)
    local_path = target_dir / f"trrust_rawdata.{species.value}.tsv"
    dataset_name = f"TRRUST v2 {species.value.title()}"

    if local_path.exists() and not force_refresh:
        return load_trrust_tsv(local_path, dataset_name=dataset_name, species=species), True

    client = http or PoliteHttpClient()
    is_offline = client.offline if offline is None else offline
    if is_offline:
        raise OfflineModeError(
            f"TRRUST v2 ({species.value}) is not cached locally and offline mode is enabled."
        )

    text = client.get_text(url, timeout=30.0)
    target_dir.mkdir(parents=True, exist_ok=True)
    local_path.write_text(text, encoding="utf-8")
    return load_trrust_tsv(local_path, dataset_name=dataset_name, species=species), False


def load_regnetwork_2025_text(
    text: str,
    *,
    species: Species = Species.HUMAN,
    dataset_name: str = "RegNetwork 2025",
    min_confidence: float | None = None,
) -> LoadResult:
    """Parse expanded RegNetwork 2025/2026 TSV/TXT exports (TF/miRNA/lncRNA/circRNA)."""
    cleaned = text.lstrip("\ufeff")
    if not cleaned.strip():
        return LoadResult(dataset_name=dataset_name, records=[], issues=[])

    sample = "\n".join(cleaned.splitlines()[:5])
    delimiter = "\t" if sample.count("\t") >= sample.count(",") else ","
    reader = csv.reader(io.StringIO(cleaned, newline=""), delimiter=delimiter)
    rows = [[cell.strip() for cell in r] for r in reader]
    non_empty = [(idx + 1, r) for idx, r in enumerate(rows) if any(r)]
    if not non_empty:
        return LoadResult(dataset_name=dataset_name, records=[], issues=[])

    _, first_row = non_empty[0]
    src_i = _col_index(first_row, _REG_SRC_COLS)
    tgt_i = _col_index(first_row, _REG_TGT_COLS)
    has_header = src_i is not None and tgt_i is not None

    issues: list[DataQualityIssue] = []
    records: list[EvidenceRecord] = []
    skipped = 0

    if has_header:
        headers = first_row
        data_rows = non_empty[1:]
        src_type_i = _col_index(headers, _REG_SRC_TYPE_COLS)
        tgt_type_i = _col_index(headers, _REG_TGT_TYPE_COLS)
        eff_i = _col_index(headers, _REG_EFF_COLS)
        conf_i = _col_index(headers, _REG_CONF_COLS)
        db_i = _col_index(headers, _REG_SRC_DB_COLS)
        cit_i = _col_index(headers, _REG_CIT_COLS)
    else:
        # Headerless fallback matching documented 8-column or legacy 3/4-column layouts.
        data_rows = non_empty
        if len(first_row) >= 6:
            src_i, tgt_i = 0, 2
            src_type_i, tgt_type_i = 4, 5
            conf_i = 6 if len(first_row) >= 7 else None
            db_i = 7 if len(first_row) >= 8 else None
            eff_i = None
            cit_i = None
        else:
            src_i, tgt_i = 0, 1
            eff_i = 2 if len(first_row) >= 3 else None
            cit_i = 3 if len(first_row) >= 4 else None
            src_type_i = tgt_type_i = conf_i = db_i = None

    def cell(row: list[str], idx: int | None) -> str:
        return row[idx] if (idx is not None and idx < len(row)) else ""

    for line_no, row in data_rows:
        source = cell(row, src_i)
        target = cell(row, tgt_i)
        if not source or not target:
            skipped += 1
            issues.append(
                DataQualityIssue(
                    dataset=dataset_name,
                    line_number=line_no,
                    field="row",
                    raw_value=delimiter.join(row),
                    message="Skipped malformed RegNetwork 2025 row with missing source or target.",
                )
            )
            continue

        raw_conf = cell(row, conf_i)
        conf_score: float | None = None
        context_parts: list[str] = []
        if raw_conf:
            try:
                conf_score = float(raw_conf)
            except ValueError:
                context_parts.append(f"ConfidenceTier:{raw_conf}")
        if min_confidence is not None and conf_score is not None and conf_score < min_confidence:
            continue

        raw_eff = cell(row, eff_i)
        effect, is_valid = normalize_effect(raw_eff)
        if not is_valid:
            issues.append(
                DataQualityIssue(
                    dataset=dataset_name,
                    line_number=line_no,
                    field="effect",
                    raw_value=raw_eff,
                    message=f"Unrecognized interaction type '{raw_eff}' normalized to Unknown (0).",
                )
            )

        raw_db = cell(row, db_i)
        db_label = f"{dataset_name} ({raw_db})" if raw_db else dataset_name
        raw_cit = cell(row, cit_i)
        pmids, dois, other_refs = parse_citations(raw_cit)
        src_type = _map_regnetwork_moltype(cell(row, src_type_i), source, MoleculeType.TF)
        tgt_type = _map_regnetwork_moltype(cell(row, tgt_type_i), target, MoleculeType.GENE)

        records.append(
            EvidenceRecord(
                source=source,
                target=target,
                effect=effect,
                database=db_label,
                species=species,
                source_type=src_type,
                target_type=tgt_type,
                pmids=pmids,
                dois=dois,
                other_refs=other_refs,
                evidence_tier=EvidenceTier.CURATED_LITERATURE,
                confidence_score=conf_score,
                context=" | ".join(context_parts),
                raw_citation=raw_cit,
            )
        )

    return LoadResult(
        dataset_name=dataset_name,
        records=records,
        issues=issues,
        skipped_rows=skipped,
    )


def load_regnetwork_2025_file(
    path: str | Path,
    *,
    species: Species = Species.HUMAN,
    dataset_name: str = "RegNetwork 2025",
    min_confidence: float | None = None,
) -> LoadResult:
    """Load an expanded RegNetwork 2025/2026 file from disk."""
    content = Path(path).read_text(encoding="utf-8-sig")
    return load_regnetwork_2025_text(
        content,
        species=species,
        dataset_name=dataset_name,
        min_confidence=min_confidence,
    )
