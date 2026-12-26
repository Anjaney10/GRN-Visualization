"""Clean, pandas-free loaders preserving Unknown edges and data-quality issues."""

from __future__ import annotations

import csv
import io
from pathlib import Path

from grn_viz.core.schema import (
    DataQualityIssue,
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    LoadResult,
    MoleculeType,
    Species,
    infer_molecule_type,
    normalize_effect,
    parse_citations,
)
from grn_viz.data.registry import BUNDLED_DATASETS

_SOURCE_HEADERS = {"source", "tf", "regulator", "from", "src", "gene_a", "gene1"}
_TARGET_HEADERS = {"target", "gene", "to", "dst", "tgt", "gene_b", "gene2"}
_EFFECT_HEADERS = {"type", "effect", "sign", "mode", "regulation", "interaction", "action"}
_CITATION_HEADERS = {"citation", "citations", "pmid", "pmids", "reference", "references", "ref", "doi", "dois"}
_DATABASE_HEADERS = {"database", "db", "source_db", "resource"}
_SPECIES_HEADERS = {"species", "organism"}
_SOURCE_TYPE_HEADERS = {"source_type", "sourcetype", "regulator_type"}
_TARGET_TYPE_HEADERS = {"target_type", "targettype"}
_CONFIDENCE_HEADERS = {"confidence", "score", "weight", "confidence_score"}
_CONTEXT_HEADERS = {"context", "tissue", "cell_line", "celltype", "condition"}


def _parse_species(raw: str, default: Species = Species.HUMAN) -> Species:
    token = raw.strip().lower()
    if token in ("human", "hs", "hsa", "homo sapiens", "9606"):
        return Species.HUMAN
    if token in ("mouse", "mm", "mmu", "mus musculus", "10090"):
        return Species.MOUSE
    if not token:
        return default
    return Species.UNKNOWN


def _parse_molecule_type(raw: str, symbol: str, default: MoleculeType) -> MoleculeType:
    token = raw.strip().lower()
    mapping = {
        "tf": MoleculeType.TF,
        "transcription_factor": MoleculeType.TF,
        "transcription factor": MoleculeType.TF,
        "gene": MoleculeType.GENE,
        "mrna": MoleculeType.GENE,
        "mirna": MoleculeType.MIRNA,
        "mir": MoleculeType.MIRNA,
        "lncrna": MoleculeType.LNCRNA,
        "circrna": MoleculeType.CIRCRNA,
    }
    if token in mapping:
        return mapping[token]
    return infer_molecule_type(symbol, default=default)


def _detect_delimiter(sample: str) -> str:
    """Detect tab, comma, or semicolon delimiter reliably."""
    first_lines = "\n".join(sample.splitlines()[:10])
    try:
        dialect = csv.Sniffer().sniff(first_lines, delimiters="\t,;")
        return dialect.delimiter
    except csv.Error:
        counts = {d: first_lines.count(d) for d in ("\t", ",", ";")}
        best = max(counts, key=counts.get)
        return best if counts[best] > 0 else "\t"


def _find_col(headers: list[str], candidates: set[str]) -> int | None:
    for idx, col in enumerate(headers):
        if col.strip().lower() in candidates:
            return idx
    return None


def _looks_like_header(row: list[str]) -> bool:
    if not row:
        return False
    lower = [cell.strip().lower() for cell in row]
    return (
        any(cell in _SOURCE_HEADERS for cell in lower)
        and any(cell in _TARGET_HEADERS for cell in lower)
    )


def load_trrust_tsv(
    path: str | Path,
    *,
    dataset_name: str = "TRRUST Human",
    species: Species = Species.HUMAN,
) -> LoadResult:
    """Load a headerless 4-column TRRUST TSV preserving Unknown (0) and conflicts."""
    file_path = Path(path)
    records: list[EvidenceRecord] = []
    issues: list[DataQualityIssue] = []
    skipped = 0

    with file_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for line_no, raw_row in enumerate(reader, start=1):
            row = [cell.strip() for cell in raw_row]
            if not any(row):
                continue
            if line_no == 1 and _looks_like_header(row):
                continue
            if len(row) < 3 or not row[0] or not row[1]:
                skipped += 1
                issues.append(
                    DataQualityIssue(
                        dataset=dataset_name,
                        line_number=line_no,
                        field="row",
                        raw_value="\t".join(row),
                        message="Skipped malformed row (expected at least 3 columns with non-empty source/target).",
                    )
                )
                continue

            source, target, raw_effect = row[0], row[1], row[2]
            raw_citation = row[3] if len(row) >= 4 else ""
            effect, is_valid = normalize_effect(raw_effect)
            if not is_valid:
                issues.append(
                    DataQualityIssue(
                        dataset=dataset_name,
                        line_number=line_no,
                        field="Type",
                        raw_value=raw_effect,
                        message=f"Invalid interaction type '{raw_effect}' normalized to Unknown (0).",
                    )
                )

            pmids, dois, other_refs = parse_citations(raw_citation)
            records.append(
                EvidenceRecord(
                    source=source,
                    target=target,
                    effect=effect,
                    database=dataset_name,
                    species=species,
                    source_type=infer_molecule_type(source, default=MoleculeType.TF),
                    target_type=infer_molecule_type(target, default=MoleculeType.GENE),
                    pmids=pmids,
                    dois=dois,
                    other_refs=other_refs,
                    evidence_tier=EvidenceTier.CURATED_LITERATURE,
                    raw_citation=raw_citation,
                )
            )

    return LoadResult(
        dataset_name=dataset_name,
        records=records,
        issues=issues,
        skipped_rows=skipped,
    )


def load_regnetwork_tsv(
    path: str | Path,
    *,
    dataset_name: str = "RegNetwork Human",
    species: Species = Species.HUMAN,
) -> LoadResult:
    """Load a 3- or 4-column RegNetwork file and flag malformed tokens like '#NAME?'."""
    file_path = Path(path)
    records: list[EvidenceRecord] = []
    issues: list[DataQualityIssue] = []
    skipped = 0

    with file_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for line_no, raw_row in enumerate(reader, start=1):
            row = [cell.strip() for cell in raw_row]
            if not any(row):
                continue
            if line_no == 1 and _looks_like_header(row):
                continue
            if len(row) < 3 or not row[0] or not row[1]:
                skipped += 1
                issues.append(
                    DataQualityIssue(
                        dataset=dataset_name,
                        line_number=line_no,
                        field="row",
                        raw_value="\t".join(row),
                        message="Skipped malformed row (expected at least 3 columns with non-empty source/target).",
                    )
                )
                continue

            source, target, raw_effect = row[0], row[1], row[2]
            raw_citation = row[3] if len(row) >= 4 else ""
            effect, is_valid = normalize_effect(raw_effect)
            if not is_valid:
                issues.append(
                    DataQualityIssue(
                        dataset=dataset_name,
                        line_number=line_no,
                        field="Type",
                        raw_value=raw_effect,
                        message=(
                            f"Corrupted or unrecognized interaction type '{raw_effect}' "
                            f"for {source} -> {target}; normalized to Unknown (0)."
                        ),
                    )
                )

            pmids, dois, other_refs = parse_citations(raw_citation)
            records.append(
                EvidenceRecord(
                    source=source,
                    target=target,
                    effect=effect,
                    database=dataset_name,
                    species=species,
                    source_type=infer_molecule_type(source, default=MoleculeType.TF),
                    target_type=infer_molecule_type(target, default=MoleculeType.GENE),
                    pmids=pmids,
                    dois=dois,
                    other_refs=other_refs,
                    evidence_tier=EvidenceTier.CURATED_LITERATURE,
                    raw_citation=raw_citation,
                )
            )

    return LoadResult(
        dataset_name=dataset_name,
        records=records,
        issues=issues,
        skipped_rows=skipped,
    )


def load_dataset_by_name(dataset_name: str) -> LoadResult:
    """Load one of the registered bundled datasets by display name."""
    spec = BUNDLED_DATASETS.get(dataset_name)
    if spec is None:
        raise KeyError(f"Unknown bundled dataset: '{dataset_name}'.")
    if not spec.path.exists():
        raise FileNotFoundError(f"Bundled dataset file not found: {spec.path}")

    if spec.format_kind == "trrust":
        return load_trrust_tsv(spec.path, dataset_name=spec.name, species=spec.species)
    if spec.format_kind == "regnetwork":
        return load_regnetwork_tsv(spec.path, dataset_name=spec.name, species=spec.species)
    raise ValueError(f"Unsupported format_kind '{spec.format_kind}' for dataset '{spec.name}'.")


def load_delimited_text(
    text: str,
    *,
    dataset_name: str = "User Input",
    delimiter: str | None = None,
    default_species: Species = Species.HUMAN,
    column_map: dict[str, str] | None = None,
) -> LoadResult:
    """Parse user-uploaded or pasted TSV/CSV/semicolon GRN text flexibly."""
    cleaned = text.lstrip("\ufeff")
    if not cleaned.strip():
        return LoadResult(dataset_name=dataset_name, records=[], issues=[])

    sep = delimiter or _detect_delimiter(cleaned)
    reader = csv.reader(io.StringIO(cleaned, newline=""), delimiter=sep)
    rows = [[cell.strip() for cell in r] for r in reader]
    non_empty = [(idx + 1, r) for idx, r in enumerate(rows) if any(r)]
    if not non_empty:
        return LoadResult(dataset_name=dataset_name, records=[], issues=[])

    first_line_no, first_row = non_empty[0]
    has_header = _looks_like_header(first_row) or (column_map is not None)

    issues: list[DataQualityIssue] = []
    records: list[EvidenceRecord] = []
    skipped = 0

    if has_header:
        headers = first_row
        data_rows = non_empty[1:]
        if column_map:
            lower_headers = [h.lower() for h in headers]

            def mapped_idx(key: str) -> int | None:
                col_name = column_map.get(key)
                if not col_name:
                    return None
                try:
                    return lower_headers.index(col_name.strip().lower())
                except ValueError:
                    return None

            src_i = mapped_idx("source")
            tgt_i = mapped_idx("target")
            eff_i = mapped_idx("effect")
            cit_i = mapped_idx("citation")
            db_i = mapped_idx("database")
            sp_i = mapped_idx("species")
            st_i = mapped_idx("source_type")
            tt_i = mapped_idx("target_type")
            conf_i = mapped_idx("confidence")
            ctx_i = mapped_idx("context")
        else:
            src_i = _find_col(headers, _SOURCE_HEADERS)
            tgt_i = _find_col(headers, _TARGET_HEADERS)
            eff_i = _find_col(headers, _EFFECT_HEADERS)
            cit_i = _find_col(headers, _CITATION_HEADERS)
            db_i = _find_col(headers, _DATABASE_HEADERS)
            sp_i = _find_col(headers, _SPECIES_HEADERS)
            st_i = _find_col(headers, _SOURCE_TYPE_HEADERS)
            tt_i = _find_col(headers, _TARGET_TYPE_HEADERS)
            conf_i = _find_col(headers, _CONFIDENCE_HEADERS)
            ctx_i = _find_col(headers, _CONTEXT_HEADERS)

        if src_i is None or tgt_i is None:
            raise ValueError(
                f"Could not locate Source/Target columns in header on line {first_line_no}: {headers}"
            )
    else:
        data_rows = non_empty
        src_i, tgt_i = 0, 1
        eff_i = 2 if len(first_row) >= 3 else None
        cit_i = 3 if len(first_row) >= 4 else None
        db_i = sp_i = st_i = tt_i = conf_i = ctx_i = None

    def get_cell(row: list[str], idx: int | None) -> str:
        if idx is None or idx >= len(row):
            return ""
        return row[idx]

    for line_no, row in data_rows:
        source = get_cell(row, src_i)
        target = get_cell(row, tgt_i)
        if not source or not target:
            skipped += 1
            issues.append(
                DataQualityIssue(
                    dataset=dataset_name,
                    line_number=line_no,
                    field="source/target",
                    raw_value=sep.join(row),
                    message="Skipped row with missing source or target gene symbol.",
                )
            )
            continue

        raw_effect = get_cell(row, eff_i)
        effect, is_valid = normalize_effect(raw_effect)
        if not is_valid:
            issues.append(
                DataQualityIssue(
                    dataset=dataset_name,
                    line_number=line_no,
                    field="effect",
                    raw_value=raw_effect,
                    message=f"Unrecognized effect '{raw_effect}' normalized to Unknown (0).",
                )
            )

        raw_cit = get_cell(row, cit_i)
        pmids, dois, other_refs = parse_citations(raw_cit)
        database = get_cell(row, db_i) or dataset_name
        species = _parse_species(get_cell(row, sp_i), default=default_species)
        src_type = _parse_molecule_type(get_cell(row, st_i), source, default=MoleculeType.UNKNOWN)
        tgt_type = _parse_molecule_type(get_cell(row, tt_i), target, default=MoleculeType.UNKNOWN)
        context = get_cell(row, ctx_i)

        conf_val: float | None = None
        raw_conf = get_cell(row, conf_i)
        if raw_conf:
            try:
                conf_val = float(raw_conf)
            except ValueError:
                issues.append(
                    DataQualityIssue(
                        dataset=dataset_name,
                        line_number=line_no,
                        field="confidence",
                        raw_value=raw_conf,
                        message=f"Non-numeric confidence '{raw_conf}' ignored.",
                    )
                )

        tier = (
            EvidenceTier.USER_MANUAL
            if dataset_name in ("User Input", "Uploaded File")
            else EvidenceTier.CURATED_LITERATURE
        )
        records.append(
            EvidenceRecord(
                source=source,
                target=target,
                effect=effect,
                database=database,
                species=species,
                source_type=src_type,
                target_type=tgt_type,
                pmids=pmids,
                dois=dois,
                other_refs=other_refs,
                evidence_tier=tier,
                confidence_score=conf_val,
                context=context,
                raw_citation=raw_cit,
            )
        )

    return LoadResult(
        dataset_name=dataset_name,
        records=records,
        issues=issues,
        skipped_rows=skipped,
    )


def load_delimited_file(
    path: str | Path,
    *,
    dataset_name: str | None = None,
    delimiter: str | None = None,
    default_species: Species = Species.HUMAN,
    column_map: dict[str, str] | None = None,
) -> LoadResult:
    """Load a local TSV/CSV file using ``load_delimited_text``."""
    file_path = Path(path)
    content = file_path.read_text(encoding="utf-8-sig")
    return load_delimited_text(
        content,
        dataset_name=dataset_name or file_path.name,
        delimiter=delimiter,
        default_species=default_species,
        column_map=column_map,
    )
