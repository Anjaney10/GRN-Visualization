"""Lightweight pure-Python expression-based GRN inference (no heavy ML deps).

Supports:
- Pearson correlation (exact Student-t p-value + BH FDR)
- Spearman rank correlation (tie-aware ranks + exact Student-t p-value + BH FDR)
- First-order partial correlation screening (removes links that vanish when
  conditioned on a third regulator/gene, reducing indirect false positives)
- Time-series lag-1 cross-correlation (X(t) -> Y(t+1) directional screening)

All outputs carry ``EvidenceTier.STATISTICAL_INFERRED`` to clearly mark them
as observational associations rather than proof of causality.
"""

from __future__ import annotations

import csv
import io
import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass

from grn_viz.core.schema import (
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    MoleculeType,
    Species,
)


@dataclass(frozen=True)
class ExpressionMatrix:
    """Numeric expression matrix stored as ``genes -> list[float]`` across samples."""

    samples: tuple[str, ...]
    values: dict[str, tuple[float, ...]]

    @property
    def gene_count(self) -> int:
        return len(self.values)

    @property
    def sample_count(self) -> int:
        return len(self.samples)

    @property
    def genes(self) -> list[str]:
        return sorted(self.values.keys())


@dataclass(frozen=True)
class InferredLink:
    """One statistically inferred regulator-target association."""

    source: str
    target: str
    method: str
    correlation: float
    partial_correlation: float | None
    best_confounder: str
    p_value: float
    fdr: float
    n_samples: int

    @property
    def sign(self) -> InteractionSign:
        if self.correlation > 0:
            return InteractionSign.ACTIVATION
        if self.correlation < 0:
            return InteractionSign.INHIBITION
        return InteractionSign.UNKNOWN


# ---------------------------------------------------------------------------
# Pure-Python math helpers (exact Student-t CDF via regularized incomplete beta)
# ---------------------------------------------------------------------------
def _betacf(a: float, b: float, x: float) -> float:
    max_iter = 200
    eps = 3.0e-10
    fpmin = 1.0e-30
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def _betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _corr_two_sided_pvalue(r: float, n: int, df_offset: int = 2) -> float:
    df = n - df_offset
    if df <= 0:
        return 1.0
    r_clamped = max(-1.0, min(1.0, r))
    if abs(r_clamped) >= 1.0 - 1e-12:
        return 0.0
    t_sq = (r_clamped * r_clamped * df) / (1.0 - r_clamped * r_clamped)
    x = df / (df + t_sq)
    return max(0.0, min(1.0, _betainc(0.5 * df, 0.5, x)))


def _ranks(values: Sequence[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda pair: pair[1])
    out = [0.0] * len(values)
    i = 0
    while i < len(indexed):
        j = i
        while j + 1 < len(indexed) and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            out[indexed[k][0]] = avg_rank
        i = j + 1
    return out


def _pearson(xs: Sequence[float], ys: Sequence[float]) -> float:
    n = len(xs)
    if n < 3:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    num = 0.0
    dx2 = 0.0
    dy2 = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        dy = y - my
        num += dx * dy
        dx2 += dx * dx
        dy2 += dy * dy
    denom = math.sqrt(dx2 * dy2)
    return (num / denom) if denom > 1e-12 else 0.0


def _partial_corr(r_xy: float, r_xz: float, r_yz: float) -> float:
    denom = math.sqrt(max(0.0, (1.0 - r_xz * r_xz) * (1.0 - r_yz * r_yz)))
    if denom < 1e-12:
        return 0.0
    return max(-1.0, min(1.0, (r_xy - r_xz * r_yz) / denom))


def benjamini_hochberg(p_values: Sequence[float]) -> list[float]:
    """Compute Benjamini-Hochberg adjusted FDR q-values preserving input order."""
    m = len(p_values)
    if m == 0:
        return []
    indexed = sorted(enumerate(p_values), key=lambda pair: pair[1])
    adjusted = [1.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        orig_idx, pval = indexed[rank_idx]
        rank = rank_idx + 1
        q = min(prev, pval * m / rank)
        q = max(0.0, min(1.0, q))
        adjusted[orig_idx] = q
        prev = q
    return adjusted


# ---------------------------------------------------------------------------
# Expression matrix parsing & inference
# ---------------------------------------------------------------------------
def parse_expression_matrix(
    text: str,
    *,
    genes_as_rows: bool = True,
) -> ExpressionMatrix:
    """Parse a TSV/CSV numeric expression matrix into ``ExpressionMatrix``."""
    cleaned = text.lstrip("\ufeff")
    if not cleaned.strip():
        raise ValueError("Expression matrix input is empty.")
    first = "\n".join(cleaned.splitlines()[:5])
    delimiter = "\t" if first.count("\t") >= first.count(",") else ","
    reader = csv.reader(io.StringIO(cleaned, newline=""), delimiter=delimiter)
    rows = [[c.strip() for c in r] for r in reader if any(c.strip() for c in r)]
    if len(rows) < 2 or len(rows[0]) < 4:
        raise ValueError("Expected header plus at least 3 sample columns and 1 gene row.")

    col_headers = rows[0][1:]
    data_rows = rows[1:]
    parsed_rows: list[tuple[str, list[float]]] = []
    for r in data_rows:
        name = r[0]
        if not name:
            continue
        vals: list[float] = []
        valid = True
        for token in r[1 : 1 + len(col_headers)]:
            try:
                v = float(token)
                if math.isnan(v) or math.isinf(v):
                    valid = False
                    break
                vals.append(v)
            except ValueError:
                valid = False
                break
        if valid and len(vals) == len(col_headers):
            parsed_rows.append((name, vals))

    if not parsed_rows:
        raise ValueError("No valid numeric rows found in expression matrix.")

    if genes_as_rows:
        return ExpressionMatrix(
            samples=tuple(col_headers),
            values={name: tuple(vals) for name, vals in parsed_rows},
        )

    # Transpose samples x genes -> genes x samples
    sample_names = tuple(name for name, _ in parsed_rows)
    gene_values: dict[str, tuple[float, ...]] = {}
    for g_idx, gene in enumerate(col_headers):
        gene_values[gene] = tuple(vals[g_idx] for _, vals in parsed_rows)
    return ExpressionMatrix(samples=sample_names, values=gene_values)


def infer_network_from_expression(
    matrix: ExpressionMatrix,
    *,
    method: str = "partial_spearman",
    regulators: Iterable[str] | None = None,
    min_abs_corr: float = 0.45,
    max_fdr: float = 0.05,
    max_edges: int = 200,
) -> list[InferredLink]:
    """Infer signed regulatory associations from ``matrix``.

    Supported ``method`` values:
    - ``"pearson"``: Pearson correlation (fast observational baseline)
    - ``"spearman"``: Spearman rank correlation (robust to outliers/monotonic nonlinearity)
    - ``"partial_spearman"``: Spearman + first-order partial correlation screen
    - ``"partial_pearson"``: Pearson + first-order partial correlation screen
    - ``"lag1_pearson"``: Time-series ``X(t) -> Y(t+1)`` directed screening
    """
    valid_methods = {"pearson", "spearman", "partial_spearman", "partial_pearson", "lag1_pearson"}
    chosen = method.strip().lower()
    if chosen not in valid_methods:
        raise ValueError(f"Unsupported inference method '{method}'. Choose from {sorted(valid_methods)}")

    genes = matrix.genes
    if len(genes) < 2 or matrix.sample_count < 4:
        return []

    use_rank = "spearman" in chosen
    use_partial = chosen.startswith("partial_")
    use_lag = chosen == "lag1_pearson"

    transformed: dict[str, Sequence[float]] = {
        g: (_ranks(matrix.values[g]) if use_rank else matrix.values[g])
        for g in genes
    }

    reg_set_upper = {r.strip().upper() for r in regulators if r.strip()} if regulators else None
    source_genes = [g for g in genes if (reg_set_upper is None or g.upper() in reg_set_upper)]
    if not source_genes:
        return []

    # Precompute full pairwise correlation lookup if partial screening is requested.
    corr_cache: dict[tuple[str, str], float] = {}
    if use_partial and not use_lag:
        for i, gi in enumerate(genes):
            corr_cache[(gi, gi)] = 1.0
            for gj in genes[i + 1 :]:
                r = _pearson(transformed[gi], transformed[gj])
                corr_cache[(gi, gj)] = r
                corr_cache[(gj, gi)] = r

    raw_candidates: list[tuple[str, str, float, float | None, str, float, int]] = []
    seen_undirected: set[tuple[str, str]] = set()

    for src in source_genes:
        for tgt in genes:
            if src == tgt:
                continue
            # Without a regulator list or time lag, correlation is symmetric -> emit once.
            if reg_set_upper is None and not use_lag:
                pair_key = (min(src, tgt), max(src, tgt))
                if pair_key in seen_undirected:
                    continue
                seen_undirected.add(pair_key)

            if use_lag:
                xs = transformed[src][:-1]
                ys = transformed[tgt][1:]
                n_eff = len(xs)
                if n_eff < 4:
                    continue
                r_val = _pearson(xs, ys)
                p_val = _corr_two_sided_pvalue(r_val, n_eff, df_offset=2)
                raw_candidates.append((src, tgt, r_val, None, "", p_val, n_eff))
                continue

            r_val = corr_cache.get((src, tgt)) if use_partial else _pearson(transformed[src], transformed[tgt])
            assert r_val is not None
            n_eff = matrix.sample_count

            if use_partial and len(genes) >= 3:
                best_pr = r_val
                best_z = ""
                for z in genes:
                    if z == src or z == tgt:
                        continue
                    pr = _partial_corr(r_val, corr_cache[(src, z)], corr_cache[(tgt, z)])
                    if abs(pr) < abs(best_pr):
                        best_pr = pr
                        best_z = z
                # Test significance using the strictest partial correlation (df = n - 3).
                p_val = _corr_two_sided_pvalue(best_pr, n_eff, df_offset=3)
                raw_candidates.append((src, tgt, r_val, best_pr, best_z, p_val, n_eff))
            else:
                p_val = _corr_two_sided_pvalue(r_val, n_eff, df_offset=2)
                raw_candidates.append((src, tgt, r_val, None, "", p_val, n_eff))

    fdrs = benjamini_hochberg([item[5] for item in raw_candidates])
    links: list[InferredLink] = []
    for (src, tgt, r_val, pr_val, z_gene, p_val, n_eff), q_val in zip(raw_candidates, fdrs):
        effective_r = pr_val if pr_val is not None else r_val
        if abs(effective_r) < min_abs_corr or q_val > max_fdr:
            continue
        links.append(
            InferredLink(
                source=src,
                target=tgt,
                method=chosen,
                correlation=round(r_val, 4),
                partial_correlation=(round(pr_val, 4) if pr_val is not None else None),
                best_confounder=z_gene,
                p_value=p_val,
                fdr=q_val,
                n_samples=n_eff,
            )
        )

    links.sort(
        key=lambda l: (
            -abs(l.partial_correlation if l.partial_correlation is not None else l.correlation),
            l.fdr,
            l.source,
            l.target,
        )
    )
    return links[:max_edges]


def inferred_links_to_records(
    links: Sequence[InferredLink],
    *,
    species: Species = Species.HUMAN,
    database_label: str = "Inferred (expression)",
    has_prior_regulators: bool = False,
) -> list[EvidenceRecord]:
    """Convert inferred links to canonical ``EvidenceRecord``s tagged as inferred."""
    records: list[EvidenceRecord] = []
    for link in links:
        score = abs(link.partial_correlation if link.partial_correlation is not None else link.correlation)
        ctx_parts = [
            f"method={link.method}",
            f"r={link.correlation:.3f}",
        ]
        if link.partial_correlation is not None:
            ctx_parts.append(f"partial_r={link.partial_correlation:.3f}")
            if link.best_confounder:
                ctx_parts.append(f"min_cond={link.best_confounder}")
        ctx_parts.append(f"fdr={link.fdr:.2e}")
        ctx_parts.append(f"n={link.n_samples}")
        ctx_parts.append("observational association")

        records.append(
            EvidenceRecord(
                source=link.source,
                target=link.target,
                effect=link.sign,
                database=database_label,
                species=species,
                source_type=(MoleculeType.TF if has_prior_regulators else MoleculeType.UNKNOWN),
                target_type=MoleculeType.GENE,
                evidence_tier=EvidenceTier.STATISTICAL_INFERRED,
                confidence_score=round(score, 3),
                context=" | ".join(ctx_parts),
            )
        )
    return records
