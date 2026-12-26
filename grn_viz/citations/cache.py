"""Lightweight local SQLite cache for papers, HGNC symbols, and API responses."""

from __future__ import annotations

import json
import sqlite3
import threading
import time
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from grn_viz.citations.models import PaperMetadata

_REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CACHE_PATH = _REPO_ROOT / ".grn_cache" / "grn_viz_cache.sqlite"
DEFAULT_PAPER_NEGATIVE_TTL = 7 * 24 * 3600  # 7 days before retrying missing PMIDs
DEFAULT_QUERY_TTL = 7 * 24 * 3600  # 7 days for OmniPath / HGNC query cache


class LocalCache:
    """Thread-safe SQLite cache avoiding redundant public API queries."""

    def __init__(self, db_path: str | Path = DEFAULT_CACHE_PATH) -> None:
        self.db_path = Path(db_path)
        self._lock = threading.Lock()
        self._is_memory = str(db_path) == ":memory:"
        if not self._is_memory:
            self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self._conn = sqlite3.connect(
            str(self.db_path),
            check_same_thread=False,
        )
        self._conn.row_factory = sqlite3.Row
        self._init_schema()

    def _init_schema(self) -> None:
        with self._lock, self._conn:
            self._conn.execute(
                """
                CREATE TABLE IF NOT EXISTS papers (
                    pmid TEXT PRIMARY KEY,
                    found INTEGER NOT NULL,
                    payload TEXT NOT NULL,
                    fetched_at REAL NOT NULL
                )
                """
            )
            self._conn.execute(
                """
                CREATE TABLE IF NOT EXISTS kv_cache (
                    namespace TEXT NOT NULL,
                    cache_key TEXT NOT NULL,
                    payload TEXT NOT NULL,
                    fetched_at REAL NOT NULL,
                    PRIMARY KEY (namespace, cache_key)
                )
                """
            )

    def close(self) -> None:
        with self._lock:
            self._conn.close()

    # ------------------------------------------------------------------
    # Paper metadata cache
    # ------------------------------------------------------------------
    def get_papers(
        self,
        pmids: Iterable[str],
        *,
        negative_ttl: float = DEFAULT_PAPER_NEGATIVE_TTL,
        now: float | None = None,
    ) -> tuple[dict[str, PaperMetadata | None], list[str]]:
        """Return ``(cached_results, missing_pmids)`` for requested PMIDs."""
        clean_pmids = list(dict.fromkeys(str(p).strip() for p in pmids if str(p).strip()))
        if not clean_pmids:
            return {}, []

        ts = time.time() if now is None else now
        cached: dict[str, PaperMetadata | None] = {}
        missing: list[str] = []

        placeholders = ",".join("?" for _ in clean_pmids)
        with self._lock:
            rows = self._conn.execute(
                f"SELECT pmid, found, payload, fetched_at FROM papers WHERE pmid IN ({placeholders})",
                clean_pmids,
            ).fetchall()

        row_map = {row["pmid"]: row for row in rows}
        for pmid in clean_pmids:
            row = row_map.get(pmid)
            if row is None:
                missing.append(pmid)
                continue
            if row["found"]:
                cached[pmid] = PaperMetadata.from_dict(json.loads(row["payload"]))
            else:
                if (ts - float(row["fetched_at"])) <= negative_ttl:
                    cached[pmid] = None
                else:
                    missing.append(pmid)
        return cached, missing

    def put_paper(self, pmid: str, paper: PaperMetadata | None, *, now: float | None = None) -> None:
        ts = time.time() if now is None else now
        found = 1 if paper is not None else 0
        payload = json.dumps(paper.to_dict(), ensure_ascii=False) if paper is not None else "{}"
        with self._lock, self._conn:
            self._conn.execute(
                """
                INSERT INTO papers (pmid, found, payload, fetched_at)
                VALUES (?, ?, ?, ?)
                ON CONFLICT(pmid) DO UPDATE SET
                    found=excluded.found,
                    payload=excluded.payload,
                    fetched_at=excluded.fetched_at
                """,
                (pmid.strip(), found, payload, ts),
            )

    def put_papers(self, items: dict[str, PaperMetadata | None], *, now: float | None = None) -> None:
        if not items:
            return
        ts = time.time() if now is None else now
        rows = [
            (
                pmid.strip(),
                1 if paper is not None else 0,
                json.dumps(paper.to_dict(), ensure_ascii=False) if paper is not None else "{}",
                ts,
            )
            for pmid, paper in items.items()
        ]
        with self._lock, self._conn:
            self._conn.executemany(
                """
                INSERT INTO papers (pmid, found, payload, fetched_at)
                VALUES (?, ?, ?, ?)
                ON CONFLICT(pmid) DO UPDATE SET
                    found=excluded.found,
                    payload=excluded.payload,
                    fetched_at=excluded.fetched_at
                """,
                rows,
            )

    # ------------------------------------------------------------------
    # Generic JSON namespace cache (HGNC, OmniPath, etc.)
    # ------------------------------------------------------------------
    def get_json(
        self,
        namespace: str,
        cache_key: str,
        *,
        ttl: float | None = DEFAULT_QUERY_TTL,
        ignore_ttl: bool = False,
        now: float | None = None,
    ) -> tuple[bool, Any]:
        """Return ``(hit, value)`` from ``kv_cache``."""
        ts = time.time() if now is None else now
        with self._lock:
            row = self._conn.execute(
                "SELECT payload, fetched_at FROM kv_cache WHERE namespace = ? AND cache_key = ?",
                (namespace, cache_key),
            ).fetchone()
        if row is None:
            return False, None
        if not ignore_ttl and ttl is not None and (ts - float(row["fetched_at"])) > ttl:
            return False, None
        return True, json.loads(row["payload"])

    def put_json(
        self,
        namespace: str,
        cache_key: str,
        value: Any,
        *,
        now: float | None = None,
    ) -> None:
        ts = time.time() if now is None else now
        payload = json.dumps(value, ensure_ascii=False)
        with self._lock, self._conn:
            self._conn.execute(
                """
                INSERT INTO kv_cache (namespace, cache_key, payload, fetched_at)
                VALUES (?, ?, ?, ?)
                ON CONFLICT(namespace, cache_key) DO UPDATE SET
                    payload=excluded.payload,
                    fetched_at=excluded.fetched_at
                """,
                (namespace, cache_key, payload, ts),
            )

    def stats(self) -> dict[str, int]:
        with self._lock:
            paper_total = self._conn.execute(
                "SELECT COUNT(*) FROM papers WHERE found = 1"
            ).fetchone()[0]
            paper_missing = self._conn.execute(
                "SELECT COUNT(*) FROM papers WHERE found = 0"
            ).fetchone()[0]
            ns_rows = self._conn.execute(
                "SELECT namespace, COUNT(*) AS cnt FROM kv_cache GROUP BY namespace"
            ).fetchall()
        result: dict[str, int] = {
            "papers_cached": int(paper_total),
            "papers_negative_cached": int(paper_missing),
        }
        for row in ns_rows:
            result[f"ns:{row['namespace']}"] = int(row["cnt"])
        return result

    def clear(self) -> None:
        with self._lock, self._conn:
            self._conn.execute("DELETE FROM papers")
            self._conn.execute("DELETE FROM kv_cache")
