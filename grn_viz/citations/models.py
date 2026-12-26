"""Paper metadata schema and BibTeX/RIS exporters."""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any

_FIRST_WORD_RE = re.compile(r"[A-Za-z0-9]+")


@dataclass(frozen=True)
class PaperMetadata:
    """Minimal bibliographic metadata returned by Europe PMC, OpenAlex, or NCBI."""

    pmid: str
    doi: str = ""
    title: str = ""
    authors: str = ""
    journal: str = ""
    year: str = ""
    pmcid: str = ""
    source_api: str = ""

    @property
    def pubmed_url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/" if self.pmid else ""

    @property
    def doi_url(self) -> str:
        return f"https://doi.org/{self.doi}" if self.doi else ""

    @property
    def cite_key(self) -> str:
        author_part = "ref"
        if self.authors:
            match = _FIRST_WORD_RE.search(self.authors.split(",")[0])
            if match:
                author_part = match.group(0).lower()
        year_part = self.year if self.year else "nd"
        id_part = f"pmid{self.pmid}" if self.pmid else "doi"
        return f"{author_part}{year_part}{id_part}"

    def to_dict(self) -> dict[str, Any]:
        return {
            "pmid": self.pmid,
            "doi": self.doi,
            "title": self.title,
            "authors": self.authors,
            "journal": self.journal,
            "year": self.year,
            "pmcid": self.pmcid,
            "source_api": self.source_api,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> PaperMetadata:
        return cls(
            pmid=str(data.get("pmid", "")).strip(),
            doi=str(data.get("doi", "")).strip(),
            title=str(data.get("title", "")).strip(),
            authors=str(data.get("authors", "")).strip(),
            journal=str(data.get("journal", "")).strip(),
            year=str(data.get("year", "")).strip(),
            pmcid=str(data.get("pmcid", "")).strip(),
            source_api=str(data.get("source_api", "")).strip(),
        )

    def to_bibtex(self) -> str:
        lines = [f"@article{{{self.cite_key},"]
        if self.title:
            clean_title = self.title.rstrip(".")
            lines.append(f"  title = {{{clean_title}}},")
        if self.authors:
            lines.append(f"  author = {{{self.authors}}},")
        if self.journal:
            lines.append(f"  journal = {{{self.journal}}},")
        if self.year:
            lines.append(f"  year = {{{self.year}}},")
        if self.doi:
            lines.append(f"  doi = {{{self.doi}}},")
        if self.pmid:
            lines.append(f"  pmid = {{{self.pmid}}},")
            lines.append(f"  url = {{{self.pubmed_url}}},")
        lines.append("}")
        return "\n".join(lines)

    def to_ris(self) -> str:
        lines = ["TY  - JOUR"]
        if self.title:
            lines.append(f"TI  - {self.title.rstrip('.')}")
        if self.authors:
            for author in self.authors.split(","):
                clean = author.strip()
                if clean:
                    lines.append(f"AU  - {clean}")
        if self.journal:
            lines.append(f"JO  - {self.journal}")
        if self.year:
            lines.append(f"PY  - {self.year}")
        if self.doi:
            lines.append(f"DO  - {self.doi}")
        if self.pmid:
            lines.append(f"AN  - PMID:{self.pmid}")
            lines.append(f"UR  - {self.pubmed_url}")
        lines.append("ER  - ")
        return "\n".join(lines)


def papers_to_bibtex(papers: Iterable[PaperMetadata]) -> str:
    """Render an iterable of ``PaperMetadata`` entries as a BibTeX string."""
    return "\n\n".join(paper.to_bibtex() for paper in papers)


def papers_to_ris(papers: Iterable[PaperMetadata]) -> str:
    """Render an iterable of ``PaperMetadata`` entries as a RIS string."""
    return "\n\n".join(paper.to_ris() for paper in papers)
