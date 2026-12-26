"""Dataset registry, local/remote GRN loaders, OmniPath, and HGNC normalizer."""

from grn_viz.data.hgnc import GeneSymbolMatch, HGNCSymbolResolver
from grn_viz.data.loaders import (
    load_dataset_by_name,
    load_delimited_file,
    load_delimited_text,
    load_regnetwork_tsv,
    load_trrust_tsv,
)
from grn_viz.data.omnipath import (
    OMNIPATH_DATASETS,
    OmniPathDatasetSpec,
    fetch_omnipath_interactions,
    parse_omnipath_records,
)
from grn_viz.data.registry import (
    BUNDLED_DATASETS,
    REPO_ROOT,
    DatasetSpec,
    list_bundled_datasets,
)
from grn_viz.data.remote_datasets import (
    DEFAULT_DATASET_CACHE_DIR,
    REGNETWORK_2025_PORTAL_URL,
    TRRUST_V2_URLS,
    fetch_trrust_v2,
    load_regnetwork_2025_file,
    load_regnetwork_2025_text,
)

__all__ = [
    "BUNDLED_DATASETS",
    "DEFAULT_DATASET_CACHE_DIR",
    "DatasetSpec",
    "GeneSymbolMatch",
    "HGNCSymbolResolver",
    "OMNIPATH_DATASETS",
    "OmniPathDatasetSpec",
    "REGNETWORK_2025_PORTAL_URL",
    "REPO_ROOT",
    "TRRUST_V2_URLS",
    "fetch_omnipath_interactions",
    "fetch_trrust_v2",
    "list_bundled_datasets",
    "load_dataset_by_name",
    "load_delimited_file",
    "load_delimited_text",
    "load_regnetwork_2025_file",
    "load_regnetwork_2025_text",
    "load_regnetwork_tsv",
    "load_trrust_tsv",
    "parse_omnipath_records",
]
