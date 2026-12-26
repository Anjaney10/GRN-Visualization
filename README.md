# GRN-Visualization

GRN-Visualization is a modular Python toolkit and Streamlit application for exploring, auditing, editing, analyzing, and visualizing gene regulatory networks (GRNs).

## Features

- **Sigma.js + Graphology WebGL visualization (`grn_viz/viz/sigma_component/`)**:
  - Pre-built static bundle committed under `frontend/dist/` (no Node.js required on Streamlit Community Cloud).
  - Custom WebGL **T-bar inhibition shader**, directed **activation arrows**, muted **Unknown (0)** edges, **conflict-split parallel curved edges** (`+` and `-`), self-loops, hover neighbor isolation, in-graph gene search, zoom/fit controls, ForceAtlas2 layout toggle, light/dark theme inheritance, and **TF regulon activity color overlays**.
  - **Bidirectional edge & node clicks** open the **Evidence & DOI Inspector** drawer.
- **Causal inference, motifs & perturbation (`grn_viz/causal/`)** — pure Python, zero heavy ML deps:
  - Epistemic evidence tiers (`interventional` > `curated_literature` > `user_manual` > `binding_prior` > `statistical_inferred`) + conflict auditing.
  - Signed causal paths (`∏ sign(e)`), coherence summaries, autoregulation, 2-node feedback/toggle switches, and Alon C1–C4 / I1–I4 3-node Feed-Forward Loops.
  - Lightweight expression inference (Pearson, Spearman, first-order partial correlation, time-series lag-1) with Student-*t* *p*-values and BH FDR.
  - *In-silico* knockout/overexpression diffusion and KO/DE concordance validation with optional promotion to `interventional` evidence records.
- **Community analytics (`grn_viz/analytics/`)**:
  - Master-regulator centrality (in/out-degree, betweenness, pure-Python PageRank, SCC sizes, roles) and greedy modularity communities.
  - Lightweight decoupleR-style signed **TF regulon activity scoring** from DE log2FC tables with live node-color overlay.
  - **Multi-database diff / comparison** (shared agree, shared conflict, shared mixed, unique edges, Jaccard similarity, sign agreement rate).
- **Modern GRN databases (`grn_viz/data/`)**: Bundled [TRRUST Human](https://doi.org/10.1038/srep11432) and legacy [RegNetwork Human](https://doi.org/10.1093/database/bav095), plus **OmniPath** (**CollecTRI**, **DoRothEA A–E**, **TF-target**, **TF→miRNA**, **miRNA→mRNA**, **lncRNA→mRNA**, **OmniPath/SignaLink**; Human & Mouse), **TRRUST v2** (Human & Mouse), **RegNetwork 2025/2026** (Human & Mouse + ncRNA), and **HGNC** normalization.
- **Citations, privacy & rate limits (`grn_viz/citations/`, `grn_viz/net/`)**:
  - Rate-limited **Europe PMC → OpenAlex → NCBI E-utilities** resolver with SQLite cache, **BibTeX / RIS** export, and **Offline mode** defaulting to ON.
  - No secrets, emails, or API keys are stored in the repository. Optional `NCBI_API_KEY`, `NCBI_EMAIL`, `OPENALEX_API_KEY`, and `OPENALEX_MAILTO` are read solely from environment variables if supplied by the deployer.
  - `.streamlit/config.toml` sets `gatherUsageStats = false`.
- **Interoperable exports (`grn_viz/io/`)**: Evidence TSV, Aggregated TSV, reproducible JSON snapshot, **CX2 (NDEx / Cytoscape)**, **GraphML**, **GML**, **SIF**, and publication-ready **vector SVG**.

## Demo Datasets (`examples/`)

Ready-to-upload synthetic files for quick testing on Streamlit Cloud:
- `examples/demo_expression_matrix.tsv` — 10 genes × 12 samples for testing partial/rank correlation inference.
- `examples/demo_tp53_ko_de.tsv` — synthetic `TP53` knockout DE table matching TRRUST targets for testing **KO/DE validation** and **TF regulon activity overlay**.
- `examples/demo_regnetwork_2025_ncrna.tsv` — sample TF/miRNA/lncRNA/circRNA table with confidence scores for testing the **RegNetwork 2025/2026** importer.

## Architecture

```text
grn_viz/
├── core/        # Canonical schema, MultiDiGraph network, undo/redo, JSON snapshots
├── data/        # Bundled loaders, OmniPath, TRRUST v2, RegNetwork 2025, HGNC
├── citations/   # PaperMetadata, SQLite LocalCache, Europe PMC/OpenAlex/NCBI resolver
├── net/         # PoliteHttpClient, RateLimiter, offline gating
├── causal/      # Epistemic tiers, signed paths/motifs, expression inference, perturbation
├── analytics/   # Centrality, communities, TF regulon activity, database diff
├── io/          # TSV, JSON snapshot, CX2, GraphML, GML, SIF, vector SVG
└── viz/         # Pure-Python layouts, Sigma.js payload, PyVis fallback, WebGL component + dist/
app.py           # Streamlit UI (grn_visualization.py delegates here for compatibility)
examples/        # Synthetic demo TSV files
scripts/         # Stress benchmark runner (benchmark.py)
tests/           # Automated offline/mocked unit tests
.streamlit/      # Privacy-safe Streamlit theme and server config
.github/         # GitHub Actions CI (pytest + Sigma.js frontend build check)
```

## Local Installation & Usage

```bash
git clone https://github.com/Anjaney10/GRN-Visualization.git
cd GRN-Visualization
pip install -r requirements.txt
streamlit run app.py
```

`streamlit run grn_visualization.py` also works as a compatibility shim.

To run tests and benchmarks without Streamlit/pandas:

```bash
pip install -e ".[dev]"
pytest
python scripts/benchmark.py
```

To rebuild the Sigma.js frontend bundle after editing JS/CSS:

```bash
cd grn_viz/viz/sigma_component/frontend
npm install
npm run build
```

## Deploying to Streamlit Community Cloud

1. Push your branch/changes to GitHub (make sure `grn_viz/viz/sigma_component/frontend/dist/` is committed and `.grn_cache/` / `node_modules/` remain ignored).
2. In Streamlit Community Cloud, click **New app**, pick your repository/branch, and set **Main file path** to `app.py`.
3. Optionally configure `NCBI_API_KEY`, `NCBI_EMAIL`, `OPENALEX_API_KEY`, or `OPENALEX_MAILTO` in **App Settings → Secrets** if you expect heavy live citation traffic (never commit them to Git).
4. Once live, verify:
   - Sigma.js WebGL renders activation arrows, custom **T-bar inhibition caps**, and conflict-split curved edges.
   - Clicking an edge opens the **Evidence & DOI Inspector** and updates cleanly across edges.
   - Toggling **Offline mode** off lets OmniPath / HGNC / Europe PMC resolve cleanly.

## License

[MIT License](LICENSE)
