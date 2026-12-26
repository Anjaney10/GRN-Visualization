"""Streamlit entry point for GRN-Visualization (Phases 0–2)."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from grn_viz.analytics import (
    compare_databases,
    compute_centrality_table,
    detect_communities,
    score_regulon_activity,
)
from grn_viz.causal import (
    assess_network_evidence,
    detect_regulatory_motifs,
    find_signed_paths,
    infer_network_from_expression,
    inferred_links_to_records,
    parse_de_table,
    parse_expression_matrix,
    promote_validated_records,
    simulate_perturbation,
    summarize_cascade_coherence,
    summarize_conflicts,
    validate_with_perturbation_data,
)
from grn_viz.citations.cache import LocalCache
from grn_viz.citations.models import PaperMetadata, papers_to_bibtex, papers_to_ris
from grn_viz.citations.resolver import CitationResolver
from grn_viz.core.network import GRNNetwork
from grn_viz.core.schema import (
    AggregatedEdge,
    DataQualityIssue,
    EvidenceRecord,
    EvidenceTier,
    InteractionSign,
    LoadResult,
    MoleculeType,
    Species,
    parse_citations,
)
from grn_viz.core.state import network_from_json
from grn_viz.data.hgnc import HGNCSymbolResolver
from grn_viz.data.loaders import load_dataset_by_name, load_delimited_text
from grn_viz.data.omnipath import OMNIPATH_DATASETS, fetch_omnipath_interactions
from grn_viz.data.registry import BUNDLED_DATASETS, list_bundled_datasets
from grn_viz.data.remote_datasets import (
    REGNETWORK_2025_PORTAL_URL,
    fetch_trrust_v2,
    load_regnetwork_2025_text,
)
from grn_viz.io.export import (
    export_aggregated_tsv,
    export_evidence_tsv,
    export_snapshot_json,
)
from grn_viz.io.interop import (
    export_cx2,
    export_gml,
    export_graphml,
    export_sif,
    export_svg,
)
from grn_viz.net.client import OfflineModeError, PoliteHttpClient
from grn_viz.viz.layouts import AVAILABLE_LAYOUTS
from grn_viz.viz.legacy_pyvis import render_pyvis_html
from grn_viz.viz.sigma_component import sigma_grn_graph
from grn_viz.viz.sigma_payload import build_sigma_payload


@st.cache_data(show_spinner=False)
def _load_bundled_cached(dataset_name: str) -> LoadResult:
    return load_dataset_by_name(dataset_name)


@st.cache_resource
def _get_local_cache() -> LocalCache:
    return LocalCache()


def _init_state() -> None:
    defaults: dict[str, object] = {
        "network": GRNNetwork(),
        "issues": [],
        "offline_mode": True,
        "resolved_papers": {},
        "selected_edge": None,
        "selected_node": None,
        "last_sigma_seq": 0,
        "activity_overlay": None,
        "activity_table": None,
    }
    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = value


def _merge_load_result(result: LoadResult, *, replace: bool = False) -> tuple[int, int]:
    network: GRNNetwork = st.session_state.network
    if replace:
        network.clear()
        st.session_state.issues = list(result.issues)
        st.session_state.selected_edge = None
        st.session_state.selected_node = None
    else:
        existing_keys = {
            (i.dataset, i.line_number, i.field, i.raw_value) for i in st.session_state.issues
        }
        for issue in result.issues:
            key = (issue.dataset, issue.line_number, issue.field, issue.raw_value)
            if key not in existing_keys:
                st.session_state.issues.append(issue)
                existing_keys.add(key)

    return network.add_records(result.records)


def _render_sidebar() -> dict[str, object]:
    network: GRNNetwork = st.session_state.network
    cache = _get_local_cache()

    with st.sidebar:
        st.header("Settings & Filters")
        st.session_state.offline_mode = st.toggle(
            "Offline mode",
            value=st.session_state.offline_mode,
            help=(
                "When enabled (default), blocks all outbound calls to OmniPath, "
                "HGNC, Europe PMC, OpenAlex, NCBI, and GRNpedia. Cached entries "
                "remain usable offline."
            ),
        )
        cstats = cache.stats()
        st.caption(
            f"Local cache: {cstats.get('papers_cached', 0)} papers, "
            f"{sum(v for k, v in cstats.items() if k.startswith('ns:'))} API queries"
        )
        if st.button("Clear Local API Cache", use_container_width=True):
            cache.clear()
            st.session_state.resolved_papers = {}
            st.success("Cleared local SQLite cache.")

        st.divider()
        st.subheader("Visualization")
        renderer_choice = st.radio(
            "Renderer",
            options=["Sigma.js WebGL", "Legacy PyVis"],
            horizontal=True,
        )
        layout_choice = st.selectbox(
            "Layout",
            options=list(AVAILABLE_LAYOUTS),
            format_func=lambda x: {
                "layered": "Layered (TF / ncRNA -> Target)",
                "radial": "Radial (hubs centered)",
                "circular": "Circular",
                "spring": "Spring (force-directed)",
            }[x],
        )
        palette = st.selectbox(
            "Color palette",
            options=["classic", "colorblind_safe"],
            format_func=lambda p: "Classic (red/blue/purple)" if p == "classic" else "Colorblind-safe",
        )
        max_default = 2500 if renderer_choice == "Sigma.js WebGL" else 500
        max_edges = st.slider(
            "Max edges rendered",
            min_value=50,
            max_value=10000 if renderer_choice == "Sigma.js WebGL" else 2000,
            value=max_default,
            step=50,
        )

        st.divider()
        st.subheader("Edge Filters")
        available_dbs = network.databases()
        selected_dbs = st.multiselect(
            "Databases",
            options=available_dbs,
            default=available_dbs,
        )
        include_unknown = st.checkbox("Show Unknown (0) edges", value=True)
        conflicts_only = st.checkbox("Conflicts only (+ and -)", value=False)
        min_refs = st.number_input("Minimum references", min_value=0, value=0, step=1)

        st.divider()
        st.subheader("Focus Subnetwork (k-hop)")
        seed_text = st.text_input("Seed genes (comma-separated)", placeholder="e.g. TP53, MYC")
        hops = st.slider("Hops", min_value=1, max_value=3, value=1)
        direction = st.selectbox("Direction", options=["both", "downstream", "upstream"])

        st.divider()
        col_undo, col_redo = st.columns(2)
        with col_undo:
            if st.button("Undo", disabled=not network.can_undo, use_container_width=True):
                network.undo()
                st.rerun()
        with col_redo:
            if st.button("Redo", disabled=not network.can_redo, use_container_width=True):
                network.redo()
                st.rerun()
        if st.button("Clear Network", use_container_width=True):
            network.clear()
            st.session_state.issues = []
            st.session_state.selected_edge = None
            st.session_state.selected_node = None
            st.rerun()

    return {
        "renderer": renderer_choice,
        "layout": layout_choice,
        "databases": selected_dbs if available_dbs else None,
        "include_unknown": include_unknown,
        "conflicts_only": conflicts_only,
        "min_references": int(min_refs),
        "palette": palette,
        "max_edges": int(max_edges),
        "seed_genes": [s.strip() for s in seed_text.split(",") if s.strip()],
        "hops": int(hops),
        "direction": direction,
    }


def _render_modern_databases_tab() -> None:
    cache = _get_local_cache()
    offline = bool(st.session_state.offline_mode)
    http = PoliteHttpClient(offline=offline)

    if offline:
        st.info(
            "Offline mode is ON. Cached OmniPath / TRRUST v2 / HGNC entries still work; "
            "toggle Offline mode off in the sidebar to query public APIs."
        )

    st.subheader("OmniPath API (CollecTRI, DoRothEA, SignaLink & ncRNA)")
    col_ds, col_sp = st.columns([2, 1])
    with col_ds:
        op_key = st.selectbox(
            "Dataset:",
            options=list(OMNIPATH_DATASETS.keys()),
            format_func=lambda k: OMNIPATH_DATASETS[k].label,
            key="op_dataset",
        )
    with col_sp:
        op_species = st.selectbox(
            "Species:",
            options=[Species.HUMAN, Species.MOUSE],
            format_func=lambda s: s.value.title(),
            key="op_species",
        )

    spec = OMNIPATH_DATASETS[op_key]
    st.caption(f"{spec.description} DOI: [{spec.reference_doi}](https://doi.org/{spec.reference_doi})")

    col_partners, col_levels = st.columns([2, 1])
    with col_partners:
        partners_raw = st.text_input(
            "Filter by gene symbols (comma-separated, recommended):",
            placeholder="e.g. TP53, MYC, CDKN1A",
            key="op_partners",
        )
    with col_levels:
        d_levels: list[str] | None = None
        if op_key == "dorothea":
            d_levels = st.multiselect(
                "DoRothEA levels:",
                options=["A", "B", "C", "D", "E"],
                default=["A", "B", "C"],
                key="op_dlevels",
            )

    if st.button("Query & Merge OmniPath", key="btn_op_fetch"):
        partners = [p.strip() for p in partners_raw.split(",") if p.strip()] or None
        try:
            with st.spinner("Loading OmniPath interactions (cache-first, rate-limited)..."):
                result, from_cache = fetch_omnipath_interactions(
                    op_key,
                    species=op_species,
                    partners=partners,
                    dorothea_levels=d_levels,
                    http=http,
                    cache=cache,
                    offline=offline,
                )
            added, dupes = _merge_load_result(result, replace=False)
            origin = "local cache" if from_cache else "OmniPath API"
            st.success(f"Loaded from {origin}: added {added} records ({dupes} duplicates skipped).")
            st.rerun()
        except OfflineModeError as exc:
            st.warning(str(exc))
        except Exception as exc:
            st.error(f"OmniPath query failed: {exc}")

    st.divider()
    st.subheader("TRRUST v2 (Human & Mouse, cached locally)")
    t_col1, t_col2 = st.columns([2, 1])
    with t_col1:
        tr_species = st.selectbox(
            "TRRUST v2 species:",
            options=[Species.HUMAN, Species.MOUSE],
            format_func=lambda s: s.value.title(),
            key="trrust_v2_species",
        )
    with t_col2:
        tr_refresh = st.checkbox("Force refresh", value=False, key="trrust_v2_refresh")
    if st.button("Fetch & Merge TRRUST v2", key="btn_trrust_v2"):
        try:
            with st.spinner("Fetching TRRUST v2 TSV..."):
                result, from_cache = fetch_trrust_v2(
                    species=tr_species,
                    http=http,
                    force_refresh=tr_refresh,
                    offline=offline,
                )
            added, dupes = _merge_load_result(result, replace=False)
            origin = "local cache" if from_cache else "GRNpedia"
            st.success(f"Loaded from {origin}: added {added} records ({dupes} duplicates skipped).")
            st.rerun()
        except OfflineModeError as exc:
            st.warning(str(exc))
        except Exception as exc:
            st.error(f"TRRUST v2 download failed: {exc}")

    st.divider()
    st.subheader("RegNetwork 2025/2026 (Human / Mouse + miRNA, lncRNA, circRNA)")
    st.caption(
        f"Download Core or Complete tables from [{REGNETWORK_2025_PORTAL_URL}]({REGNETWORK_2025_PORTAL_URL}) "
        "and import them below (parsed with molecule biotypes and confidence scores)."
    )
    rn_file = st.file_uploader("Upload RegNetwork 2025/2026 TSV/TXT", type=["tsv", "txt", "csv"], key="rn2025_file")
    r1, r2 = st.columns(2)
    with r1:
        rn_species = st.selectbox(
            "Species:",
            options=[Species.HUMAN, Species.MOUSE],
            format_func=lambda s: s.value.title(),
            key="rn2025_species",
        )
    with r2:
        rn_min_conf = st.number_input("Min confidence (optional, 0 = all):", min_value=0.0, value=0.0, step=0.1)
    if rn_file is not None and st.button("Import RegNetwork 2025/2026", key="btn_rn2025"):
        try:
            raw_text = rn_file.getvalue().decode("utf-8-sig")
            result = load_regnetwork_2025_text(
                raw_text,
                species=rn_species,
                min_confidence=(rn_min_conf if rn_min_conf > 0 else None),
            )
            added, dupes = _merge_load_result(result, replace=False)
            st.success(f"Imported {added} records ({dupes} duplicates skipped).")
            st.rerun()
        except Exception as exc:
            st.error(f"RegNetwork 2025 parse failed: {exc}")

    st.divider()
    st.subheader("HGNC Gene Symbol Normalizer (Human only, <= 4 req/s)")
    hgnc_input = st.text_input("Symbols or aliases (comma-separated):", placeholder="e.g. p53, WAF1, c-Myc", key="hgnc_query")
    if st.button("Resolve HGNC Symbols", key="btn_hgnc"):
        tokens = [t.strip() for t in hgnc_input.split(",") if t.strip()]
        if not tokens:
            st.warning("Enter at least one human gene symbol or alias.")
        else:
            resolver = HGNCSymbolResolver(http=http, cache=cache)
            matches = resolver.resolve_many(tokens, offline=offline)
            rows = [
                {
                    "Query": q,
                    "ApprovedSymbol": m.symbol if m else "Not found / uncached",
                    "MatchedField": m.matched_field if m else "",
                    "HGNC_ID": m.hgnc_id if m else "",
                    "Entrez": m.entrez_id if m else "",
                    "Ensembl": m.ensembl_gene_id if m else "",
                }
                for q, m in matches.items()
            ]
            st.dataframe(pd.DataFrame(rows), use_container_width=True)


def _render_data_tabs() -> None:
    tab_upload, tab_paste, tab_db, tab_modern, tab_snapshot = st.tabs(
        ["File Upload", "Direct Input", "Bundled Datasets", "Modern DBs (API / v2)", "Snapshot JSON"]
    )

    with tab_upload:
        uploaded = st.file_uploader("Upload TSV or CSV file", type=["tsv", "txt", "csv"])
        col1, col2, col3 = st.columns(3)
        with col1:
            upload_species = st.selectbox(
                "Default species",
                options=[Species.HUMAN, Species.MOUSE, Species.UNKNOWN],
                format_func=lambda s: s.value.title(),
                key="upload_species",
            )
        with col2:
            upload_db = st.text_input("Database label", value="Uploaded File", key="upload_db")
        with col3:
            upload_mode = st.radio(
                "Load mode",
                options=["Merge", "Replace"],
                horizontal=True,
                key="upload_mode",
            )
        if uploaded is not None and st.button("Load Uploaded File", key="btn_load_upload"):
            try:
                raw_text = uploaded.getvalue().decode("utf-8-sig")
                result = load_delimited_text(
                    raw_text,
                    dataset_name=upload_db.strip() or uploaded.name,
                    default_species=upload_species,
                )
                added, dupes = _merge_load_result(result, replace=(upload_mode == "Replace"))
                st.success(f"Loaded {added} records ({dupes} duplicates skipped).")
                st.rerun()
            except Exception as exc:
                st.error(f"Error parsing file: {exc}")

    with tab_paste:
        example = (
            "Source\tTarget\tType\tCitation\n"
            "TP53\tCDKN1A\t1\t11753601;9916993\n"
            "TP53\tBCL2\t2\t11753601\n"
            "TP53\tCDKN1A\t2\t16281084\n"
            "AATF\tTP53\t0\t17157788"
        )
        pasted = st.text_area("Paste TSV/CSV data:", value=example, height=180)
        if st.button("Parse & Merge Input", key="btn_parse_paste"):
            try:
                result = load_delimited_text(pasted, dataset_name="User Input")
                added, dupes = _merge_load_result(result, replace=False)
                st.success(f"Merged {added} records ({dupes} duplicates skipped).")
                st.rerun()
            except Exception as exc:
                st.error(f"Error parsing pasted input: {exc}")

    with tab_db:
        dataset_names = list_bundled_datasets()
        selected = st.selectbox("Select bundled dataset:", dataset_names, key="bundled_ds")
        spec = BUNDLED_DATASETS[selected]
        st.caption(
            f"{spec.notes} Reference DOI: [{spec.reference_doi}](https://doi.org/{spec.reference_doi})"
        )

        col_load_merge, col_load_replace = st.columns(2)
        with col_load_merge:
            if st.button("Load & Merge Full Dataset", key="btn_merge_ds", use_container_width=True):
                result = _load_bundled_cached(selected)
                added, dupes = _merge_load_result(result, replace=False)
                st.success(f"Merged {added} records from {selected} ({dupes} duplicates skipped).")
                st.rerun()
        with col_load_replace:
            if st.button("Replace With Full Dataset", key="btn_replace_ds", use_container_width=True):
                result = _load_bundled_cached(selected)
                added, dupes = _merge_load_result(result, replace=True)
                st.success(f"Loaded {added} records from {selected} ({dupes} duplicates skipped).")
                st.rerun()

        st.subheader("Search Gene Interaction (case-insensitive)")
        c1, c2, c3 = st.columns([2, 2, 2])
        with c1:
            q_src = st.text_input("Source gene:", key="q_src", placeholder="e.g. TP53")
        with c2:
            q_tgt = st.text_input("Target gene:", key="q_tgt", placeholder="e.g. CDKN1A")
        with c3:
            q_ds = st.selectbox("Search dataset:", dataset_names, key="q_ds")

        if st.button("Find & Add Interaction", key="btn_find_interaction"):
            if not q_src.strip() and not q_tgt.strip():
                st.warning("Enter a source gene, a target gene, or both.")
            else:
                result = _load_bundled_cached(q_ds)
                temp_net = GRNNetwork(result.records)
                matches = temp_net.search_records(source=q_src, target=q_tgt)
                if matches:
                    added, dupes = st.session_state.network.add_records(matches)
                    st.success(
                        f"Found {len(matches)} evidence records in {q_ds}; "
                        f"added {added} new ({dupes} already present)."
                    )
                    st.dataframe(pd.DataFrame([m.to_tsv_row() for m in matches]), use_container_width=True)
                else:
                    st.warning(f"No matching interactions found in {q_ds}.")

    with tab_modern:
        _render_modern_databases_tab()

    with tab_snapshot:
        snap_file = st.file_uploader("Restore GRN JSON snapshot", type=["json"], key="snap_upload")
        if snap_file is not None and st.button("Restore Snapshot", key="btn_restore_snap"):
            try:
                restored, meta = network_from_json(snap_file.getvalue().decode("utf-8"))
                st.session_state.network = restored
                st.session_state.issues = []
                st.session_state.selected_edge = None
                st.session_state.selected_node = None
                st.success(
                    f"Restored {restored.node_count} nodes and {restored.record_count} evidence records."
                )
                if meta:
                    st.json(meta)
                st.rerun()
            except Exception as exc:
                st.error(f"Invalid snapshot JSON: {exc}")


def _render_quality_warnings() -> None:
    issues: list[DataQualityIssue] = st.session_state.issues
    if not issues:
        return
    with st.expander(f"Data quality notices ({len(issues)})", expanded=False):
        rows = [
            {
                "Dataset": i.dataset,
                "Line": i.line_number,
                "Field": i.field,
                "RawValue": i.raw_value,
                "Message": i.message,
            }
            for i in issues
        ]
        st.dataframe(pd.DataFrame(rows), use_container_width=True)


def _handle_sigma_event(event: dict[str, object] | None) -> None:
    if not event:
        return
    seq = int(event.get("seq", 0))
    if seq <= st.session_state.last_sigma_seq:
        return
    st.session_state.last_sigma_seq = seq
    kind = event.get("event")
    if kind == "edge_click":
        src = str(event.get("source", ""))
        tgt = str(event.get("target", ""))
        if src and tgt:
            new_pair = (src, tgt)
            if st.session_state.selected_edge != new_pair:
                st.session_state.resolved_papers = {}
            st.session_state.selected_edge = new_pair
            st.session_state.selected_node = None
            st.session_state.inspector_edge_select = f"{src} -> {tgt}"
    elif kind == "node_click":
        node = str(event.get("node", ""))
        if node:
            st.session_state.selected_node = node
            st.session_state.selected_edge = None
    elif kind == "clear":
        st.session_state.selected_edge = None
        st.session_state.selected_node = None
        st.session_state.resolved_papers = {}


def _on_inspector_dropdown_change() -> None:
    chosen = st.session_state.get("inspector_edge_select", "")
    if isinstance(chosen, str) and " -> " in chosen:
        src, tgt = chosen.split(" -> ", 1)
        new_pair = (src, tgt)
        if st.session_state.selected_edge != new_pair:
            st.session_state.resolved_papers = {}
        st.session_state.selected_edge = new_pair


def _render_inspector_drawer(filtered: GRNNetwork) -> None:
    st.subheader("Evidence & DOI Inspector")
    edges = filtered.aggregated_edges()
    edge_map: dict[tuple[str, str], AggregatedEdge] = {(e.source, e.target): e for e in edges}

    sel_node: str | None = st.session_state.selected_node
    if sel_node and filtered.resolve_symbol(sel_node):
        canonical = filtered.resolve_symbol(sel_node) or sel_node
        info = next((n for n in filtered.nodes() if n.symbol == canonical), None)
        incoming = sorted(filtered.graph.predecessors(canonical))
        outgoing = sorted(filtered.graph.successors(canonical))
        st.markdown(f"**Selected node:** `{canonical}` ({info.molecule_type.value if info else 'unknown'})")
        nc1, nc2 = st.columns(2)
        with nc1:
            st.caption(f"Upstream regulators ({len(incoming)}): {', '.join(incoming[:20]) or 'None'}")
        with nc2:
            st.caption(f"Downstream targets ({len(outgoing)}): {', '.join(outgoing[:20]) or 'None'}")
        st.divider()

    sel_pair: tuple[str, str] | None = st.session_state.selected_edge
    edge_keys = list(edge_map.keys())
    edge_labels = [f"{s} -> {t}" for s, t in edge_keys]
    dropdown_options = edge_labels[:500]
    if sel_pair in edge_map:
        sel_label = f"{sel_pair[0]} -> {sel_pair[1]}"
        if sel_label not in dropdown_options:
            dropdown_options = [sel_label, *dropdown_options]
        if st.session_state.get("inspector_edge_select") != sel_label:
            st.session_state.inspector_edge_select = sel_label
    elif dropdown_options and st.session_state.get("inspector_edge_select") not in dropdown_options:
        st.session_state.inspector_edge_select = dropdown_options[0]

    c1, c2 = st.columns([2, 1])
    with c1:
        chosen_label = (
            st.selectbox(
                "Active edge (click any edge in Sigma.js or choose here):",
                options=dropdown_options,
                key="inspector_edge_select",
                on_change=_on_inspector_dropdown_change,
            )
            if dropdown_options
            else None
        )
    with c2:
        custom_pmids = st.text_input(
            "Or resolve PMIDs directly:",
            placeholder="e.g. 11753601, 9916993",
            key="cite_custom_pmids",
        )

    active_pair: tuple[str, str] | None = sel_pair if sel_pair in edge_map else None
    if active_pair is None and chosen_label and " -> " in chosen_label:
        s_part, t_part = chosen_label.split(" -> ", 1)
        active_pair = (s_part, t_part)

    target_pmids: list[str] = []
    if custom_pmids.strip():
        target_pmids = [p.strip() for p in custom_pmids.split(",") if p.strip().isdigit()]
    elif active_pair and active_pair in edge_map:
        edge = edge_map[active_pair]
        if edge.has_conflict:
            st.warning(
                f"Conflicting regulatory signs for **{edge.source} -> {edge.target}**: "
                f"{edge.activation_count} activation vs {edge.inhibition_count} inhibition "
                f"({edge.unknown_count} unknown) record(s)."
            )
        st.markdown(
            f"**{edge.source} -> {edge.target}** | Consensus: `{edge.consensus_sign.value}` | "
            f"Tiers: {', '.join(t.value for t in edge.evidence_tiers)} | "
            f"Databases: {', '.join(edge.databases)}"
        )

        # Show raw evidence records supporting this edge (preserves conflicts & contexts).
        pair_records = filtered.get_pair_evidence(edge.source, edge.target)
        ev_rows = [
            {
                "Effect": f"{r.effect.label} ({int(r.effect)})",
                "Database": r.database,
                "Tier": r.evidence_tier.value,
                "PMIDs": "; ".join(r.pmids),
                "DOIs": "; ".join(r.dois),
                "Context": r.context,
                "Confidence": "" if r.confidence_score is None else r.confidence_score,
            }
            for r in pair_records
        ]
        st.dataframe(pd.DataFrame(ev_rows), use_container_width=True)

        if edge.dois:
            st.markdown(
                "Direct DOIs: " + ", ".join(f"[{d}](https://doi.org/{d})" for d in edge.dois)
            )
        if not edge.pmids and not edge.dois:
            st.caption(
                "No primary PMID or DOI is recorded for this edge in the loaded database(s). "
                "Try merging OmniPath CollecTRI or TRRUST in 'Modern DBs (API / v2)' to cross-reference."
            )
        target_pmids = list(edge.pmids)

    if st.button("Resolve PMIDs to DOIs & Metadata (max 50)", key="btn_resolve_cites", disabled=not target_pmids):
        capped = target_pmids[:50]
        cache = _get_local_cache()
        http = PoliteHttpClient(offline=bool(st.session_state.offline_mode))
        resolver = CitationResolver(http=http, cache=cache)
        with st.spinner("Resolving PMIDs (cache-first, rate-limited)..."):
            report = resolver.resolve_pmids(capped, offline=bool(st.session_state.offline_mode))
        st.session_state.resolved_papers = {
            pmid: paper.to_dict() for pmid, paper in report.papers.items() if paper is not None
        }
        st.info(
            f"Cache hits: {report.cache_hits} | Europe PMC: {report.resolved_europe_pmc} | "
            f"OpenAlex: {report.resolved_openalex} | NCBI: {report.resolved_ncbi} | "
            f"Unresolved: {len(report.unresolved)}"
        )
        for err in report.errors:
            st.warning(err)

    resolved_map: dict[str, dict[str, object]] = st.session_state.resolved_papers
    if resolved_map:
        papers = [PaperMetadata.from_dict(d) for d in resolved_map.values()]
        rows = [
            {
                "PMID": p.pmid,
                "DOI": p.doi_url,
                "Title": p.title,
                "Authors": p.authors,
                "Journal": p.journal,
                "Year": p.year,
                "PubMed": p.pubmed_url,
                "SourceAPI": p.source_api,
            }
            for p in papers
        ]
        st.dataframe(
            pd.DataFrame(rows),
            use_container_width=True,
            column_config={
                "DOI": st.column_config.LinkColumn("DOI"),
                "PubMed": st.column_config.LinkColumn("PubMed"),
            },
        )
        b1, b2 = st.columns(2)
        with b1:
            st.download_button(
                "Download BibTeX",
                data=papers_to_bibtex(papers).encode("utf-8"),
                file_name="grn_references.bib",
                mime="application/x-bibtex",
                use_container_width=True,
            )
        with b2:
            st.download_button(
                "Download RIS",
                data=papers_to_ris(papers).encode("utf-8"),
                file_name="grn_references.ris",
                mime="application/x-research-info-systems",
                use_container_width=True,
            )


def _render_causal_panel(filtered: GRNNetwork) -> None:
    st.subheader("Causal Inference, Motifs & Perturbation")
    tab_ev, tab_paths, tab_infer, tab_perturb = st.tabs(
        [
            "Evidence Tiers & Conflicts",
            "Signed Paths & Motifs",
            "Infer from Expression",
            "In-Silico Perturbation & KO Validation",
        ]
    )

    with tab_ev:
        st.caption(
            "Heuristic strength distinguishes interventional validation > curated literature > "
            "user manual > binding prior > observational inference, with a 0.65x penalty on sign conflicts."
        )
        summaries = assess_network_evidence(filtered)
        conflicts = summarize_conflicts(filtered)
        ev_c1, ev_c2 = st.columns(2)
        with ev_c1:
            st.markdown(f"**Top Evidence-Backed Edges ({len(summaries)})**")
            st.dataframe(
                pd.DataFrame(
                    [
                        {
                            "Source": s.source,
                            "Target": s.target,
                            "Sign": s.consensus_sign.value,
                            "EpistemicLabel": s.epistemic_label,
                            "HighestTier": s.highest_tier.value,
                            "DBs": s.db_count,
                            "Refs": s.ref_count,
                            "Score": s.strength_score,
                        }
                        for s in summaries[:300]
                    ]
                ),
                use_container_width=True,
            )
        with ev_c2:
            st.markdown(f"**Conflicting Pairs (+ & -): {len(conflicts)}**")
            if conflicts:
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Source": c.source,
                                "Target": c.target,
                                "Act": c.activation_count,
                                "Inh": c.inhibition_count,
                                "Unk": c.unknown_count,
                                "Refs": c.ref_count,
                                "Agreement": c.sign_agreement,
                            }
                            for c in conflicts[:300]
                        ]
                    ),
                    use_container_width=True,
                )
            else:
                st.success("No sign conflicts in the active filtered view.")

    with tab_paths:
        symbols = filtered.node_symbols()
        if len(symbols) >= 1:
            pc1, pc2, pc3 = st.columns([2, 2, 1])
            with pc1:
                p_src = st.selectbox("Cascade source:", symbols, key="causal_path_src")
            with pc2:
                p_tgt = st.selectbox(
                    "Cascade target:",
                    symbols,
                    index=min(1, len(symbols) - 1),
                    key="causal_path_tgt",
                )
            with pc3:
                p_depth = st.slider("Max hops:", 1, 5, 3, key="causal_path_depth")

            if st.button("Find Signed Causal Paths", key="btn_find_paths"):
                paths = find_signed_paths(filtered, p_src, p_tgt, max_depth=p_depth, max_paths=50)
                summary = summarize_cascade_coherence(p_src, p_tgt, paths)
                st.info(
                    f"Coherence: **{summary.coherence}** | Total paths: {summary.total_paths} "
                    f"(activation: {summary.activation_paths}, inhibition: {summary.inhibition_paths}, "
                    f"ambiguous/unknown: {summary.ambiguous_paths})"
                )
                if paths:
                    st.dataframe(
                        pd.DataFrame(
                            [
                                {
                                    "Path": p.display,
                                    "Hops": p.length,
                                    "NetSign": p.net_sign,
                                    "HasConflict": p.has_conflict_edge,
                                    "HasUnknown": p.has_unknown_edge,
                                    "MinRefs": p.min_references,
                                }
                                for p in paths
                            ]
                        ),
                        use_container_width=True,
                    )
        st.divider()
        if st.button("Detect Regulatory Motifs (Autoregulation, Feedback & FFLs)", key="btn_motifs"):
            report = detect_regulatory_motifs(filtered, max_ffls=500)
            mc1, mc2, mc3 = st.columns(3)
            mc1.metric("Autoregulation", len(report.autoregulation))
            mc2.metric("2-Node Feedback", len(report.feedback_loops_2))
            mc3.metric("3-Node FFLs", f"{len(report.feed_forward_loops)}{'+' if report.ffls_truncated else ''}")
            if report.autoregulation:
                st.markdown("**Autoregulation loops**")
                st.dataframe(pd.DataFrame(report.autoregulation), use_container_width=True)
            if report.feedback_loops_2:
                st.markdown("**2-Node Feedback / Toggle Switches**")
                st.dataframe(pd.DataFrame(report.feedback_loops_2), use_container_width=True)
            if report.feed_forward_loops:
                st.markdown("**3-Node Feed-Forward Loops (Alon C1–C4 / I1–I4)**")
                st.dataframe(pd.DataFrame(report.feed_forward_loops), use_container_width=True)

    with tab_infer:
        st.caption(
            "Lightweight pure-Python inference (no heavy ML dependencies). All inferred links are "
            "tagged `statistical_inferred` — observational correlation does **not** prove causality "
            "without prior regulators, time-series lag, or perturbation validation."
        )
        expr_file = st.file_uploader(
            "Upload expression matrix (TSV/CSV):",
            type=["tsv", "csv", "txt"],
            key="expr_upload",
        )
        ic1, ic2, ic3, ic4 = st.columns(4)
        with ic1:
            inf_method = st.selectbox(
                "Method:",
                options=["partial_spearman", "partial_pearson", "spearman", "pearson", "lag1_pearson"],
                key="inf_method",
            )
        with ic2:
            inf_min_r = st.slider("Min |r|:", 0.1, 0.95, 0.5, 0.05, key="inf_min_r")
        with ic3:
            inf_max_fdr = st.number_input("Max FDR (BH):", 0.001, 1.0, 0.05, 0.01, key="inf_max_fdr")
        with ic4:
            genes_rows = st.checkbox("Genes are rows", value=True, key="inf_genes_rows")
        inf_regs = st.text_input(
            "Optional regulator gene list (comma-separated, enforces Regulator -> Target):",
            placeholder="e.g. TP53, MYC, STAT3",
            key="inf_regs",
        )
        if expr_file is not None and st.button("Run Lightweight Inference", key="btn_run_infer"):
            try:
                matrix = parse_expression_matrix(
                    expr_file.getvalue().decode("utf-8-sig"),
                    genes_as_rows=genes_rows,
                )
                regs = [r.strip() for r in inf_regs.split(",") if r.strip()] or None
                links = infer_network_from_expression(
                    matrix,
                    method=inf_method,
                    regulators=regs,
                    min_abs_corr=float(inf_min_r),
                    max_fdr=float(inf_max_fdr),
                )
                if links:
                    recs = inferred_links_to_records(
                        links,
                        database_label=f"Inferred:{inf_method}",
                        has_prior_regulators=bool(regs),
                    )
                    st.dataframe(pd.DataFrame([r.to_tsv_row() for r in recs]), use_container_width=True)
                    added, dupes = st.session_state.network.add_records(recs)
                    st.success(
                        f"Inferred {len(links)} links from {matrix.gene_count} genes × "
                        f"{matrix.sample_count} samples; merged {added} new ({dupes} duplicates skipped)."
                    )
                    st.rerun()
                else:
                    st.warning("No gene pairs passed the |r| and FDR thresholds.")
            except Exception as exc:
                st.error(f"Expression inference failed: {exc}")

    with tab_perturb:
        symbols = filtered.node_symbols()
        if symbols:
            st.markdown("**In-Silico Knockout / Overexpression Simulator**")
            sc1, sc2, sc3, sc4 = st.columns([2, 1, 1, 1])
            with sc1:
                pert_genes = st.multiselect("Genes to perturb:", options=symbols, key="pert_genes")
            with sc2:
                pert_kind = st.selectbox("Action:", options=["Knockout (-1)", "Overexpress (+1)"], key="pert_kind")
            with sc3:
                pert_steps = st.slider("Propagation steps:", 1, 8, 4, key="pert_steps")
            with sc4:
                conflict_mode = st.selectbox("Conflicting edges:", options=["exclude", "net"], key="pert_conflict")

            if pert_genes and st.button("Simulate Perturbation", key="btn_sim_pert"):
                val = -1.0 if pert_kind.startswith("Knockout") else 1.0
                rep = simulate_perturbation(
                    filtered,
                    {g: val for g in pert_genes},
                    steps=pert_steps,
                    conflict_mode=conflict_mode,
                )
                if rep.results:
                    st.dataframe(
                        pd.DataFrame(
                            [
                                {
                                    "Gene": r.gene,
                                    "PredictedScore": r.score,
                                    "Direction": r.direction,
                                    "Distance": r.shortest_distance,
                                    "ViaConflictNode": r.reached_via_conflict,
                                }
                                for r in rep.results[:200]
                            ]
                        ),
                        use_container_width=True,
                    )
                else:
                    st.info("No signed downstream targets were affected.")

            st.divider()
            st.markdown("**Validate Against Perturbation / KO Differential Expression (e.g. KnockTF)**")
            de_file = st.file_uploader("Upload DE table (gene, log2fc, optional padj):", type=["tsv", "csv", "txt"], key="de_upload")
            vc1, vc2, vc3 = st.columns(3)
            with vc1:
                val_gene = st.selectbox("Perturbed gene:", options=symbols, key="val_gene")
            with vc2:
                val_kind = st.selectbox("Perturbation type:", options=["knockout", "overexpression"], key="val_kind")
            with vc3:
                val_fc = st.number_input("Min |log2FC|:", 0.0, 10.0, 0.5, 0.1, key="val_fc")
            promote = st.checkbox("Promote concordant edges as new 'interventional' evidence records", value=False, key="val_promote")
            if de_file is not None and st.button("Run KO/DE Concordance Check", key="btn_val_de"):
                try:
                    de_map = parse_de_table(de_file.getvalue().decode("utf-8-sig"))
                    vrep = validate_with_perturbation_data(
                        filtered,
                        val_gene,
                        de_map,
                        perturbation_kind=val_kind,
                        logfc_threshold=float(val_fc),
                    )
                    acc_txt = f"{vrep.sign_concordance:.1%}" if vrep.sign_concordance is not None else "N/A"
                    st.info(
                        f"Sign concordance: **{acc_txt}** | Concordant: {vrep.concordant} | "
                        f"Discordant: {vrep.discordant} | Not sig: {vrep.not_significant} | "
                        f"Untested sign: {vrep.untested_sign}"
                    )
                    if vrep.entries:
                        st.dataframe(
                            pd.DataFrame(
                                [
                                    {
                                        "Target": e.target,
                                        "Predicted": e.predicted_sign,
                                        "ObservedLog2FC": e.observed_log2fc,
                                        "Padj": e.observed_padj,
                                        "ObservedDir": e.observed_direction,
                                        "Status": e.status,
                                    }
                                    for e in vrep.entries
                                ]
                            ),
                            use_container_width=True,
                        )
                    if promote and vrep.concordant > 0:
                        new_recs = promote_validated_records(vrep)
                        added, _ = st.session_state.network.add_records(new_recs)
                        st.success(f"Added {added} interventional evidence record(s).")
                        st.rerun()
                except Exception as exc:
                    st.error(f"DE validation failed: {exc}")


def _render_analytics_panel(filtered: GRNNetwork, full_network: GRNNetwork) -> None:
    st.subheader("Community Analytics & Database Comparison")
    tab_topo, tab_act, tab_diff = st.tabs(
        ["Master Regulators & Communities", "TF Regulon Activity Overlay", "Database Diff"]
    )

    with tab_topo:
        if st.button("Compute Centrality & Communities", key="btn_compute_topo"):
            rows = compute_centrality_table(filtered)
            _, communities = detect_communities(filtered)
            c1, c2 = st.columns([2, 1])
            with c1:
                st.markdown("**Node Centrality & Regulatory Roles**")
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Gene": r.symbol,
                                "Type": r.molecule_type,
                                "Role": r.role,
                                "OutDeg": r.out_degree,
                                "InDeg": r.in_degree,
                                "Betweenness": r.betweenness,
                                "PageRank": r.pagerank,
                                "SCC": r.scc_size,
                            }
                            for r in rows[:300]
                        ]
                    ),
                    use_container_width=True,
                )
            with c2:
                st.markdown(f"**Detected Communities ({len(communities)})**")
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Module": c.community_id,
                                "Size": c.size,
                                "TopHubs": ", ".join(c.top_hubs),
                            }
                            for c in communities[:100]
                        ]
                    ),
                    use_container_width=True,
                )

    with tab_act:
        st.caption(
            "Upload a differential expression table (gene, log2fc, optional padj) to compute "
            "decoupleR-style signed weighted-mean TF activity scores and color Sigma.js nodes."
        )
        act_file = st.file_uploader(
            "DE table for regulon activity:",
            type=["tsv", "csv", "txt"],
            key="act_de_upload",
        )
        ac1, ac2 = st.columns(2)
        with ac1:
            min_tgt = st.number_input("Min matched targets:", 2, 50, 3, 1, key="act_min_tgt")
        with ac2:
            act_fdr = st.number_input("FDR threshold:", 0.001, 1.0, 0.05, 0.01, key="act_fdr")

        b1, b2 = st.columns(2)
        with b1:
            if act_file is not None and st.button("Score & Overlay Activity", key="btn_score_act", use_container_width=True):
                try:
                    de_map = parse_de_table(act_file.getvalue().decode("utf-8-sig"))
                    scored = score_regulon_activity(
                        filtered,
                        de_map,
                        min_targets=int(min_tgt),
                        fdr_threshold=float(act_fdr),
                    )
                    if scored:
                        st.session_state.activity_overlay = {
                            r.regulator: r.weighted_mean_score for r in scored
                        }
                        st.session_state.activity_table = [
                            {
                                "Regulator": r.regulator,
                                "Targets": r.n_targets_matched,
                                "Act": r.activation_targets,
                                "Inh": r.inhibition_targets,
                                "Score": r.weighted_mean_score,
                                "t_stat": r.t_stat,
                                "FDR": r.fdr,
                                "State": r.inferred_state,
                            }
                            for r in scored
                        ]
                        st.rerun()
                    else:
                        st.warning("No regulators met the minimum matched target count.")
                except Exception as exc:
                    st.error(f"Activity scoring failed: {exc}")
        with b2:
            if st.button(
                "Clear Activity Overlay",
                disabled=(st.session_state.activity_overlay is None),
                use_container_width=True,
                key="btn_clear_act",
            ):
                st.session_state.activity_overlay = None
                st.session_state.activity_table = None
                st.rerun()

        if st.session_state.activity_table:
            st.caption("Active TF regulon activity overlay (blue = repressed, red = active on Sigma.js):")
            st.dataframe(pd.DataFrame(st.session_state.activity_table), use_container_width=True)

    with tab_diff:
        dbs = full_network.databases()
        if len(dbs) < 2:
            st.info("Load at least two databases (e.g. TRRUST Human + RegNetwork or OmniPath) to compare them.")
        else:
            dc1, dc2 = st.columns(2)
            with dc1:
                db_a = st.selectbox("Database A:", dbs, index=0, key="diff_db_a")
            with dc2:
                db_b = st.selectbox("Database B:", dbs, index=1, key="diff_db_b")
            if st.button("Compare Databases", key="btn_diff_dbs"):
                diff = compare_databases(full_network, db_a, db_b)
                m1, m2, m3, m4, m5 = st.columns(5)
                m1.metric("Shared Agree", diff.shared_agree)
                m2.metric("Shared Conflict", diff.shared_conflict)
                m3.metric(f"Only {db_a[:12]}", diff.only_a)
                m4.metric(f"Only {db_b[:12]}", diff.only_b)
                m5.metric("Jaccard", f"{diff.jaccard_similarity:.3f}")
                if diff.sign_agreement_rate is not None:
                    st.caption(f"Sign agreement on jointly signed edges: **{diff.sign_agreement_rate:.1%}**")
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Source": r.source,
                                "Target": r.target,
                                db_a: r.sign_a,
                                db_b: r.sign_b,
                                "Status": r.status,
                            }
                            for r in diff.rows[:500]
                        ]
                    ),
                    use_container_width=True,
                )


def _render_editor() -> None:
    network: GRNNetwork = st.session_state.network
    st.subheader("Edit Network (Unified Original + Custom Elements)")
    col_node, col_edge = st.columns(2)

    with col_node:
        st.markdown("**Add or remove node**")
        new_node = st.text_input("Node symbol:", key="edit_node_sym")
        node_type = st.selectbox(
            "Molecule type:",
            options=list(MoleculeType),
            format_func=lambda t: t.value,
            key="edit_node_type",
        )
        c1, c2 = st.columns(2)
        with c1:
            if st.button("Add Node", key="btn_add_node", use_container_width=True):
                if new_node.strip():
                    created = network.add_node(new_node, molecule_type=node_type)
                    if created:
                        st.success(f"Added node {new_node.strip()}.")
                        st.rerun()
                    else:
                        st.info("Node already exists (metadata updated if more specific).")
        with c2:
            if st.button("Remove Node", key="btn_rm_node", use_container_width=True):
                if new_node.strip() and network.remove_node(new_node):
                    st.success(f"Removed node {new_node.strip()}.")
                    st.rerun()
                else:
                    st.warning("Node not found.")

    with col_edge:
        st.markdown("**Add or remove interaction**")
        symbols = network.node_symbols()
        if not symbols:
            st.info("Add nodes or load a dataset first.")
            return
        src = st.selectbox("Source:", symbols, key="edit_src")
        tgt = st.selectbox("Target:", symbols, key="edit_tgt")
        sign = st.selectbox(
            "Interaction type:",
            options=[InteractionSign.ACTIVATION, InteractionSign.INHIBITION, InteractionSign.UNKNOWN],
            format_func=lambda s: f"{s.label.title()} ({int(s)})",
            key="edit_sign",
        )
        raw_cit = st.text_input("Citation (PMID, DOI, or note):", key="edit_cit")
        c1, c2 = st.columns(2)
        with c1:
            if st.button("Add Evidence Edge", key="btn_add_edge", use_container_width=True):
                pmids, dois, other = parse_citations(raw_cit)
                rec = EvidenceRecord(
                    source=src,
                    target=tgt,
                    effect=sign,
                    database="User Manual",
                    pmids=pmids,
                    dois=dois,
                    other_refs=other,
                    evidence_tier=EvidenceTier.USER_MANUAL,
                    raw_citation=raw_cit,
                )
                if network.add_record(rec):
                    st.success(f"Added {src} -> {tgt} ({sign.label}).")
                    st.rerun()
                else:
                    st.info("Identical evidence record already exists.")
        with c2:
            if st.button("Remove Pair (All Records)", key="btn_rm_edge", use_container_width=True):
                removed = network.remove_edge_pair(src, tgt)
                if removed:
                    st.success(f"Removed {removed} record(s) for {src} -> {tgt}.")
                    st.rerun()
                else:
                    st.warning(f"No edge found for {src} -> {tgt}.")


def main() -> None:
    st.set_page_config(page_title="GRN Visualization", layout="wide")
    _init_state()

    st.title("Gene Regulatory Network Visualization")
    st.caption(
        "WebGL GRN Explorer: Sigma.js + Graphology with conflict-split edges, "
        "click-to-inspect Evidence & DOI provenance, OmniPath/TRRUST v2/RegNetwork 2025, "
        "and cached offline-first APIs."
    )

    filters = _render_sidebar()
    _render_data_tabs()
    _render_quality_warnings()

    network: GRNNetwork = st.session_state.network
    if network.node_count == 0:
        st.info(
            "Upload a file, paste TSV/CSV rows, load a bundled dataset, or query "
            "Modern DBs (API / v2) to begin."
        )
        return

    filtered = network.filter_network(
        databases=filters["databases"],
        include_unknown=bool(filters["include_unknown"]),
        conflicts_only=bool(filters["conflicts_only"]),
        min_references=int(filters["min_references"]),
    )
    seed_genes = filters["seed_genes"]
    if seed_genes:
        filtered = filtered.k_hop_subgraph(
            seed_genes,
            hops=int(filters["hops"]),
            direction=str(filters["direction"]),
        )

    stats = filtered.summary()
    m1, m2, m3, m4, m5, m6 = st.columns(6)
    m1.metric("Nodes", stats["nodes"])
    m2.metric("Unique Edges", stats["unique_edges"])
    m3.metric("Evidence Records", stats["evidence_records"])
    m4.metric("Conflicts (+ & -)", stats["conflict_edges"])
    m5.metric("Unknown (0)", stats["unknown_edges"])
    m6.metric("Self-loops", stats["self_loops"])

    st.subheader("Interactive Network Graph")
    if filtered.unique_edge_count == 0 and filtered.node_count == 0:
        st.warning("No nodes or edges match the current filters / seed genes.")
    elif filters["renderer"] == "Sigma.js WebGL":
        payload = build_sigma_payload(
            filtered,
            layout=str(filters["layout"]),
            palette=str(filters["palette"]),
            max_edges=int(filters["max_edges"]),
            selected_pair=st.session_state.selected_edge,
            selected_node=st.session_state.selected_node,
            activity_scores=st.session_state.activity_overlay,
        )
        if payload["truncated"]:
            st.warning(
                f"Showing first {payload['visible_edges']} of {payload['total_edges']} aggregated "
                "pairs. Use seed genes or sidebar filters to focus."
            )
        event = sigma_grn_graph(payload, height=640, key="grn_sigma_main")
        _handle_sigma_event(event)
    else:
        html_str, truncated = render_pyvis_html(
            filtered,
            height="640px",
            palette=str(filters["palette"]),
            max_edges=int(filters["max_edges"]),
        )
        if truncated:
            st.warning(
                f"Showing first {filters['max_edges']} of {filtered.unique_edge_count} aggregated "
                "edges for PyVis responsiveness. Switch to Sigma.js WebGL for larger graphs."
            )
        st.components.v1.html(html_str, height=660, scrolling=True)

    _render_inspector_drawer(filtered)
    _render_causal_panel(filtered)
    _render_analytics_panel(filtered, network)
    _render_editor()

    st.subheader("Evidence Table & Exports")
    view_mode = st.radio(
        "Table view",
        options=["Aggregated edges (conflict-aware)", "All evidence records"],
        horizontal=True,
    )
    if view_mode.startswith("Aggregated"):
        st.dataframe(filtered.to_dataframe(aggregated=True), use_container_width=True)
    else:
        st.dataframe(filtered.to_dataframe(aggregated=False), use_container_width=True)

    d1, d2, d3 = st.columns(3)
    with d1:
        st.download_button(
            "Download Evidence TSV",
            data=export_evidence_tsv(filtered).encode("utf-8"),
            file_name="grn_evidence.tsv",
            mime="text/tab-separated-values",
            use_container_width=True,
        )
    with d2:
        st.download_button(
            "Download Aggregated TSV",
            data=export_aggregated_tsv(filtered).encode("utf-8"),
            file_name="grn_aggregated.tsv",
            mime="text/tab-separated-values",
            use_container_width=True,
        )
    with d3:
        st.download_button(
            "Download Snapshot JSON",
            data=export_snapshot_json(network).encode("utf-8"),
            file_name="grn_snapshot.json",
            mime="application/json",
            use_container_width=True,
        )

    st.caption("Interoperable & publication formats (active filtered subnetwork):")
    e1, e2, e3, e4, e5 = st.columns(5)
    with e1:
        st.download_button(
            "CX2 (NDEx/Cytoscape)",
            data=export_cx2(filtered).encode("utf-8"),
            file_name="grn_network.cx2",
            mime="application/json",
            use_container_width=True,
        )
    with e2:
        st.download_button(
            "GraphML",
            data=export_graphml(filtered).encode("utf-8"),
            file_name="grn_network.graphml",
            mime="application/xml",
            use_container_width=True,
        )
    with e3:
        st.download_button(
            "GML",
            data=export_gml(filtered).encode("utf-8"),
            file_name="grn_network.gml",
            mime="text/plain",
            use_container_width=True,
        )
    with e4:
        st.download_button(
            "SIF (Cytoscape)",
            data=export_sif(filtered).encode("utf-8"),
            file_name="grn_network.sif",
            mime="text/plain",
            use_container_width=True,
        )
    with e5:
        st.download_button(
            "Vector SVG",
            data=export_svg(
                filtered,
                layout=str(filters["layout"]),
                palette=str(filters["palette"]),
            ).encode("utf-8"),
            file_name="grn_network.svg",
            mime="image/svg+xml",
            use_container_width=True,
        )


if __name__ == "__main__":
    main()
