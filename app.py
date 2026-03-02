"""ppIRIS Results Viewer
=======================
Upload a predictions CSV produced by ppIRIS and explore the results
interactively: score distributions, filterable tables, and a network graph.

Expected CSV columns (standard ppIRIS output):
    protein_A   protein_B   score
Any extra columns are displayed in the table as-is.

Run:
    streamlit run app.py
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
import streamlit.components.v1 as components

# ── Constants ─────────────────────────────────────────────────────────────────
DEMO_CSV = Path(__file__).parent / "example" / "demo_predictions.csv"

# ── Page config ───────────────────────────────────────────────────────────────
st.set_page_config(
    page_title="ppIRIS · Results Viewer",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded",
)

st.markdown(
    """
    <style>
    .stTabs [data-baseweb="tab"] { font-size: 1rem; font-weight: 500; padding: 8px 20px; }
    div[data-testid="metric-container"] {
        background: #f0f4ff; border: 1px solid #d0deff; border-radius: 8px; padding: 12px 16px;
    }
    </style>
    """,
    unsafe_allow_html=True,
)

# ── Session state ─────────────────────────────────────────────────────────────
if "df" not in st.session_state:
    st.session_state.df = None
if "source" not in st.session_state:
    st.session_state.source = None


# ── Helpers ───────────────────────────────────────────────────────────────────
def _load_csv(path_or_buffer) -> pd.DataFrame:
    """Load a predictions CSV and normalise column names."""
    df = pd.read_csv(path_or_buffer)

    # Flexible column mapping for common ppIRIS output variants
    rename = {}
    cols_lower = {c.lower(): c for c in df.columns}
    for target, candidates in {
        "protein_A": ["protein_a", "protein_from_a", "proteina", "query", "seq_a"],
        "protein_B": ["protein_b", "protein_from_b", "proteinb", "target", "seq_b"],
        "score":     ["score", "ppi_score", "interaction_score", "prob"],
    }.items():
        if target not in df.columns:
            for c in candidates:
                if c in cols_lower:
                    rename[cols_lower[c]] = target
                    break

    if rename:
        df = df.rename(columns=rename)

    missing = [c for c in ("protein_A", "protein_B", "score") if c not in df.columns]
    if missing:
        raise ValueError(
            f"Could not find columns: {missing}. "
            "Expected 'protein_A', 'protein_B', 'score' (or common variants)."
        )

    df["score"] = pd.to_numeric(df["score"], errors="coerce")
    df = df.dropna(subset=["score"]).sort_values("score", ascending=False).reset_index(drop=True)
    return df


def _build_network_html(
    df: pd.DataFrame,
    all_degrees: pd.Series,
    selected_proteins: set,
    layout: str,
    show_labels: bool,
    edge_scale: int,
) -> str:
    from pyvis.network import Network

    net = Network(height="660px", width="100%", bgcolor="#0d1117", font_color="#c9d1d9", directed=False)

    _VIRIDIS = [(68,1,84),(59,82,139),(33,145,140),(94,201,98),(253,231,37)]

    def _viridis(t: float) -> str:
        t = max(0.0, min(1.0, t))
        n = len(_VIRIDIS)
        i = min(int(t * (n - 1)), n - 2)
        f = t * (n - 1) - i
        r = int(_VIRIDIS[i][0]*(1-f) + _VIRIDIS[i+1][0]*f)
        g = int(_VIRIDIS[i][1]*(1-f) + _VIRIDIS[i+1][1]*f)
        b = int(_VIRIDIS[i][2]*(1-f) + _VIRIDIS[i+1][2]*f)
        return f"rgb({r},{g},{b})"

    degs = all_degrees[all_degrees.index.isin(selected_proteins)]
    dmax = int(degs.max()) if len(degs) else 1
    dmin = int(degs.min()) if len(degs) else 0

    for node in selected_proteins:
        deg = int(all_degrees.get(node, 1))
        t = (deg - dmin) / max(dmax - dmin, 1)
        net.add_node(
            node,
            label=node if show_labels else " ",
            size=10 + t * 25,
            color={
                "background": _viridis(t),
                "border": "#ffffff33",
                "highlight": {"background": "#ffffff", "border": "#fff"},
                "hover":     {"background": "#ffffffaa", "border": "#fff"},
            },
            title=f"<span style='font-family:monospace;font-weight:bold'>{node}</span><br>Degree: <b>{deg}</b>",
            font={"size": 9, "color": "#c9d1d9"},
            borderWidth=1,
            borderWidthSelected=3,
        )

    for _, row in df.iterrows():
        s = float(row["score"])
        net.add_edge(
            row["protein_A"], row["protein_B"],
            value=s * edge_scale,
            title=f"Score: <b>{s:.4f}</b>",
            color=f"rgba(100,149,237,{0.15 + 0.65*s:.2f})",
            width=edge_scale * s,
        )

    solver = "forceAtlas2Based" if layout == "Force-directed" else "barnesHut"
    opts: dict = {
        "nodes": {"shape": "dot", "scaling": {"min": 10, "max": 35}},
        "edges": {
            "smooth": {"enabled": True, "type": "continuous"},
            "scaling": {"min": 0.5, "max": edge_scale * 5},
        },
        "interaction": {
            "hover": True, "tooltipDelay": 80, "navigationButtons": True,
            "keyboard": {"enabled": True},
            "hideEdgesOnDrag": len(df) > 2000,
        },
        "physics": {
            "enabled": layout != "Hierarchical",
            "solver": solver,
            "stabilization": {"enabled": True, "iterations": 200, "fit": True},
            "forceAtlas2Based": {
                "springLength": 100, "springConstant": 0.02,
                "damping": 0.09, "gravitationalConstant": -50,
            },
            "barnesHut": {
                "springLength": 100, "springConstant": 0.001,
                "damping": 0.09, "centralGravity": 0.3,
            },
        },
    }
    if layout == "Hierarchical":
        opts["layout"] = {"hierarchical": {"enabled": True, "direction": "UD", "sortMethod": "hubsize"}}
        opts["physics"]["enabled"] = False

    net.set_options(json.dumps(opts))
    return net.generate_html(notebook=False)


# ═══════════════════════════════════════════════════════════════════════════════
# Sidebar — upload + example
# ═══════════════════════════════════════════════════════════════════════════════
with st.sidebar:
    st.markdown("## ppIRIS")
    st.markdown("Upload a predictions CSV from ppIRIS to explore your results.")
    st.divider()

    uploaded = st.file_uploader(
        "Predictions CSV",
        type=["csv"],
        help="Standard ppIRIS output: columns protein_A, protein_B, score",
        label_visibility="collapsed",
    )
    if uploaded is not None:
        try:
            st.session_state.df = _load_csv(uploaded)
            st.session_state.source = uploaded.name
        except ValueError as e:
            st.error(str(e))

    st.divider()

    if DEMO_CSV.exists():
        st.markdown("**No file yet?**")
        if st.button("Load example dataset", use_container_width=True):
            st.session_state.df = _load_csv(DEMO_CSV)
            st.session_state.source = "example (S. pneumoniae × human)"
            st.rerun()

    if st.session_state.df is not None:
        st.divider()
        st.caption(f"Loaded: **{st.session_state.source}**")
        st.caption(
            f"{len(st.session_state.df):,} pairs · "
            f"{st.session_state.df['protein_A'].nunique()} × "
            f"{st.session_state.df['protein_B'].nunique()} proteins"
        )


# ═══════════════════════════════════════════════════════════════════════════════
# Main area
# ═══════════════════════════════════════════════════════════════════════════════
st.markdown("# ppIRIS · Results Viewer")

if st.session_state.df is None:
    st.info(
        "Upload a ppIRIS predictions CSV using the sidebar, "
        "or load the built-in example to get started.",
        icon="ℹ️",
    )
    st.markdown(
        "**Expected format** — three columns (extra columns are kept and displayed):\n"
        "```\nprotein_A,protein_B,score\nPRSA1,C4BPA,0.912\n...\n```"
    )
    st.stop()

df: pd.DataFrame = st.session_state.df
tab_results, tab_network = st.tabs(["Results", "Network"])


# ═══════════════════════════════════════════════════════════════════════════════
# TAB — RESULTS
# ═══════════════════════════════════════════════════════════════════════════════
with tab_results:

    if st.session_state.source and "example" in st.session_state.source:
        st.info(
            "*S. pneumoniae* STRP1 surface proteins × 62 human complement and immune proteins. "
            "The `literature_validated` column marks pairs confirmed by "
            "[Happonen et al.](https://doi.org/10.1371/journal.ppat.1009541)",
            icon="🔬",
        )

    # Summary metrics
    c1, c2, c3, c4, c5 = st.columns(5)
    c1.metric("Total Pairs",  f"{len(df):,}")
    c2.metric("Proteins A",   f"{df['protein_A'].nunique():,}")
    c3.metric("Proteins B",   f"{df['protein_B'].nunique():,}")
    c4.metric("Pairs > 0.5",  f"{(df['score'] > 0.5).sum():,}")
    c5.metric("Max Score",    f"{df['score'].max():.4f}")

    st.divider()

    # Score plots
    col_hist, col_cdf = st.columns(2)

    with col_hist:
        st.markdown("#### Score Distribution")
        fig = px.histogram(
            df, x="score", nbins=100,
            color_discrete_sequence=["#1f6feb"],
            labels={"score": "PPI Score"},
        )
        fig.update_layout(
            margin=dict(t=10, b=30, l=30, r=10),
            plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)",
            yaxis_title="Pairs", showlegend=False, bargap=0.05,
        )
        fig.update_xaxes(range=[0, 1])
        st.plotly_chart(fig, use_container_width=True)

    with col_cdf:
        st.markdown("#### Pairs Above Threshold")
        thresholds = np.linspace(0, 1, 300)
        counts = [(df["score"] >= t).sum() for t in thresholds]
        fig2 = go.Figure(go.Scatter(
            x=thresholds, y=counts, mode="lines",
            line=dict(color="#58a6ff", width=2),
            fill="tozeroy", fillcolor="rgba(88,166,255,0.1)",
        ))
        fig2.update_layout(
            margin=dict(t=10, b=30, l=30, r=10),
            plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="rgba(0,0,0,0)",
            xaxis_title="Score Threshold", yaxis_title="Pairs Above Threshold",
        )
        st.plotly_chart(fig2, use_container_width=True)

    st.divider()

    # Filter + table
    st.markdown("#### Predictions")
    col_f1, col_f2, col_f3 = st.columns([2, 1, 1])
    with col_f1:
        threshold = st.slider("Min Score", 0.0, 1.0, 0.0, 0.01)
    with col_f2:
        max_rows = st.number_input("Max Rows", 10, 100_000, 500)
    with col_f3:
        search = st.text_input("Filter by Protein ID", placeholder="e.g. PRSA1")

    filtered = df[df["score"] >= threshold]
    if search.strip():
        mask = (
            filtered["protein_A"].str.contains(search, case=False, na=False) |
            filtered["protein_B"].str.contains(search, case=False, na=False)
        )
        filtered = filtered[mask]
    view = filtered.head(int(max_rows))

    col_cfg: dict = {
        "protein_A": st.column_config.TextColumn("Protein A"),
        "protein_B": st.column_config.TextColumn("Protein B"),
        "score": st.column_config.ProgressColumn("Score", format="%.4f", min_value=0.0, max_value=1.0),
    }
    if "literature_validated" in df.columns:
        col_cfg["literature_validated"] = st.column_config.CheckboxColumn(
            "Lit. Validated", help="Experimentally validated (Happonen et al.)"
        )

    st.dataframe(view, use_container_width=True, hide_index=True, column_config=col_cfg)
    st.caption(f"Showing {len(view):,} of {len(filtered):,} pairs above threshold {threshold:.2f}.")

    st.divider()
    col_dl1, col_dl2 = st.columns(2)
    with col_dl1:
        st.download_button(
            "Download All (CSV)", df.to_csv(index=False).encode(),
            "ppIRIS_predictions.csv", "text/csv", use_container_width=True,
        )
    with col_dl2:
        st.download_button(
            f"Download Filtered ≥ {threshold:.2f} (CSV)",
            filtered.to_csv(index=False).encode(),
            f"ppIRIS_filtered_{threshold:.2f}.csv", "text/csv", use_container_width=True,
        )


# ═══════════════════════════════════════════════════════════════════════════════
# TAB — NETWORK
# ═══════════════════════════════════════════════════════════════════════════════
with tab_network:

    col_ctrl, col_vis = st.columns([1, 3], gap="medium")

    with col_ctrl:
        st.markdown("#### Filters")
        net_threshold = st.slider("Min Score", 0.0, 1.0, 0.5, 0.01, key="net_thresh")
        max_proteins  = st.slider(
            "Max Proteins", 10, 500, 100, 10,
            help="Top N proteins by interaction degree.",
        )

        st.markdown("#### Layout")
        layout_algo = st.selectbox(
            "Algorithm", ["Force-directed", "Barnes-Hut", "Hierarchical"],
        )

        st.markdown("#### Style")
        show_labels = st.toggle("Show Labels", value=True)
        edge_scale  = st.slider("Edge Thickness", 1, 10, 3)

        st.divider()

        net_df   = df[df["score"] >= net_threshold]
        all_deg  = pd.concat([net_df["protein_A"], net_df["protein_B"]]).value_counts()
        top_prot = set(all_deg.head(max_proteins).index)
        plot_df  = net_df[
            net_df["protein_A"].isin(top_prot) & net_df["protein_B"].isin(top_prot)
        ]

        st.caption(f"**{len(top_prot)}** proteins · **{len(plot_df):,}** edges")

        if len(plot_df) > 5000:
            st.warning(
                f"{len(plot_df):,} edges — raise the threshold or reduce max proteins.",
                icon="⚠️",
            )

        if len(plot_df) > 0:
            st.divider()
            st.download_button(
                "Download Network CSV",
                plot_df.to_csv(index=False).encode(),
                "ppIRIS_network.csv", "text/csv", use_container_width=True,
            )

    with col_vis:
        if len(plot_df) == 0:
            st.info("No interactions pass the current threshold.", icon="ℹ️")
        else:
            with st.spinner("Rendering network…"):
                html = _build_network_html(
                    plot_df, all_deg, top_prot, layout_algo, show_labels, edge_scale,
                )
            components.html(html, height=680, scrolling=False)
            st.markdown(
                "<div style='text-align:center;font-size:0.78rem;color:#888;margin-top:4px'>"
                "Node colour = degree &nbsp;"
                "<span style='color:#440154'>■</span> low &nbsp;·&nbsp;"
                "<span style='color:#21918c'>■</span>&nbsp;·&nbsp;"
                "<span style='color:#fde725'>■</span> high"
                "&nbsp;&nbsp;|&nbsp;&nbsp;Edge opacity = score</div>",
                unsafe_allow_html=True,
            )
