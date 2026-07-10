"""Streamlit Dashboard for PDB Protein-Ligand Dataset.

Visualize the curated dataset: resolution distribution, ligand frequency,
organism breakdown, accept/reject funnel, and quality scores.

Run: streamlit run dashboard.py
"""
import json
import os
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

# Add project root to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from src.database import load_dataframe, get_db_path

# ── Page Config ──────────────────────────────────────────────────────────
st.set_page_config(
    page_title="PDB Ligand Curator — Dataset Dashboard",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ── Custom CSS ──────────────────────────────────────────────────────────
st.markdown("""
<style>
    .main { padding: 1rem 2rem; }
    .stMetric { background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
                border-radius: 10px; padding: 1rem; color: white; }
    h1 { color: #1a1a2e; }
    h2 { color: #16213e; border-bottom: 2px solid #667eea; padding-bottom: 0.3rem; }
</style>
""", unsafe_allow_html=True)


def load_data() -> tuple:
    """Load accepted and rejected dataframes from the database."""
    data_dir = "data"
    db_path = get_db_path(data_dir)
    if not os.path.exists(db_path):
        st.error(
            "❌ Database not found. Run `python run_pipeline.py` first "
            "to generate the dataset."
        )
        st.stop()

    df_all = load_dataframe(data_dir)
    df_accepted = load_dataframe(data_dir, status="accepted")
    df_rejected = load_dataframe(data_dir, status="rejected")
    return df_all, df_accepted, df_rejected


def render_header():
    """Render the dashboard header."""
    st.title("🧬 PDB Protein-Ligand Dataset Dashboard")
    st.markdown(
        "Interactive exploration of the curated dataset for "
        "molecular dynamics simulation screening."
    )
    st.divider()


def render_metrics(df_all, df_accepted, df_rejected):
    """Render top-level KPI metrics."""
    col1, col2, col3, col4 = st.columns(4)
    with col1:
        st.metric("Total Processed", len(df_all))
    with col2:
        st.metric("✅ Accepted", len(df_accepted))
    with col3:
        st.metric("❌ Rejected", len(df_rejected))
    with col4:
        if not df_accepted.empty:
            mean_score = df_accepted["quality_score"].mean()
            st.metric("Mean Quality Score", f"{mean_score:.1f}")
        else:
            st.metric("Mean Quality Score", "N/A")


def render_funnel(df_all, df_accepted, df_rejected):
    """Render the accept/reject funnel chart."""
    st.subheader("Accept / Reject Funnel")

    # Count unique representatives (non-duplicates)
    if "is_sequence_duplicate" in df_accepted.columns:
        unique = df_accepted[df_accepted["is_sequence_duplicate"] == 0]
        n_unique = len(unique)
    else:
        n_unique = len(df_accepted)

    stages = ["Queried", "Enriched", "Accepted", "Unique (Deduplicated)"]
    values = [len(df_all) + len(df_rejected), len(df_all), len(df_accepted), n_unique]

    fig = go.Figure(go.Funnel(
        y=stages,
        x=values,
        textinfo="value+percent initial",
        marker=dict(color=["#667eea", "#764ba2", "#43b581", "#2ecc71"]),
    ))
    fig.update_layout(height=350, margin=dict(t=10, b=10))
    st.plotly_chart(fig, use_container_width=True)


def render_rejection_reasons(df_rejected):
    """Render rejection reason breakdown."""
    st.subheader("Rejection Reasons")

    if df_rejected.empty:
        st.info("No structures were rejected.")
        return

    reasons: Counter = Counter()
    for reasons_str in df_rejected["rejection_reasons"].dropna():
        for r in reasons_str.split("|"):
            r = r.strip()
            if r:
                display = {
                    "no_real_ligands": "No real ligands",
                    "missing_resolution": "Missing resolution",
                    "missing_polymer_sequence": "Missing sequence",
                }.get(r, r)
                reasons[display] += 1

    df_reasons = pd.DataFrame(
        reasons.items(), columns=["Reason", "Count"]
    ).sort_values("Count", ascending=True)

    fig = px.bar(
        df_reasons, x="Count", y="Reason", orientation="h",
        color="Count", color_continuous_scale="Reds",
    )
    fig.update_layout(height=300, margin=dict(t=10, b=10), showlegend=False)
    st.plotly_chart(fig, use_container_width=True)


def render_resolution_distribution(df_accepted):
    """Render resolution distribution histogram."""
    st.subheader("Resolution Distribution (Accepted)")

    if df_accepted.empty or df_accepted["resolution"].dropna().empty:
        st.info("No resolution data available.")
        return

    fig = px.histogram(
        df_accepted, x="resolution", nbins=30,
        labels={"resolution": "Resolution (Å)", "count": "Count"},
        color_discrete_sequence=["#667eea"],
    )
    fig.update_layout(height=350, margin=dict(t=10, b=10))
    st.plotly_chart(fig, use_container_width=True)


def render_ligand_frequency(df_accepted, top_n=20):
    """Render top ligand frequency bar chart."""
    st.subheader(f"Top {top_n} Ligands")

    all_ligands = []
    for ids_str in df_accepted["ligand_ids"].dropna():
        try:
            ids = json.loads(ids_str)
            all_ligands.extend(ids)
        except (json.JSONDecodeError, TypeError):
            continue

    if not all_ligands:
        st.info("No ligand data available.")
        return

    counter = Counter(all_ligands)
    df_lig = pd.DataFrame(
        counter.most_common(top_n), columns=["Ligand ID", "Count"]
    )

    fig = px.bar(
        df_lig, x="Ligand ID", y="Count",
        color="Count", color_continuous_scale="Viridis",
    )
    fig.update_layout(height=400, margin=dict(t=10, b=10))
    st.plotly_chart(fig, use_container_width=True)


def render_organism_breakdown(df_accepted, top_n=15):
    """Render organism breakdown pie chart."""
    st.subheader("Organism Breakdown")

    organisms = df_accepted["organism"].dropna()
    if organisms.empty:
        st.info("No organism data available.")
        return

    counter = Counter(organisms)
    top = counter.most_common(top_n)
    other_count = sum(counter.values()) - sum(c for _, c in top)
    if other_count > 0:
        top.append(("Other", other_count))

    df_org = pd.DataFrame(top, columns=["Organism", "Count"])

    fig = px.pie(
        df_org, values="Count", names="Organism",
        color_discrete_sequence=px.colors.qualitative.Set3,
    )
    fig.update_layout(height=450, margin=dict(t=10, b=10))
    st.plotly_chart(fig, use_container_width=True)


def render_quality_scores(df_accepted):
    """Render quality score distribution."""
    st.subheader("Quality Score Distribution")

    if df_accepted.empty or df_accepted["quality_score"].dropna().empty:
        st.info("No quality score data available.")
        return

    fig = px.histogram(
        df_accepted, x="quality_score", nbins=25,
        labels={"quality_score": "Quality Score", "count": "Count"},
        color_discrete_sequence=["#43b581"],
    )
    fig.update_layout(height=350, margin=dict(t=10, b=10))
    st.plotly_chart(fig, use_container_width=True)


def render_data_table(df_accepted):
    """Render searchable data table."""
    st.subheader("Dataset Browser")

    if df_accepted.empty:
        st.info("No data to display.")
        return

    # Column selection
    display_cols = [
        "pdb_id", "resolution", "organism", "ligand_ids",
        "quality_score", "is_sequence_duplicate", "molecular_weight_kda",
    ]
    available = [c for c in display_cols if c in df_accepted.columns]

    # Search filter
    search = st.text_input("🔍 Search by PDB ID or organism", "")
    filtered = df_accepted[available]
    if search:
        mask = (
            filtered["pdb_id"].str.contains(search, case=False, na=False)
            | filtered["organism"].str.contains(search, case=False, na=False)
        )
        filtered = filtered[mask]

    st.dataframe(filtered, use_container_width=True, height=400)


# ── Main App ──────────────────────────────────────────────────────────────
def main():
    """Main dashboard app."""
    render_header()
    df_all, df_accepted, df_rejected = load_data()

    # KPI Metrics
    render_metrics(df_all, df_accepted, df_rejected)
    st.divider()

    # Two-column layout for funnel and rejection reasons
    col1, col2 = st.columns(2)
    with col1:
        render_funnel(df_all, df_accepted, df_rejected)
    with col2:
        render_rejection_reasons(df_rejected)

    st.divider()

    # Resolution and quality scores side by side
    col1, col2 = st.columns(2)
    with col1:
        render_resolution_distribution(df_accepted)
    with col2:
        render_quality_scores(df_accepted)

    st.divider()

    # Ligands and organisms side by side
    col1, col2 = st.columns(2)
    with col1:
        render_ligand_frequency(df_accepted)
    with col2:
        render_organism_breakdown(df_accepted)

    st.divider()

    # Data table
    render_data_table(df_accepted)

    # Footer
    st.divider()
    st.caption(
        "Built as a portfolio project demonstrating ML dataset curation skills "
        "for computational drug discovery. Data sourced from RCSB PDB."
    )


if __name__ == "__main__":
    main()
