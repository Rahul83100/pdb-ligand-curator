# PDB Protein-Ligand Dataset Curator

> A pipeline for curating protein-ligand crystal structures from the RCSB PDB into a clean, well-documented dataset suitable for molecular dynamics simulation screening.

**Built as a portfolio project demonstrating dataset curation skills for computational drug discovery.**

---

## Problem Statement

Computational drug discovery teams run molecular dynamics (MD) simulations to study how drug candidates interact with protein targets. These simulations require high-quality protein-ligand crystal structures as starting points. However, the Protein Data Bank (PDB) contains hundreds of thousands of structures with varying quality, redundancy, and data completeness.

This pipeline automates the selection and validation of suitable structures, producing a curated dataset with full provenance tracking — every inclusion and exclusion decision is logged and justified.

## Approach

1. **Ingestion**: Query the PDB Search API for X-ray structures with resolution ≤ 2.5 Å, released in the last ~5 years, containing bound small-molecule ligands
2. **Enrichment**: Fetch detailed metadata (resolution, organism, sequences, ligand IDs) from the PDB Data API
3. **Curation**: Apply explicit QA rules — artifact filtering, metadata validation, CCD verification
4. **Deduplication**: Cluster by protein sequence similarity (95% identity) and flag redundant structures
5. **Scoring**: Assign a transparent quality score (0-100) based on resolution, completeness, and ligand confidence
6. **Output**: SQLite database + CSV exports with full accept/reject provenance
7. **Reporting**: Auto-generated data quality report + interactive Streamlit dashboard

## Key Design Decisions

- **Every filtering rule is explicit**: Defined in `src/config.py`, documented in `METHODOLOGY.md`
- **Rejected structures are preserved**: The rejected set with reasons is a first-class deliverable
- **Scoring logic is transparent**: Weights and formulas are documented in plain English
- **No fabricated data**: Every rule traces to real PDB data or structural biology QC practice

## Quick Start

### Prerequisites

- Python 3.9+
- Internet connection (for PDB API access)

### Installation

```bash
cd pdb-ligand-curator
pip install -r requirements.txt
```

### Run the Pipeline

```bash
# Full run (~1000 structures, takes ~30-60 minutes due to API rate limits)
python run_pipeline.py

# Quick test run (50 structures, ~5 minutes)
python run_pipeline.py --max-structures 50
```

### View the Dashboard

```bash
streamlit run dashboard.py
```

### Run Tests

```bash
pytest tests/ -v
```

## Output Files

| File | Description |
|---|---|
| `data/pdb_curated.db` | SQLite database with full schema |
| `data/accepted.csv` | Accepted structures with quality scores |
| `data/rejected.csv` | Rejected structures with logged reasons |
| `DATA_QUALITY_REPORT.md` | Auto-generated summary statistics |

## Repository Structure

```
pdb-ligand-curator/
├── run_pipeline.py              # Single-command entry point
├── dashboard.py                 # Streamlit dashboard
├── requirements.txt             # Python dependencies
├── README.md                    # This file
├── METHODOLOGY.md               # Plain-English curation methodology
├── DATA_QUALITY_REPORT.md       # Auto-generated after pipeline run
├── src/
│   ├── config.py                # All thresholds, exclusion lists, scoring weights
│   ├── ingestion.py             # PDB Search API queries
│   ├── enrichment.py            # PDB Data API metadata fetching
│   ├── curation.py              # Core QA filtering logic
│   ├── scoring.py               # Quality scoring system
│   ├── deduplication.py         # Sequence-similarity clustering
│   ├── database.py              # SQLite schema and CSV export
│   ├── reporting.py             # Report generation
│   └── utils.py                 # Rate-limited HTTP client
├── tests/
│   ├── conftest.py              # Shared test fixtures
│   ├── test_curation.py         # Curation logic tests
│   ├── test_scoring.py          # Scoring logic tests
│   ├── test_deduplication.py    # Dedup logic tests
│   └── test_database.py        # Database tests
└── data/                        # Generated at runtime
```

## Key Files to Read First

1. **`src/config.py`** — All curation parameters in one place. Start here to understand the rules.
2. **`METHODOLOGY.md`** — Plain-English explanation of every decision.
3. **`src/curation.py`** — The core filtering logic. This is what an interviewer would probe.
4. **`src/scoring.py`** — Transparent quality scoring with documented weights.
5. **`tests/test_curation.py`** — Proves the curation logic works correctly.

## Sample Pipeline Output

```
======================================================================
  PDB PROTEIN-LIGAND DATASET CURATION PIPELINE
======================================================================

[1/7] 🔍 Querying PDB Search API...
       → 1000 PDB IDs collected

[2/7] 📦 Enriching structures with Data API metadata...
       → 987 structures enriched

[3/7] 🔬 Applying curation rules...
       → 742 accepted, 245 rejected

[4/7] 🧬 Deduplicating by sequence similarity...
       → 589 unique, 153 duplicates flagged

[5/7] ⭐ Computing quality scores...
       → Mean quality score: 72.4/100

[6/7] 💾 Writing to database and exporting CSVs...
       → Database: data/pdb_curated.db
       → Accepted: data/accepted.csv
       → Rejected: data/rejected.csv

[7/7] 📊 Generating data quality report...
       → Report: DATA_QUALITY_REPORT.md

======================================================================
  ✅ Pipeline complete in 45.2 minutes
======================================================================
```

## Technology Stack

- **Python 3.9+** with type hints throughout
- **requests** — HTTP client for PDB APIs
- **pandas** — data manipulation and analysis
- **sqlite3** — lightweight relational storage
- **streamlit** — interactive dashboard
- **plotly** — data visualization
- **pytest** — test framework
- **tqdm** — progress bars

## License

This is a portfolio project. PDB data is freely available under the CC0 license.

---

*Built by Rahul R as a portfolio project for a computational drug discovery research support role.*
