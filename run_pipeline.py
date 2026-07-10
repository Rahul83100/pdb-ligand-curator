#!/usr/bin/env python3
"""PDB Protein-Ligand Dataset Curation Pipeline.

Run the complete pipeline end-to-end:
    python run_pipeline.py

This will:
1. Query the PDB Search API for protein-ligand crystal structures
2. Enrich each structure with metadata from the Data API
3. Apply curation and quality-assurance rules
4. Deduplicate by sequence similarity
5. Score each structure for quality
6. Store results in SQLite and export CSVs
7. Generate the DATA_QUALITY_REPORT.md

All configuration is centralized in src/config.py.
"""
import argparse
import logging
import os
import sys
import time
from pathlib import Path

# Ensure project root is on the path
sys.path.insert(0, str(Path(__file__).parent))

from src.config import TARGET_STRUCTURE_COUNT
from src.curation import curate_all
from src.database import export_csv, init_database, insert_records
from src.deduplication import cluster_by_sequence
from src.enrichment import enrich_all
from src.ingestion import fetch_pdb_ids
from src.reporting import generate_report
from src.scoring import score_all
from src.utils import setup_logging

logger = logging.getLogger("pdb_curator")


def run_pipeline(
    max_structures: int = TARGET_STRUCTURE_COUNT,
    data_dir: str = "data",
) -> None:
    """Execute the full curation pipeline.

    Args:
        max_structures: Maximum number of structures to process.
        data_dir: Directory for database and CSV output.
    """
    start_time = time.time()

    print("\n" + "=" * 70)
    print("  PDB PROTEIN-LIGAND DATASET CURATION PIPELINE")
    print("=" * 70 + "\n")

    # ── Step 1: Ingestion ──
    print("[1/7] 🔍 Querying PDB Search API...")
    pdb_ids = fetch_pdb_ids(max_structures=max_structures)
    print(f"       → {len(pdb_ids)} PDB IDs collected\n")

    if not pdb_ids:
        print("❌ No PDB IDs found. Check your network connection and search parameters.")
        sys.exit(1)

    # ── Step 2: Enrichment ──
    print("[2/7] 📦 Enriching structures with Data API metadata...")
    records = enrich_all(pdb_ids)
    print(f"       → {len(records)} structures enriched\n")

    # ── Step 3: Curation ──
    print("[3/7] 🔬 Applying curation rules...")
    accepted, rejected = curate_all(records)
    print(f"       → {len(accepted)} accepted, {len(rejected)} rejected\n")

    # ── Step 4: Deduplication ──
    print("[4/7] 🧬 Deduplicating by sequence similarity...")
    accepted = cluster_by_sequence(accepted)
    dup_count = sum(1 for r in accepted if r.get("is_sequence_duplicate", False))
    unique_count = len(accepted) - dup_count
    print(f"       → {unique_count} unique, {dup_count} duplicates flagged\n")

    # ── Step 5: Scoring ──
    print("[5/7] ⭐ Computing quality scores...")
    accepted = score_all(accepted)
    if accepted:
        mean_score = sum(r["quality_score"] for r in accepted) / len(accepted)
        print(f"       → Mean quality score: {mean_score:.1f}/100\n")

    # ── Step 6: Database ──
    print("[6/7] 💾 Writing to database and exporting CSVs...")
    conn = init_database(data_dir)

    # Populate missing fields for rejected records
    for r in rejected:
        r.setdefault("quality_score", None)
        r.setdefault("is_sequence_duplicate", None)
        r.setdefault("duplicate_cluster_id", None)
        r.setdefault("duplicate_representative", None)
        r.setdefault("polymer_sequence_hash", None)

    insert_records(conn, accepted + rejected)
    accepted_path, rejected_path = export_csv(conn, data_dir)
    conn.close()
    print(f"       → Database: {os.path.join(data_dir, 'pdb_curated.db')}")
    print(f"       → Accepted: {accepted_path}")
    print(f"       → Rejected: {rejected_path}\n")

    # ── Step 7: Reporting ──
    print("[7/7] 📊 Generating data quality report...")
    report_path = "DATA_QUALITY_REPORT.md"
    generate_report(data_dir, output_path=report_path)
    print(f"       → Report: {report_path}\n")

    # ── Summary ──
    elapsed = time.time() - start_time
    print("=" * 70)
    print(f"  ✅ Pipeline complete in {elapsed / 60:.1f} minutes")
    print(f"  📈 {len(accepted)} accepted / {len(rejected)} rejected")
    print(f"  🧬 {unique_count} unique sequences")
    if accepted:
        print(f"  ⭐ Mean quality score: {mean_score:.1f}/100")
    print("=" * 70)
    print(f"\nNext: run `streamlit run dashboard.py` to explore the dataset.\n")


def main():
    """CLI entry point with argument parsing."""
    parser = argparse.ArgumentParser(
        description="PDB Protein-Ligand Dataset Curation Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
    python run_pipeline.py                     # Full run (~1000 structures)
    python run_pipeline.py --max-structures 50 # Quick test run
    python run_pipeline.py --data-dir output   # Custom output directory
        """,
    )
    parser.add_argument(
        "--max-structures", type=int, default=TARGET_STRUCTURE_COUNT,
        help=f"Maximum structures to process (default: {TARGET_STRUCTURE_COUNT})",
    )
    parser.add_argument(
        "--data-dir", type=str, default="data",
        help="Directory for database and CSV output (default: data)",
    )
    parser.add_argument(
        "--verbose", "-v", action="store_true",
        help="Enable debug-level logging",
    )

    args = parser.parse_args()
    setup_logging(level=logging.DEBUG if args.verbose else logging.INFO)

    run_pipeline(
        max_structures=args.max_structures,
        data_dir=args.data_dir,
    )


if __name__ == "__main__":
    main()
