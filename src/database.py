"""Database layer: SQLite storage and CSV export.

Manages the curated dataset in a SQLite database with a documented schema.
Provides CSV export for both accepted and rejected structure sets.
"""
import csv
import logging
import os
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd

logger = logging.getLogger("pdb_curator.database")

StructureRecord = Dict[str, Any]

# ── Schema Definition ──────────────────────────────────────────────────────
CREATE_TABLE_SQL = """
CREATE TABLE IF NOT EXISTS structures (
    pdb_id                  TEXT PRIMARY KEY,
    resolution              REAL,
    experimental_method      TEXT,
    deposition_date         TEXT,
    release_date            TEXT,
    title                   TEXT,
    organism                TEXT,
    chain_count             INTEGER,
    polymer_entity_count    INTEGER,
    ligand_ids              TEXT,
    all_nonpolymer_ids      TEXT,
    molecular_weight_kda    REAL,
    ligand_formula_weight   REAL,
    ligand_validated        BOOLEAN,
    quality_score           REAL,
    status                  TEXT,
    rejection_reasons       TEXT,
    missing_fields          TEXT,
    has_high_bfactor_ligand BOOLEAN,
    has_low_occupancy_ligand BOOLEAN,
    is_sequence_duplicate   BOOLEAN,
    duplicate_cluster_id    INTEGER,
    duplicate_representative TEXT,
    polymer_sequence_hash   TEXT
);
"""

# Columns to write (order matters for CSV)
COLUMNS = [
    "pdb_id", "resolution", "experimental_method", "deposition_date",
    "release_date", "title", "organism", "chain_count",
    "polymer_entity_count", "ligand_ids", "all_nonpolymer_ids",
    "molecular_weight_kda", "ligand_formula_weight", "ligand_validated",
    "quality_score", "status", "rejection_reasons", "missing_fields",
    "has_high_bfactor_ligand", "has_low_occupancy_ligand",
    "is_sequence_duplicate", "duplicate_cluster_id",
    "duplicate_representative", "polymer_sequence_hash",
]


def get_db_path(data_dir: str = "data") -> str:
    """Get the SQLite database file path."""
    return os.path.join(data_dir, "pdb_curated.db")


def init_database(data_dir: str = "data") -> sqlite3.Connection:
    """Initialize the SQLite database, creating tables if needed.

    Args:
        data_dir: Directory to store the database file.

    Returns:
        Open database connection.
    """
    os.makedirs(data_dir, exist_ok=True)
    db_path = get_db_path(data_dir)
    conn = sqlite3.connect(db_path)
    conn.execute(CREATE_TABLE_SQL)
    conn.commit()
    logger.info(f"Database initialized at {db_path}")
    return conn


def insert_records(
    conn: sqlite3.Connection,
    records: List[StructureRecord],
) -> int:
    """Insert structure records into the database.

    Uses INSERT OR REPLACE to handle re-runs gracefully.

    Args:
        conn: Open database connection.
        records: List of structure record dicts.

    Returns:
        Number of records inserted.
    """
    if not records:
        return 0

    placeholders = ", ".join(["?"] * len(COLUMNS))
    sql = f"INSERT OR REPLACE INTO structures ({', '.join(COLUMNS)}) VALUES ({placeholders})"

    rows = []
    for record in records:
        row = tuple(record.get(col) for col in COLUMNS)
        rows.append(row)

    conn.executemany(sql, rows)
    conn.commit()
    logger.info(f"Inserted {len(rows)} records into database.")
    return len(rows)


def export_csv(
    conn: sqlite3.Connection,
    data_dir: str = "data",
) -> tuple:
    """Export accepted and rejected records to CSV files.

    Args:
        conn: Open database connection.
        data_dir: Directory for CSV output.

    Returns:
        Tuple of (accepted_path, rejected_path).
    """
    os.makedirs(data_dir, exist_ok=True)

    # Export accepted
    accepted_path = os.path.join(data_dir, "accepted.csv")
    df_accepted = pd.read_sql_query(
        "SELECT * FROM structures WHERE status = 'accepted'", conn
    )
    df_accepted.to_csv(accepted_path, index=False)

    # Export rejected
    rejected_path = os.path.join(data_dir, "rejected.csv")
    df_rejected = pd.read_sql_query(
        "SELECT * FROM structures WHERE status = 'rejected'", conn
    )
    df_rejected.to_csv(rejected_path, index=False)

    logger.info(
        f"CSV export: {len(df_accepted)} accepted → {accepted_path}, "
        f"{len(df_rejected)} rejected → {rejected_path}"
    )
    return accepted_path, rejected_path


def load_dataframe(
    data_dir: str = "data",
    status: Optional[str] = None,
) -> pd.DataFrame:
    """Load structures from the database as a pandas DataFrame.

    Args:
        data_dir: Directory containing the database.
        status: Optional filter — 'accepted', 'rejected', or None for all.

    Returns:
        DataFrame of structure records.
    """
    db_path = get_db_path(data_dir)
    conn = sqlite3.connect(db_path)

    if status:
        df = pd.read_sql_query(
            f"SELECT * FROM structures WHERE status = ?",
            conn,
            params=(status,),
        )
    else:
        df = pd.read_sql_query("SELECT * FROM structures", conn)

    conn.close()
    return df
