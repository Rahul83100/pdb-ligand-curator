"""Tests for database schema, insertion, and CSV export."""
import json
import os
import sqlite3
import tempfile

import pandas as pd
import pytest

from src.database import (
    COLUMNS,
    export_csv,
    init_database,
    insert_records,
    load_dataframe,
)


@pytest.fixture
def temp_data_dir():
    """Create a temporary directory for test database."""
    with tempfile.TemporaryDirectory() as tmpdir:
        yield tmpdir


@pytest.fixture
def sample_records():
    """Sample records for database testing."""
    return [
        {
            "pdb_id": "TEST1",
            "resolution": 1.8,
            "experimental_method": "X-RAY DIFFRACTION",
            "deposition_date": "2023-01-01",
            "release_date": "2023-03-01",
            "title": "Test structure 1",
            "organism": "Homo sapiens",
            "chain_count": 2,
            "polymer_entity_count": 1,
            "ligand_ids": json.dumps(["STI"]),
            "all_nonpolymer_ids": json.dumps(["STI", "GOL"]),
            "molecular_weight_kda": 45.0,
            "ligand_formula_weight": 0.5,
            "ligand_validated": True,
            "quality_score": 85.5,
            "status": "accepted",
            "rejection_reasons": "",
            "missing_fields": "",
            "has_high_bfactor_ligand": False,
            "has_low_occupancy_ligand": False,
            "is_sequence_duplicate": False,
            "duplicate_cluster_id": 0,
            "duplicate_representative": "TEST1",
            "polymer_sequence_hash": "abc123",
        },
        {
            "pdb_id": "TEST2",
            "resolution": 2.0,
            "experimental_method": "X-RAY DIFFRACTION",
            "deposition_date": "2022-06-01",
            "release_date": "2022-09-01",
            "title": "Test structure 2",
            "organism": "Mus musculus",
            "chain_count": 4,
            "polymer_entity_count": 2,
            "ligand_ids": json.dumps([]),
            "all_nonpolymer_ids": json.dumps(["GOL"]),
            "molecular_weight_kda": 78.0,
            "ligand_formula_weight": 0.0,
            "ligand_validated": True,
            "quality_score": None,
            "status": "rejected",
            "rejection_reasons": "no_real_ligands",
            "missing_fields": "",
            "has_high_bfactor_ligand": False,
            "has_low_occupancy_ligand": False,
            "is_sequence_duplicate": None,
            "duplicate_cluster_id": None,
            "duplicate_representative": None,
            "polymer_sequence_hash": None,
        },
    ]


class TestDatabaseInit:
    def test_creates_database_file(self, temp_data_dir):
        conn = init_database(temp_data_dir)
        db_path = os.path.join(temp_data_dir, "pdb_curated.db")
        assert os.path.exists(db_path)
        conn.close()

    def test_creates_structures_table(self, temp_data_dir):
        conn = init_database(temp_data_dir)
        cursor = conn.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name='structures'"
        )
        assert cursor.fetchone() is not None
        conn.close()


class TestInsertRecords:
    def test_insert_and_count(self, temp_data_dir, sample_records):
        conn = init_database(temp_data_dir)
        count = insert_records(conn, sample_records)
        assert count == 2

        cursor = conn.execute("SELECT COUNT(*) FROM structures")
        assert cursor.fetchone()[0] == 2
        conn.close()

    def test_insert_empty_list(self, temp_data_dir):
        conn = init_database(temp_data_dir)
        count = insert_records(conn, [])
        assert count == 0
        conn.close()

    def test_upsert_on_duplicate(self, temp_data_dir, sample_records):
        conn = init_database(temp_data_dir)
        insert_records(conn, sample_records)
        # Update and re-insert
        sample_records[0]["quality_score"] = 90.0
        insert_records(conn, [sample_records[0]])

        cursor = conn.execute(
            "SELECT quality_score FROM structures WHERE pdb_id = 'TEST1'"
        )
        assert cursor.fetchone()[0] == 90.0
        conn.close()


class TestCSVExport:
    def test_exports_both_files(self, temp_data_dir, sample_records):
        conn = init_database(temp_data_dir)
        insert_records(conn, sample_records)
        accepted_path, rejected_path = export_csv(conn, temp_data_dir)

        assert os.path.exists(accepted_path)
        assert os.path.exists(rejected_path)

        df_accepted = pd.read_csv(accepted_path)
        df_rejected = pd.read_csv(rejected_path)
        assert len(df_accepted) == 1
        assert len(df_rejected) == 1
        conn.close()


class TestLoadDataframe:
    def test_load_all(self, temp_data_dir, sample_records):
        conn = init_database(temp_data_dir)
        insert_records(conn, sample_records)
        conn.close()

        df = load_dataframe(temp_data_dir)
        assert len(df) == 2

    def test_load_by_status(self, temp_data_dir, sample_records):
        conn = init_database(temp_data_dir)
        insert_records(conn, sample_records)
        conn.close()

        df_accepted = load_dataframe(temp_data_dir, status="accepted")
        df_rejected = load_dataframe(temp_data_dir, status="rejected")
        assert len(df_accepted) == 1
        assert len(df_rejected) == 1
        assert df_accepted.iloc[0]["pdb_id"] == "TEST1"
