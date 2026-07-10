"""Shared test fixtures for PDB Ligand Curator test suite.

Provides realistic mock PDB structure records for testing curation,
scoring, deduplication, and database logic without hitting live APIs.
"""
import json
import pytest


@pytest.fixture
def good_structure():
    """A high-quality structure record that should pass all curation checks."""
    return {
        "pdb_id": "8ABC",
        "resolution": 1.8,
        "experimental_method": "X-RAY DIFFRACTION",
        "deposition_date": "2023-06-15T00:00:00.000+00:00",
        "release_date": "2023-09-01T00:00:00.000+00:00",
        "title": "Crystal structure of kinase with inhibitor",
        "organism": "Homo sapiens",
        "chain_count": 2,
        "polymer_entity_count": 1,
        "ligand_ids": json.dumps(["STI"]),
        "all_nonpolymer_ids": json.dumps(["STI", "GOL", "SO4"]),
        "molecular_weight_kda": 45.2,
        "ligand_formula_weight": 0.494,  # ~494 Da
        "ligand_validated": True,
        "has_high_bfactor_ligand": False,
        "has_low_occupancy_ligand": False,
        "polymer_sequence": "MTEYKLVVVGAVGVGKSALTIQLIQ",
        "quality_score": None,
        "status": None,
        "rejection_reasons": None,
        "missing_fields": None,
        "is_sequence_duplicate": None,
        "duplicate_cluster_id": None,
        "duplicate_representative": None,
        "polymer_sequence_hash": None,
    }


@pytest.fixture
def artifact_only_structure():
    """A structure whose only ligands are crystallographic artifacts."""
    return {
        "pdb_id": "9XYZ",
        "resolution": 2.0,
        "experimental_method": "X-RAY DIFFRACTION",
        "deposition_date": "2023-01-10T00:00:00.000+00:00",
        "release_date": "2023-04-15T00:00:00.000+00:00",
        "title": "Apo structure of protease",
        "organism": "Homo sapiens",
        "chain_count": 1,
        "polymer_entity_count": 1,
        "ligand_ids": json.dumps([]),
        "all_nonpolymer_ids": json.dumps(["GOL", "SO4", "EDO", "NA"]),
        "molecular_weight_kda": 32.1,
        "ligand_formula_weight": 0.0,
        "ligand_validated": True,
        "has_high_bfactor_ligand": False,
        "has_low_occupancy_ligand": False,
        "polymer_sequence": "MKTLLILAVLCLAQSQAVD",
        "quality_score": None,
        "status": None,
        "rejection_reasons": None,
        "missing_fields": None,
        "is_sequence_duplicate": None,
        "duplicate_cluster_id": None,
        "duplicate_representative": None,
        "polymer_sequence_hash": None,
    }


@pytest.fixture
def missing_resolution_structure():
    """A structure with missing resolution — should be rejected."""
    return {
        "pdb_id": "7QWE",
        "resolution": None,
        "experimental_method": "X-RAY DIFFRACTION",
        "deposition_date": "2022-11-20T00:00:00.000+00:00",
        "release_date": "2023-02-28T00:00:00.000+00:00",
        "title": "Structure with missing resolution",
        "organism": "Mus musculus",
        "chain_count": 4,
        "polymer_entity_count": 2,
        "ligand_ids": json.dumps(["ADP"]),
        "all_nonpolymer_ids": json.dumps(["ADP", "MG"]),
        "molecular_weight_kda": 78.0,
        "ligand_formula_weight": 0.427,
        "ligand_validated": True,
        "has_high_bfactor_ligand": False,
        "has_low_occupancy_ligand": False,
        "polymer_sequence": "MGLSDGEWQLVLNVWGKVEA",
        "quality_score": None,
        "status": None,
        "rejection_reasons": None,
        "missing_fields": None,
        "is_sequence_duplicate": None,
        "duplicate_cluster_id": None,
        "duplicate_representative": None,
        "polymer_sequence_hash": None,
    }


@pytest.fixture
def mixed_ligand_structure():
    """A structure with both real ligands and artifacts."""
    return {
        "pdb_id": "6RTY",
        "resolution": 2.3,
        "experimental_method": "X-RAY DIFFRACTION",
        "deposition_date": "2022-05-01T00:00:00.000+00:00",
        "release_date": "2022-08-10T00:00:00.000+00:00",
        "title": "EGFR with erlotinib and cryoprotectant",
        "organism": "Homo sapiens",
        "chain_count": 2,
        "polymer_entity_count": 1,
        "ligand_ids": json.dumps(["AQ4"]),
        "all_nonpolymer_ids": json.dumps(["AQ4", "GOL", "CL", "EDO"]),
        "molecular_weight_kda": 55.0,
        "ligand_formula_weight": 0.393,
        "ligand_validated": True,
        "has_high_bfactor_ligand": False,
        "has_low_occupancy_ligand": False,
        "polymer_sequence": "MRPSGTAGAALLALLAALCPASRA",
        "quality_score": None,
        "status": None,
        "rejection_reasons": None,
        "missing_fields": None,
        "is_sequence_duplicate": None,
        "duplicate_cluster_id": None,
        "duplicate_representative": None,
        "polymer_sequence_hash": None,
    }


@pytest.fixture
def flagged_structure():
    """A structure with quality flags (high B-factor, low occupancy)."""
    return {
        "pdb_id": "5FGH",
        "resolution": 2.4,
        "experimental_method": "X-RAY DIFFRACTION",
        "deposition_date": "2021-09-12T00:00:00.000+00:00",
        "release_date": "2022-01-05T00:00:00.000+00:00",
        "title": "Low-confidence ligand structure",
        "organism": "Escherichia coli",
        "chain_count": 1,
        "polymer_entity_count": 1,
        "ligand_ids": json.dumps(["ATP"]),
        "all_nonpolymer_ids": json.dumps(["ATP", "MG"]),
        "molecular_weight_kda": 38.5,
        "ligand_formula_weight": 0.507,
        "ligand_validated": False,
        "has_high_bfactor_ligand": True,
        "has_low_occupancy_ligand": True,
        "polymer_sequence": "MVLSPADKTNVKAAWGKVGA",
        "quality_score": None,
        "status": None,
        "rejection_reasons": None,
        "missing_fields": None,
        "is_sequence_duplicate": None,
        "duplicate_cluster_id": None,
        "duplicate_representative": None,
        "polymer_sequence_hash": None,
    }


@pytest.fixture
def duplicate_structures():
    """Three structures with near-identical sequences for dedup testing."""
    base_seq = "MTEYKLVVVGAVGVGKSALTIQLIQNHFVDEYDPTIEDSY" * 3  # ~120 aa
    return [
        {
            "pdb_id": "8AA1",
            "resolution": 1.5,
            "polymer_sequence": base_seq,
            "status": "accepted",
            "organism": "Homo sapiens",
            "ligand_ids": json.dumps(["STI"]),
            "all_nonpolymer_ids": json.dumps(["STI"]),
            "deposition_date": "2023-01-01",
            "release_date": "2023-03-01",
            "experimental_method": "X-RAY DIFFRACTION",
            "title": "Test 1",
            "chain_count": 1,
            "polymer_entity_count": 1,
            "molecular_weight_kda": 40.0,
            "ligand_formula_weight": 0.5,
            "ligand_validated": True,
            "has_high_bfactor_ligand": False,
            "has_low_occupancy_ligand": False,
            "quality_score": None,
            "rejection_reasons": "",
            "missing_fields": "",
            "is_sequence_duplicate": None,
            "duplicate_cluster_id": None,
            "duplicate_representative": None,
            "polymer_sequence_hash": None,
        },
        {
            "pdb_id": "8AA2",
            "resolution": 2.0,
            "polymer_sequence": base_seq,  # Identical sequence
            "status": "accepted",
            "organism": "Homo sapiens",
            "ligand_ids": json.dumps(["ADP"]),
            "all_nonpolymer_ids": json.dumps(["ADP"]),
            "deposition_date": "2023-02-01",
            "release_date": "2023-04-01",
            "experimental_method": "X-RAY DIFFRACTION",
            "title": "Test 2",
            "chain_count": 1,
            "polymer_entity_count": 1,
            "molecular_weight_kda": 40.0,
            "ligand_formula_weight": 0.4,
            "ligand_validated": True,
            "has_high_bfactor_ligand": False,
            "has_low_occupancy_ligand": False,
            "quality_score": None,
            "rejection_reasons": "",
            "missing_fields": "",
            "is_sequence_duplicate": None,
            "duplicate_cluster_id": None,
            "duplicate_representative": None,
            "polymer_sequence_hash": None,
        },
        {
            "pdb_id": "8BB1",
            "resolution": 1.8,
            "polymer_sequence": "COMPLETELY_DIFFERENT_SEQUENCE_FOR_TESTING" * 3,
            "status": "accepted",
            "organism": "Mus musculus",
            "ligand_ids": json.dumps(["FAD"]),
            "all_nonpolymer_ids": json.dumps(["FAD"]),
            "deposition_date": "2023-03-01",
            "release_date": "2023-05-01",
            "experimental_method": "X-RAY DIFFRACTION",
            "title": "Test 3",
            "chain_count": 2,
            "polymer_entity_count": 1,
            "molecular_weight_kda": 55.0,
            "ligand_formula_weight": 0.8,
            "ligand_validated": True,
            "has_high_bfactor_ligand": False,
            "has_low_occupancy_ligand": False,
            "quality_score": None,
            "rejection_reasons": "",
            "missing_fields": "",
            "is_sequence_duplicate": None,
            "duplicate_cluster_id": None,
            "duplicate_representative": None,
            "polymer_sequence_hash": None,
        },
    ]
