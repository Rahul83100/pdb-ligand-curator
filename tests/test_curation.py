"""Tests for the curation / QA filtering logic.

This is the core of the project — the part an interviewer would probe.
Tests verify that every filtering rule works correctly and that the
accept/reject logic is sound.
"""
import json
import pytest

from src.curation import (
    apply_curation_rules,
    check_ligand_mw,
    check_missing_metadata,
    curate_all,
    filter_artifact_ligands,
)
from src.config import ARTIFACT_LIGANDS


class TestArtifactFiltering:
    """Test crystallographic artifact removal."""

    def test_pure_artifact_structure_has_no_real_ligands(self, artifact_only_structure):
        """A structure with only GOL, SO4, EDO, NA should have zero real ligands."""
        real, artifacts = filter_artifact_ligands(artifact_only_structure)
        assert len(real) == 0
        assert set(artifacts) == {"GOL", "SO4", "EDO", "NA"}

    def test_mixed_structure_keeps_real_ligand(self, mixed_ligand_structure):
        """A structure with AQ4 + GOL + CL + EDO should keep only AQ4."""
        real, artifacts = filter_artifact_ligands(mixed_ligand_structure)
        assert real == ["AQ4"]
        assert set(artifacts) == {"GOL", "CL", "EDO"}

    def test_good_structure_keeps_all_real_ligands(self, good_structure):
        """STI is not an artifact — it should be preserved."""
        real, artifacts = filter_artifact_ligands(good_structure)
        assert "STI" in real

    def test_common_artifacts_are_in_exclusion_set(self):
        """Verify key artifacts are in the exclusion list."""
        expected = ["GOL", "SO4", "EDO", "HOH", "DMS", "PEG", "NA", "MG", "CL"]
        for comp_id in expected:
            assert comp_id in ARTIFACT_LIGANDS, f"{comp_id} should be in artifact list"

    def test_drug_molecules_not_in_exclusion_set(self):
        """Common drug molecules should NOT be excluded."""
        drugs = ["STI", "ADP", "ATP", "HEM", "FAD", "NAD"]
        for comp_id in drugs:
            assert comp_id not in ARTIFACT_LIGANDS, f"{comp_id} should NOT be in artifact list"

    def test_empty_nonpolymer_list(self):
        """A record with no non-polymer entities should return empty lists."""
        record = {"all_nonpolymer_ids": json.dumps([])}
        real, artifacts = filter_artifact_ligands(record)
        assert real == []
        assert artifacts == []


class TestMissingMetadata:
    """Test missing metadata detection."""

    def test_complete_record_has_no_missing_fields(self, good_structure):
        missing = check_missing_metadata(good_structure)
        assert missing == []

    def test_missing_resolution_is_detected(self, missing_resolution_structure):
        missing = check_missing_metadata(missing_resolution_structure)
        assert "resolution" in missing

    def test_missing_organism_is_detected(self):
        record = {"resolution": 2.0, "organism": None, "deposition_date": "2023-01-01", "release_date": "2023-03-01"}
        missing = check_missing_metadata(record)
        assert "organism" in missing

    def test_empty_string_counts_as_missing(self):
        record = {"resolution": 2.0, "organism": "", "deposition_date": "2023-01-01", "release_date": "2023-03-01"}
        missing = check_missing_metadata(record)
        assert "organism" in missing


class TestLigandMolecularWeight:
    """Test low-MW ligand detection."""

    def test_normal_mw_is_not_flagged(self, good_structure):
        """STI has MW ~494 Da — should not be flagged."""
        assert check_ligand_mw(good_structure) is False

    def test_very_low_mw_is_flagged(self):
        """A 'ligand' with MW ~50 Da is suspicious."""
        record = {
            "ligand_ids": json.dumps(["XX1"]),
            "ligand_formula_weight": 0.05,  # 50 Da
        }
        assert check_ligand_mw(record) is True

    def test_no_ligands_not_flagged(self):
        record = {"ligand_ids": json.dumps([]), "ligand_formula_weight": 0.0}
        assert check_ligand_mw(record) is False


class TestCurationRules:
    """Test the full curation decision logic."""

    def test_good_structure_is_accepted(self, good_structure):
        result = apply_curation_rules(good_structure)
        assert result["status"] == "accepted"
        assert result["rejection_reasons"] == ""

    def test_artifact_only_is_rejected(self, artifact_only_structure):
        result = apply_curation_rules(artifact_only_structure)
        assert result["status"] == "rejected"
        assert "no_real_ligands" in result["rejection_reasons"]

    def test_missing_resolution_is_rejected(self, missing_resolution_structure):
        result = apply_curation_rules(missing_resolution_structure)
        assert result["status"] == "rejected"
        assert "missing_resolution" in result["rejection_reasons"]

    def test_mixed_structure_is_accepted(self, mixed_ligand_structure):
        """Structure with real ligand + artifacts should be accepted."""
        result = apply_curation_rules(mixed_ligand_structure)
        assert result["status"] == "accepted"
        # Ligand list should only contain the real ligand
        ligands = json.loads(result["ligand_ids"])
        assert "AQ4" in ligands
        assert "GOL" not in ligands

    def test_multiple_rejection_reasons(self):
        """A structure can have multiple rejection reasons."""
        record = {
            "pdb_id": "ZZZZ",
            "resolution": None,
            "all_nonpolymer_ids": json.dumps(["GOL"]),
            "ligand_ids": json.dumps([]),
            "ligand_formula_weight": 0.0,
            "ligand_validated": True,
            "has_high_bfactor_ligand": False,
            "has_low_occupancy_ligand": False,
            "polymer_sequence": "",
            "organism": None,
            "deposition_date": None,
            "release_date": None,
        }
        result = apply_curation_rules(record)
        assert result["status"] == "rejected"
        reasons = result["rejection_reasons"].split("|")
        assert "no_real_ligands" in reasons
        assert "missing_resolution" in reasons


class TestCurateAll:
    """Test batch curation."""

    def test_splits_accepted_and_rejected(
        self, good_structure, artifact_only_structure
    ):
        accepted, rejected = curate_all([good_structure, artifact_only_structure])
        assert len(accepted) == 1
        assert len(rejected) == 1
        assert accepted[0]["pdb_id"] == "8ABC"
        assert rejected[0]["pdb_id"] == "9XYZ"

    def test_empty_input(self):
        accepted, rejected = curate_all([])
        assert accepted == []
        assert rejected == []
